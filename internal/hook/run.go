package hook

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"io"
	"os"
	"path"
	"path/filepath"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type Source struct {
	ID         string `json:"artifact_id"`
	Role       string `json:"output_type"`
	Path       string `json:"relative_path"`
	Size       int64  `json:"size"`
	SHA        string `json:"sha256"`
	Sample     string `json:"-"`
	Experiment string `json:"-"`
}
type Call struct {
	Verb                      string
	Inputs                    any
	Argv                      []string
	Sources                   []Source
	Root                      *safefs.Root
	FileRequest, FileResponse bool
	identities                map[string]os.FileInfo
}
type Site struct {
	Interpreters map[string]Interpreter
	Processes    proctree.Config
}
type Result struct {
	Object map[string]any
	Issues []Issue
	Files  map[string][]byte
	Report proctree.IsolationReport
}

// Capped output keeps draining until the shim reports cleanup. On overflow the
// controller immediately cancels the workload, and discards the whole result.
type capped struct {
	buf      bytes.Buffer
	max      int
	exceeded bool
	cancel   context.CancelFunc
}

func (w *capped) Write(b []byte) (int, error) {
	n := len(b)
	if n > w.max-w.buf.Len() {
		w.exceeded = true
		w.cancel()
		b = b[:w.max-w.buf.Len()]
	}
	_, _ = w.buf.Write(b)
	return n, nil
}
func readEvidence(root *safefs.Root, s Source) ([]byte, os.FileInfo, error) {
	f, e := root.Read(s.Path)
	if e != nil {
		return nil, nil, errors.New("evidence unavailable")
	}
	defer func() { _ = f.Close() }()
	stat, e := f.Stat()
	if e != nil || stat.Size() != s.Size {
		return nil, nil, errors.New("evidence size mismatch")
	}
	b, e := io.ReadAll(io.LimitReader(f, s.Size+1))
	if e != nil || int64(len(b)) != s.Size || pack.Digest(b) != s.SHA {
		return nil, nil, errors.New("evidence digest mismatch")
	}
	return b, stat, nil
}
func sourceView(a *pack.AST, c Call, temp *safefs.Root) ([]Source, error) {
	prefix := "sources"
	if c.Verb == "extract" {
		prefix = "results"
	}
	var total int64
	out := make([]Source, 0, len(c.Sources))
	ids := map[string]bool{}
	paths := map[string]bool{}
	for _, s := range c.Sources {
		total += s.Size
		if !pack.ValidArtifactID(s.ID) || ids[s.ID] || paths[s.Path] || !a.Matches(s.Role, s.Path, s.Sample) || s.Size < 0 || s.Size > 16<<20 || total > 256<<20 || c.Root == nil {
			return nil, errors.New("invalid evidence source")
		}
		ids[s.ID] = true
		paths[s.Path] = true
		b, stat, e := readEvidence(c.Root, s)
		if e != nil {
			return nil, e
		}
		c.identities[s.ID] = stat
		s.Path = prefix + "/" + s.Path
		if e = temp.EnsureDir(path.Dir(s.Path)); e != nil {
			return nil, e
		}
		if e = temp.Write(s.Path, bytes.NewReader(b), false); e != nil {
			return nil, e
		}
		out = append(out, s)
	}
	return out, nil
}
func (site Site) Run(ctx context.Context, a *pack.AST, c Call) (Result, error) {
	var res Result
	h, script, ok := a.Hook(c.Verb)
	if !ok {
		return res, errors.New("undeclared verb")
	}
	dir, e := os.MkdirTemp("", "helixweave-hook-")
	if e != nil {
		return res, e
	}
	defer func() { _ = os.RemoveAll(dir) }()
	temp, e := safefs.Open(safefs.Work, dir, safefs.Options{TemporaryCI: true})
	if e != nil {
		return res, e
	}
	defer func() { _ = temp.Close() }()
	rt, e := site.stageRuntime(dir, temp, h.Interpreter, script)
	if e != nil {
		return res, e
	}
	limits := map[string]int{"max_source_bytes": 16 << 20, "max_total_bytes": 256 << 20}
	var payload map[string]any
	var writes, transport []string
	switch c.Verb {
	case "validate", "plan":
		if e = a.ValidateInputs(c.Inputs); e != nil {
			return res, e
		}
		payload = map[string]any{"inputs": c.Inputs}
		if c.Verb == "plan" {
			if len(c.Argv) == 0 {
				return res, errors.New("missing site command")
			}
			writes = append(writes, "plan")
			payload["workspace"] = map[string]string{"root": ".", "plan_dir": "plan"}
			payload["engine"] = a.Driver()
		}
	case "qc", "extract":
		c.identities = map[string]os.FileInfo{}
		sources, e := sourceView(a, c, temp)
		if e != nil {
			return res, e
		}
		if c.Verb == "qc" {
			payload = map[string]any{"sources": sources, "limits": limits}
		} else {
			payload = map[string]any{"results_root": "results", "artifacts": sources}
		}
	}
	req, e := json.Marshal(map[string]any{"schema_version": "helixweave-hook-v1", "verb": c.Verb, "limits": limits, "payload": payload, "pack": map[string]string{"id": a.ID(), "version": a.Version(), "digest": "sha256:" + pack.Digest(a.Lock())}})
	if e != nil || len(req) > 16<<20 {
		return res, errors.New("request exceeds budget")
	}
	var input io.Reader = bytes.NewReader(req)
	if c.FileRequest || len(req) > 2<<20 {
		if e = temp.Write("request.json", bytes.NewReader(req), false); e != nil {
			return res, e
		}
		transport = append(transport, "--request", "request.json", "--sha256", pack.Digest(req))
		input = nil
	}
	if c.FileResponse {
		writes = append(writes, "response")
		transport = append(transport, "--response", "response/result.json")
	}
	for _, d := range writes {
		if e = temp.Mkdir(d); e != nil {
			return res, e
		}
	}
	argv, e := sandbox(dir, h.Interpreter, rt, writes, transport)
	if e != nil {
		return res, e
	}
	timeout := h.Timeout
	if timeout == 0 {
		timeout = pack.Timeout(c.Verb)
	}
	ctx, cancel := context.WithTimeout(ctx, time.Duration(timeout)*time.Second)
	defer cancel()
	out, logs := &capped{max: 1 << 20, cancel: cancel}, &capped{max: 64 << 10, cancel: cancel}
	cfg := site.Processes
	cfg.Grace = time.Second
	res.Report, e = proctree.Run(ctx, cfg, argv, input, out, logs)
	if out.exceeded || logs.exceeded || bytes.Count(logs.buf.Bytes(), []byte{'\n'}) > 200 || res.Report.ExitCode == 4 {
		return res, errors.New("HOOK_RESOURCE_LIMIT")
	}
	if e != nil {
		return res, errors.New("HOOK_EXECUTION_FAILED")
	}
	response := out.buf.Bytes()
	if c.FileResponse {
		if len(response) != 0 {
			return res, errors.New("ambiguous response channel")
		}
		response, e = pack.Read(temp, "response/result.json", 16<<20)
		if e != nil {
			return res, errors.New("missing response")
		}
	}
	if c.identities != nil {
		for _, s := range c.Sources {
			_, now, e := readEvidence(c.Root, s)
			if e != nil || !os.SameFile(c.identities[s.ID], now) {
				return res, errors.New("evidence changed during hook")
			}
		}
	}
	return checkResponse(a, c, temp, response, res)
}
func shortPath(p, dir string) (string, bool) {
	v, ok := strings.CutPrefix(p, dir+"/")
	return v, ok && pack.ReferencePath(v)
}

func (site Site) stageRuntime(dir string, temp *safefs.Root, lang string, script []byte) (Interpreter, error) {
	rt, ok := site.Interpreters[lang]
	if !ok || !filepath.IsAbs(rt.Path) {
		return rt, errors.New("interpreter unavailable")
	}
	runtimeRoot, e := safefs.Open(safefs.Reference, filepath.Dir(rt.Path), safefs.Options{})
	if e != nil {
		return rt, e
	}
	defer func() { _ = runtimeRoot.Close() }()
	binary, e := pack.Read(runtimeRoot, filepath.Base(rt.Path), 64<<20)
	if e != nil || rt.SHA256 != pack.Digest(binary) {
		return rt, errors.New("interpreter identity mismatch")
	}
	// Mount the verified snapshot at its deployed path, preventing path replacement.
	if e = temp.Write("interpreter", bytes.NewReader(binary), false); e != nil {
		return rt, e
	}
	if e = os.Chmod(filepath.Join(dir, "interpreter"), 0500); e != nil {
		return rt, e
	}
	if e = temp.Write("entry", bytes.NewReader(script), false); e != nil {
		return rt, e
	}
	return rt, nil
}
