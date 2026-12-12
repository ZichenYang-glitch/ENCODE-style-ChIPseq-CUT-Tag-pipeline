package hook

import (
	"bytes"
	"context"
	"crypto/sha256"
	"encoding/hex"
	"encoding/json"
	"errors"
	"io"
	"maps"
	"os"
	"path"
	"path/filepath"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type Source = pack.EvidenceSource
type Call struct {
	Verb                      string
	Inputs                    any
	Argv                      []string
	PlanFiles                 pack.PlanFiles
	Reference                 map[string]any
	Engine                    map[string]any
	Sources                   []Source
	Root                      *safefs.Root
	Receipt                   string
	Plan, Proofs              json.RawMessage
	FileRequest, FileResponse bool
	identities                map[string]os.FileInfo
}
type Site struct {
	Interpreters map[string]Interpreter
	Processes    proctree.Config
}
type Result struct {
	Object   map[string]any
	Issues   []Issue
	Files    map[string][]byte
	Report   proctree.IsolationReport
	response string
}

// Plan repeats generation in independent workspaces. Both transports must
// describe the same invocation and export byte-identical approved files.
func (site Site) Plan(ctx context.Context, a *pack.AST, c Call) (Result, error) {
	if len(c.Argv) == 0 {
		return Result{}, errors.New("missing site command")
	}
	c.Verb = "plan"
	_, _, declared := a.Hook(c.Verb)
	generate := func(file bool) (Result, error) {
		if declared {
			c.FileRequest, c.FileResponse = file, file
			return site.Run(ctx, a, c)
		}
		files, _, err := a.RenderPlan(c.PlanFiles, c.Inputs, c.Reference, c.Engine)
		return Result{Files: files}, err
	}
	first, err := generate(false)
	if err != nil {
		return Result{}, err
	}
	second, err := generate(true)
	if err != nil {
		return Result{}, err
	}
	if !maps.EqualFunc(first.Files, second.Files, bytes.Equal) || first.response != second.response {
		return Result{}, errors.New("plan replay differs")
	}
	return first, nil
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
func readEvidence(root *safefs.Root, s Source, temp *safefs.Root, name string) (os.FileInfo, error) {
	f, e := root.Read(s.Path)
	if e != nil {
		return nil, errors.New("evidence unavailable")
	}
	defer func() { _ = f.Close() }()
	stat, e := f.Stat()
	if e != nil || stat.Size() != s.Size {
		return nil, errors.New("evidence size mismatch")
	}
	h := sha256.New()
	src := &io.LimitedReader{R: f, N: s.Size + 1}
	if temp != nil {
		if e = temp.EnsureDir(path.Dir(name)); e == nil {
			e = temp.Write(name, io.TeeReader(src, h), false)
		}
	} else {
		_, e = io.Copy(h, src)
	}
	if e != nil || src.N != 1 || hex.EncodeToString(h.Sum(nil)) != s.SHA {
		return nil, errors.New("evidence digest mismatch")
	}
	return stat, nil
}

// Check the entire budget before copying the first source. Descriptors never
// grant access to opaque originals, regardless of how small the file is.
func sourceView(a *pack.AST, c Call, temp *safefs.Root) ([]Source, error) {
	prefix := "sources"
	if c.Verb == "extract" {
		prefix = "results"
	}
	total := int64(len(c.Proofs))
	if total > 16<<20 {
		return nil, errors.New("HOOK_RESOURCE_LIMIT")
	}
	out := make([]Source, 0, len(c.Sources))
	ids := map[string]bool{}
	paths := map[string]bool{}
	for _, s := range c.Sources {
		if !pack.ValidArtifactID(s.ID) || ids[s.ID] || paths[s.Path] || !a.Matches(s.Role, s.Path, s.PathOwner()) || s.Size < 0 || c.Root == nil {
			return nil, errors.New("invalid evidence source")
		}
		r, _ := a.Rule(s.Role)
		ids[s.ID] = true
		paths[s.Path] = true
		if a.Format(r.Profile).Reader == "bytes" {
			if len(c.Proofs) == 0 {
				return nil, errors.New("missing original proof")
			}
		} else {
			if s.Size > 16<<20 || s.Size > 256<<20-total {
				return nil, errors.New("HOOK_RESOURCE_LIMIT")
			}
			total += s.Size
			c.identities[s.ID] = nil
		}
		s.Path = prefix + "/" + s.Path
		out = append(out, s)
	}
	for i, s := range c.Sources {
		if _, ok := c.identities[s.ID]; ok {
			stat, e := readEvidence(c.Root, s, temp, out[i].Path)
			if e != nil {
				return nil, e
			}
			c.identities[s.ID] = stat
		}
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
			if len(c.Argv) == 0 || a.CheckPlanLayout(c.PlanFiles, c.Engine) != nil {
				return res, errors.New("invalid site plan")
			}
			if _, err := a.Parameters(c.Inputs, c.Reference, c.Engine); err != nil {
				return res, err
			}
			writes = append(writes, "plan")
			payload["workspace"] = map[string]string{"root": ".", "plan_dir": "plan"}
			payload["engine"] = a.Driver()
			if c.Reference == nil {
				c.Reference = map[string]any{}
			}
			if c.Engine == nil {
				c.Engine = map[string]any{}
			}
			payload["reference"], payload["engine_params"], payload["plan_files"] = c.Reference, c.Engine, c.PlanFiles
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
		if len(c.Proofs) > 0 {
			payload["proofs"], payload["plan"] = c.Proofs, c.Plan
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
	outputLimit := 1 << 20
	if len(writes) > 0 {
		outputLimit = 48 << 20 // JSON/base64 framing of two 16 MiB views
	}
	out, logs := &capped{max: outputLimit, cancel: cancel}, &capped{max: 64 << 10, cancel: cancel}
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
	var exported snapshot
	if len(writes) > 0 {
		if e := json.Unmarshal(response, &exported); e != nil {
			return res, errors.New("invalid sandbox export")
		}
		response = exported.Response
	}
	if c.identities != nil {
		for _, s := range c.Sources {
			if c.identities[s.ID] == nil {
				continue
			}
			now, e := readEvidence(c.Root, s, nil, "")
			if e != nil || !os.SameFile(c.identities[s.ID], now) {
				return res, errors.New("evidence changed during hook")
			}
		}
	}
	return checkResponse(a, c, response, exported.Files, res)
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
