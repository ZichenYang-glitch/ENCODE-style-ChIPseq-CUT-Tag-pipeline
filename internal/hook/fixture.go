package hook

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"os"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Fixture runs the conformance site's content-addressed Python engine on a
// rendered sample sheet. Named fixtures use a private, size-limited tmpfs.
func (site Site) Fixture(ctx context.Context, script []byte, revision string, sheet []byte, plan map[string][]byte, named bool) (map[string][]byte, error) {
	if pack.Digest(script) != revision {
		return nil, errors.New("fixture upstream revision mismatch")
	}
	dir, e := os.MkdirTemp("", "helixweave-fixture-")
	if e != nil {
		return nil, e
	}
	defer func() { _ = os.RemoveAll(dir) }()
	root, e := safefs.Open(safefs.Work, dir, safefs.Options{TemporaryCI: true})
	if e != nil {
		return nil, e
	}
	defer func() { _ = root.Close() }()
	if e = root.EnsureDir("plan"); e != nil {
		return nil, e
	}
	for name, data := range plan {
		if e = root.Write(name, bytes.NewReader(data), false); e != nil {
			return nil, e
		}
	}
	rt, e := site.stageRuntime(dir, root, "python", script)
	if e != nil {
		return nil, e
	}
	var writes []string
	limit := 1 << 20
	if named {
		writes = []string{"results"}
		limit = 24 << 20
	}
	argv, e := sandbox(dir, "python", rt, writes, nil)
	if e != nil {
		return nil, e
	}
	ctx, cancel := context.WithTimeout(ctx, 10*time.Second)
	defer cancel()
	out, logs := &capped{max: limit, cancel: cancel}, &capped{max: 64 << 10, cancel: cancel}
	_, e = proctree.Run(ctx, site.Processes, argv, bytes.NewReader(sheet), out, logs)
	if e != nil || out.exceeded || logs.exceeded {
		return nil, errors.New("fixture engine failed")
	}
	if !named {
		return map[string][]byte{"stdout": out.buf.Bytes()}, nil
	}
	var files snapshot
	if json.Unmarshal(out.buf.Bytes(), &files) != nil {
		return nil, errors.New("invalid fixture outputs")
	}
	return files.Files, nil
}
