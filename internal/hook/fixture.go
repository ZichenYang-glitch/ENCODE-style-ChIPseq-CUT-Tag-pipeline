package hook

import (
	"bytes"
	"context"
	"errors"
	"os"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Fixture runs the conformance site's content-addressed Python engine on a
// rendered sample sheet. This profile has only stdin and stdout for data.
func (site Site) Fixture(ctx context.Context, script []byte, revision string, sheet []byte) ([]byte, error) {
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
	rt, e := site.stageRuntime(dir, root, "python", script)
	if e != nil {
		return nil, e
	}
	argv, e := sandbox(dir, "python", rt, nil, nil)
	if e != nil {
		return nil, e
	}
	ctx, cancel := context.WithTimeout(ctx, 10*time.Second)
	defer cancel()
	out, logs := &capped{max: 1 << 20, cancel: cancel}, &capped{max: 64 << 10, cancel: cancel}
	_, e = proctree.Run(ctx, site.Processes, argv, bytes.NewReader(sheet), out, logs)
	if e != nil || out.exceeded || logs.exceeded {
		return nil, errors.New("fixture engine failed")
	}
	return out.buf.Bytes(), nil
}
