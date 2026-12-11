package main

import (
	"context"
	"encoding/json"
	"errors"
	"flag"
	"log"
	"net"
	"net/http"
	"os"
	"os/signal"
	"path/filepath"
	"syscall"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/sqlite"
	"github.com/ZichenYang-glitch/helixweave/internal/track"
)

type deployment struct {
	Reference                                                                *pack.Reference
	ScanRoots                                                                map[string]string
	PlanFiles                                                                pack.PlanFiles
	Outputs                                                                  []runner.TraceOutput
	Hooks                                                                    hook.Site
	Volumes                                                                  map[safefs.Role]string
	PackDir, PackLockSHA256, SiteProfile, Listen, Origin, SlotID, SidecarURL string
	HeavyRoles                                                               []string
	TemporaryCI                                                              bool
}

func serve(args []string) error {
	flags := flag.NewFlagSet("serve", flag.ContinueOnError)
	cfg := flags.String("config", "", "operator deployment JSON")
	static := flags.String("static-dir", "", "built workbench directory")
	if flags.Parse(args) != nil || flags.NArg() != 0 || *cfg == "" {
		return errors.New("serve requires --config")
	}
	var d deployment
	if e := loadConfig(*cfg, &d); e != nil {
		return e
	}
	host, _, e := net.SplitHostPort(d.Listen)
	if e != nil || net.ParseIP(host) == nil || !net.ParseIP(host).IsLoopback() {
		return errors.New("serve requires loopback listener")
	}
	ctx, cancel := signal.NotifyContext(context.Background(), os.Interrupt, syscall.SIGTERM)
	defer cancel()
	roots, e := safefs.OpenVolumes(d.Volumes, safefs.Options{TemporaryCI: d.TemporaryCI})
	if e != nil {
		return e
	}
	for _, r := range roots {
		defer func() { _ = r.Close() }()
	}
	db, e := openStore(ctx, roots[safefs.Database])
	if e != nil {
		return e
	}
	defer func() { _ = db.Close() }()
	src, e := openReference(d.PackDir)
	if e != nil {
		return e
	}
	defer func() { _ = src.Close() }()
	ast, e := pack.Load(src, d.PackLockSHA256)
	if e != nil {
		return e
	}
	driver, svc, e := control(ctx, db, roots, d.SiteProfile)
	if e != nil {
		return e
	}
	entry, e := src.Read(ast.Entrypoint())
	if e != nil {
		return e
	}
	defer func() { _ = entry.Close() }()
	admitted, e := entry.Stat()
	if e != nil {
		return e
	}
	configured, e := os.Stat(driver.Site.Entry)
	if e != nil || !os.SameFile(admitted, configured) || !filepath.IsAbs(driver.Site.Entry) {
		return errors.New("engine entry differs from installed Pack")
	}
	if ast.Driver() == "custom" {
		raw, e := pack.Read(src, ast.Entrypoint(), 32<<20)
		if e != nil || pack.Digest(raw) != ast.Revision() {
			return errors.New("custom engine entry digest mismatch")
		}
	}
	c := httpapi.Config{Store: db, Runs: svc, Workflow: ast, Hooks: d.Hooks, Origin: d.Origin}
	worker := &lifecycle.Executor{Store: db, Service: svc, Disk: lifecycle.Disk{Control: driver.DB, Work: driver.Work, Results: roots[safefs.Bundle], Verify: verifyAt}, Workflow: ast, Local: driver, Hooks: d.Hooks, PlanFiles: d.PlanFiles, Outputs: d.Outputs}
	c.Reference = d.Reference
	c.ReferenceSlots, e = ast.BindReference(roots[safefs.Reference], d.Reference)
	if e != nil {
		return e
	}
	if d.Reference != nil {
		if e = db.InstallReference(ctx, d.Reference.Name, d.Reference.Version, d.Reference.ClosureSHA256); e != nil {
			return e
		}
	}
	worker.Reference, worker.ReferenceSlots = d.Reference, c.ReferenceSlots
	interrupted, e := db.InterruptedPlans(ctx)
	if e != nil {
		return e
	}
	if e = worker.RestorePlans(ctx, interrupted); e != nil {
		return e
	}
	c.Executor = worker
	scanner := &pack.Scanner{Roots: map[string]*safefs.Root{}}
	for id, name := range d.ScanRoots {
		if !runner.ID.MatchString(id) {
			return errors.New("invalid scan root ID")
		}
		root, e := openReference(name)
		if e != nil {
			return e
		}
		defer func() { _ = root.Close() }()
		for role, private := range roots {
			if role != safefs.Reference && root.Overlaps(private) {
				return errors.New("scan root overlaps private volume")
			}
		}
		scanner.Roots[id] = root
	}
	c.Scanner = scanner
	c.Bundle = func(id string) (*bundle.Store, error) { return bundle.New(driver.DB, roots[safefs.Bundle], id) }
	trackCache := &track.Cache{}
	c.Tracks = func(id string) (*track.Server, error) {
		t, e := track.New(driver.DB, roots[safefs.Bundle], id)
		if e == nil {
			t.Cache = trackCache
		}
		return t, e
	}
	c.Manifest = func(id, g string) (m bundle.Manifest, digest string, err error) {
		raw, e := pack.Read(roots[safefs.Bundle], "runs/"+id+"/generations/"+g+"/manifest.json", 32<<20)
		if e != nil {
			return m, "", e
		}
		seal, e := pack.Read(driver.DB, "locks/"+id+"/publish-"+g, 4096)
		var rec struct{ Manifest string }
		if e != nil || json.Unmarshal(seal, &rec) != nil || pack.Digest(raw) != rec.Manifest {
			return m, "", errors.New("manifest seal mismatch")
		}
		e = json.Unmarshal(raw, &m)
		return m, rec.Manifest, e
	}
	c.Cleanup = func(ctx context.Context, p *lifecycle.Principal, op lifecycle.Cleanup) error {
		if done, e := db.CleanupAccess(ctx, p, op); done || e != nil {
			return e
		}
		b, e := c.Bundle(op.Run)
		if e != nil {
			return e
		}
		purge, del := cleanupFiles(driver, b)
		return lifecycle.Collect(ctx, db, b, purge, del, d.HeavyRoles, p, op)
	}
	if *static != "" {
		root, e := os.OpenRoot(*static)
		if e != nil {
			return e
		}
		defer func() { _ = root.Close() }()
		c.Static = root.FS()
	}
	if d.SidecarURL != "" {
		c.Slot, e = httpapi.NewRelay(d.SlotID, d.SidecarURL)
		if e != nil {
			return e
		}
	}
	handler, e := httpapi.New(c)
	if e != nil {
		return e
	}
	srv := &http.Server{Addr: d.Listen, Handler: handler, ReadHeaderTimeout: 5 * time.Second, ReadTimeout: 30 * time.Second, IdleTimeout: time.Minute, MaxHeaderBytes: 32 << 10, BaseContext: func(net.Listener) context.Context { return ctx }}
	exited := make(chan error, 1)
	go func() { exited <- srv.ListenAndServe() }()
	dispatch := time.NewTicker(250 * time.Millisecond)
	defer dispatch.Stop()
	ticker := time.NewTicker(time.Minute)
	defer ticker.Stop()
	for {
		select {
		case e := <-exited:
			return e
		case <-ctx.Done():
			return srv.Shutdown(context.Background())
		case <-dispatch.C:
			if err := worker.Poll(ctx); err != nil {
				log.Print("attempt reconciliation deferred")
			}
		case <-ticker.C:
			due, e := db.Due(ctx)
			if e != nil {
				log.Print("cleanup scan failed")
			}
			for _, op := range due {
				if c.Cleanup(ctx, nil, op) != nil {
					log.Print("cleanup deferred")
				}
			}
		}
	}
}
func openStore(ctx context.Context, root *safefs.Root) (*sqlite.Store, error) {
	dir, e := root.Directory(".")
	if e != nil {
		return nil, e
	}
	defer func() { _ = dir.Close() }()
	return sqlite.Open(ctx, dir)
}
