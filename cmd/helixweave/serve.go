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
	"syscall"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/sqlite"
	"github.com/ZichenYang-glitch/helixweave/internal/track"
)

type deployment struct {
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
	defer func() {
		for _, r := range roots {
			_ = r.Close()
		}
	}()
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
	c := httpapi.Config{Store: db, Runs: svc, Workflow: ast, Hooks: d.Hooks, Origin: d.Origin}
	c.Bundle = func(id string) (*bundle.Store, error) { return bundle.New(driver.DB, roots[safefs.Bundle], id) }
	c.Tracks = func(id string) (*track.Server, error) { return track.New(driver.DB, roots[safefs.Bundle], id) }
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
	ticker := time.NewTicker(time.Minute)
	defer ticker.Stop()
	for {
		select {
		case e := <-exited:
			return e
		case <-ctx.Done():
			return srv.Shutdown(context.Background())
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
