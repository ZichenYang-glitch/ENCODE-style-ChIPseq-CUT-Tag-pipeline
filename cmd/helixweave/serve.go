package main

import (
	"context"
	"crypto/sha256"
	"embed"
	"errors"
	"flag"
	"fmt"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"io"
	"io/fs"
	"log"
	"net"
	"net/http"
	"os"
	"os/exec"
	"os/signal"
	"path/filepath"
	"reflect"
	"strings"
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

// The wildcard also matches the tracked .keep in source-only checkouts.
// Release builds populate this directory with the checked workbench artifact.
//
//go:embed dist/*
var workbench embed.FS

type localPack struct {
	PackDir, PackLockSHA256 string
}

type deployment struct {
	Reference                                                                *pack.Reference
	References                                                               []*pack.Reference
	ReadOnlyPacks                                                            []localPack `json:",omitempty"`
	ScanRoots                                                                map[string]string
	PlanFiles                                                                pack.PlanFiles
	EngineParams                                                             map[string]any
	Outputs                                                                  []runner.TraceOutput
	Hooks                                                                    hook.Site
	Volumes                                                                  map[safefs.Role]string
	PackDir, PackLockSHA256, SiteProfile, Listen, Origin, SlotID, SidecarURL string
	HeavyRoles                                                               []string
	TrackPrecompute                                                          track.Budget `json:"track_precompute"`
	TemporaryCI                                                              bool
}

func (p localPack) register(c *httpapi.Config) error {
	if p.PackDir == "" {
		return errors.New("missing PackDir")
	}
	src, err := openReference(p.PackDir)
	if err != nil {
		return err
	}
	defer func() { _ = src.Close() }()
	wf, err := pack.Load(src, p.PackLockSHA256)
	if err != nil {
		return err
	}
	return c.RegisterReadOnly(wf)
}

func registerCatalog(c *httpapi.Config, entries []localPack) error {
	for i, p := range entries {
		if err := p.register(c); err != nil {
			return fmt.Errorf("ReadOnlyPacks[%d]: %w", i, err)
		}
	}
	return nil
}

// The same deployment file describes both the active site and the catalog.
// Reject a mixed edit instead of silently applying only part of it.
func reloadCatalog(path string, running deployment, active *pack.AST, handler *httpapi.Handler) error {
	var next deployment
	if err := loadConfig(path, &next); err != nil {
		return errors.New("cannot read deployment")
	}
	entries := next.ReadOnlyPacks
	running.ReadOnlyPacks, next.ReadOnlyPacks = nil, nil
	if !reflect.DeepEqual(running, next) {
		return errors.New("changes outside ReadOnlyPacks require restart")
	}
	candidate := httpapi.Config{Workflow: active}
	if err := registerCatalog(&candidate, entries); err != nil {
		return errors.New("invalid ReadOnlyPacks")
	}
	return handler.ReplaceReadOnly(candidate)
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
	db.ProjectDraft = ast.ProjectStoredDraft
	driver, svc, e := control(db, roots, d.SiteProfile)
	if e != nil {
		return e
	}
	if e = lifecycle.AdmitValidator(ast, driver.Site); e != nil {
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
	driver.PlanFiles = d.PlanFiles
	driver.Source = ast.GitSource()
	if driver.Source.Commit != "" {
		dir, err := filepath.Abs(d.PackDir)
		if err != nil || driver.Site.Entry != filepath.Join(dir, ast.Entrypoint()) || driver.Source.Check(driver.Site.Entry) != nil {
			return errors.New("engine source differs from installed Pack")
		}
	}
	if ast.Driver() == "nextflow" {
		if len(d.Outputs) != 0 || driver.Site.CheckImages(ctx, ast.Processes()) != nil {
			return errors.New("invalid Nextflow process image lock")
		}
	}
	if ast.Driver() == "custom" || ast.Driver() == "nextflow" && driver.Source.Commit == "" {
		driver.FileOutputs = ast.Driver() == "custom" && ast.FileOutputs()
		raw, e := pack.Read(src, ast.Entrypoint(), 32<<20)
		if e != nil || pack.Digest(raw) != ast.EntrySHA256() {
			return errors.New("engine entry digest mismatch")
		}
	}
	c := httpapi.Config{Store: db, Runs: svc, Workflow: ast, Hooks: d.Hooks, Origin: d.Origin}
	if err := registerCatalog(&c, d.ReadOnlyPacks); err != nil {
		return err
	}
	if d.TrackPrecompute.Bytes < 0 {
		return errors.New("invalid precompute budget")
	}
	worker := &lifecycle.Executor{Store: db, Service: svc, Disk: lifecycle.Disk{Control: driver.DB, Work: driver.Work, Results: roots[safefs.Bundle], Verify: verifyAt, PrepareTracks: d.TrackPrecompute.Freeze}, Workflow: ast, Local: driver, Hooks: d.Hooks, Outputs: d.Outputs}
	// Reconciliation can checkpoint an interrupted Attempt. Admit the
	// configured source before that first opportunity to persist evidence.
	if e = reconcile(ctx, db, driver, svc, worker.Disk, roots[safefs.Bundle], func(q *lifecycle.PublicationQuarantined) { log.Print(q) }); e != nil {
		return e
	}
	c.InputSources, e = ast.Register(roots[safefs.Reference], d.Reference, d.References)
	if e != nil {
		return e
	}
	c.Engine = d.EngineParams
	registered := d.References
	if d.Reference != nil {
		registered = []*pack.Reference{d.Reference}
	}
	for _, ref := range registered {
		if e = db.InstallReference(ctx, ref.Name, ref.Version, ref.ClosureSHA256); e != nil {
			return e
		}
	}
	c.Environment = environment(ctx, driver.Site, ast, d.Hooks)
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
	// Recovery checks the sealed site's digest, including the engine inputs.
	worker.Sources = c.InputSources
	interrupted, e := db.InterruptedPlans(ctx)
	if e != nil {
		return e
	}
	if e = worker.RestorePlans(ctx, interrupted); e != nil {
		return e
	}
	c.Executor = worker
	verified := &bundle.VerifiedFiles{}
	defer verified.Close()
	c.TrackCache = &track.Cache{}
	c.Bundle = func(id string) (*bundle.Store, error) {
		b, e := bundle.New(driver.DB, roots[safefs.Bundle], id)
		if e == nil {
			b.Verified = verified
			b.Verifier = controlVerifier
		}
		return b, e
	}
	openBundle := c.Bundle
	c.Cleanup = func(ctx context.Context, p *lifecycle.Principal, op lifecycle.Cleanup) error {
		if done, e := db.CleanupAccess(ctx, p, op); done || e != nil {
			return e
		}
		b, e := openBundle(op.Run)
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
	} else {
		c.Static, e = fs.Sub(workbench, "dist")
		if e != nil {
			return e
		}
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
	// One worker serializes operator requests without blocking task polling.
	refresh := make(chan os.Signal, 1)
	signal.Notify(refresh, syscall.SIGHUP)
	defer signal.Stop(refresh)
	go func() {
		for {
			select {
			case <-ctx.Done():
				return
			case <-refresh:
				if err := reloadCatalog(*cfg, d, ast, handler); err != nil {
					log.Printf("catalog reload rejected, previous catalog retained: %v", err)
				} else {
					log.Print("read-only catalog reloaded")
				}
			}
		}
	}()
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
				if q, ok := errors.AsType[*lifecycle.PublicationQuarantined](err); ok {
					log.Print(q)
				} else {
					log.Print("attempt reconciliation deferred")
				}
			}
		case <-ticker.C:
			if err := recoverCleanups(ctx, db, driver, roots[safefs.Bundle]); err != nil {
				log.Print("pending cleanup deferred")
			}
			if interrupted, err := db.InterruptedPlans(ctx); err != nil || worker.RestorePlans(ctx, interrupted) != nil {
				log.Print("pending preflight deferred")
			}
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

// Volumes, Pack and reference closure have passed admission before this probe.
func environment(ctx context.Context, site runner.Site, ast *pack.AST, hooks hook.Site) httpapi.Environment {
	ctx, cancel := context.WithTimeout(ctx, 8*time.Second)
	defer cancel()
	exe, err := os.Executable()
	env := httpapi.Environment{Isolation: "unavailable", Cleanup: "local_controller", Reference: true}
	if err == nil {
		report, e := proctree.Run(ctx, site.Config, []string{exe, "__probe"}, nil, io.Discard, io.Discard)
		if e == nil && !report.Residual && report.ExitCode == 0 {
			env.Isolation, env.Cleanup = report.Level, report.Scope
		}
	}
	if ast.Driver() == "nextflow" {
		images := map[string]bool{}
		for _, ref := range site.TaskImages {
			images[ref.SHA256] = true
		}
		env.Containers = len(images)
		prog, err := os.Stat(site.Program)
		env.Offline = err == nil && prog.Mode().IsRegular() && prog.Mode()&0111 != 0 && site.CheckImages(ctx, ast.Processes()) == nil
		if site.Runtime == "apptainer" {
			_, err := exec.LookPath("apptainer")
			env.Offline = env.Offline && err == nil
		}
	} else {
		switch site.Runtime {
		case "local":
			f, e := os.Stat(site.Program)
			env.Offline = e == nil && f.Mode().IsRegular() && f.Mode()&0111 != 0
		case "docker":
			env.Containers = 1
			_, digest, ok := strings.Cut(site.Image, "@sha256:")
			if ok && runner.SHA.MatchString(digest) {
				cmd := exec.CommandContext(ctx, "/usr/bin/docker", "--host", "unix:///var/run/docker.sock", "image", "inspect", "--", site.Image)
				cmd.Env = []string{"PATH=/usr/bin:/bin"}
				env.Offline = cmd.Run() == nil
			}
		case "apptainer":
			env.Containers = 1
			f, e := os.Open(site.Image)
			if e == nil {
				defer func() { _ = f.Close() }()
				h := sha256.New()
				_, e = io.Copy(h, f)
				_, tool := os.Stat("/usr/bin/apptainer")
				env.Offline = tool == nil && e == nil && fmt.Sprintf("%x", h.Sum(nil)) == site.ImageSHA
			}
		}
	}
	if env.Offline {
		env.Available = env.Containers
	}
	env.Offline = env.Offline && ast.Driver() == site.Engine
	for _, name := range []string{"validate", "plan", "extract", "qc"} {
		if h, _, ok := ast.Hook(name); ok {
			if _, ok := hooks.Interpreters[h.Interpreter]; !ok {
				env.Offline = false
			}
		}
	}
	return env
}
