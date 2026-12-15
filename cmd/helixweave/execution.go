package main

import (
	"context"
	"errors"
	"fmt"
	"os"
	"path/filepath"

	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/sqlite"
)

// Execution settings are local to one locked Pack. No implicit inheritance
// of hooks, engine options or reference access from the default workflow.
type executionPack struct {
	PackDir, PackLockSHA256, SiteProfile string
	Hooks                                hook.Site
	PlanFiles                            pack.PlanFiles
	EngineParams                         map[string]any
	Outputs                              []runner.TraceOutput
	ReferenceRevisions                   []string
	RecoveryOnly                         bool
}

func (d deployment) executors(ctx context.Context, db *sqlite.Store, roots map[safefs.Role]*safefs.Root, scanner *pack.Scanner) (httpapi.Config, error) {
	var c httpapi.Config
	registry, err := pack.NewReferenceRegistry(roots[safefs.Reference], d.Reference, d.References)
	if err != nil {
		return c, err
	}
	disk := lifecycle.Disk{Control: roots[safefs.Database], Work: roots[safefs.Work], Results: roots[safefs.Bundle], Verify: verifyAt, PrepareTracks: d.TrackPrecompute.Freeze}
	versions := &lifecycle.Versions{ByLock: map[string]*lifecycle.Executor{}, Control: disk.Control, Load: db.RunBinding}
	var images runner.ImageAdmission
	register := func(p executionPack) error {
		var next httpapi.Config
		if err := p.load(ctx, db, roots, &images, &next); err != nil {
			return err
		}
		lock := next.Workflow.LockDigest()
		if versions.ByLock[lock] != nil {
			return errors.New("duplicate execution version")
		}
		sources, err := registry.Register(next.Workflow, p.ReferenceRevisions)
		if err != nil {
			return err
		}
		sources.Scanner, sources.Engine = scanner, p.EngineParams
		next.InputSources = sources
		next.Executor.Sources, next.Executor.Disk = sources, disk
		versions.ByLock[lock] = next.Executor
		if p.RecoveryOnly {
			return nil
		}
		if c.Workflow == nil {
			c = next
			return nil
		}
		return c.RegisterActive(next)
	}
	main := executionPack{
		PackDir: d.PackDir, PackLockSHA256: d.PackLockSHA256, SiteProfile: d.SiteProfile,
		Hooks: d.Hooks, PlanFiles: d.PlanFiles, EngineParams: d.EngineParams,
		Outputs: d.Outputs, ReferenceRevisions: d.ReferenceRevisions,
	}
	if err := register(main); err != nil {
		return c, err
	}
	for i, p := range d.ExecutionPacks {
		if p.ReferenceRevisions == nil {
			p.ReferenceRevisions = []string{}
		}
		if err := register(p); err != nil {
			return c, fmt.Errorf("ExecutionPacks[%d]: %w", i, err)
		}
	}
	if err := registerCatalog(&c, d.ReadOnlyPacks); err != nil {
		return c, err
	}
	c.Store, c.Origin, c.DraftWorkflow = db, d.Origin, db.DraftWorkflow
	c.Runs.Versions, c.Executor.Versions = versions, versions
	db.ProjectDraft = c.ProjectDraft
	for _, ref := range registry.Registered() {
		if err := db.InstallReference(ctx, ref.Name, ref.Version, ref.ClosureSHA256); err != nil {
			return c, err
		}
	}
	return c, nil
}

func (p executionPack) load(ctx context.Context, db *sqlite.Store, roots map[safefs.Role]*safefs.Root, images *runner.ImageAdmission, c *httpapi.Config) error {
	src, e := openReference(p.PackDir)
	if e != nil {
		return e
	}
	defer func() { _ = src.Close() }()
	ast, e := pack.Load(src, p.PackLockSHA256)
	if e != nil {
		return e
	}
	driver, svc, e := control(db, roots, p.SiteProfile)
	if e != nil {
		return e
	}
	if driver.Site.CheckApptainerPath() != nil {
		return errors.New("invalid or unavailable site ApptainerPath")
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
	driver.PlanFiles = p.PlanFiles
	driver.Source = ast.GitSource()
	if driver.Source.Commit != "" {
		dir, err := filepath.Abs(p.PackDir)
		if err != nil || driver.Site.Entry != filepath.Join(dir, ast.Entrypoint()) || driver.Source.Check(driver.Site.Entry) != nil {
			return errors.New("engine source differs from installed Pack")
		}
	}
	if driver.Site.IncludeNextflowConfig {
		if driver.Source.Commit == "" {
			return errors.New("IncludeNextflowConfig requires a Nextflow Pack with upstream.git_root")
		}
		config, err := src.Read(filepath.Join(filepath.Dir(ast.Entrypoint()), "nextflow.config"))
		if err != nil {
			return errors.New("IncludeNextflowConfig requires nextflow.config beside the installed entry")
		}
		_ = config.Close()
	}
	if ast.Driver() == "nextflow" {
		if len(p.Outputs) != 0 || images.CheckTasks(ctx, driver.Site, ast.Processes()) != nil {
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
	c.Runs, c.Workflow, c.Hooks = svc, ast, p.Hooks
	if !p.RecoveryOnly {
		c.Environment = environment(ctx, driver.Site, driver.Work.Mount(), ast, p.Hooks, images)
	}
	c.Executor = &lifecycle.Executor{Store: db, Service: svc, Workflow: ast, Local: driver, Hooks: p.Hooks, Outputs: p.Outputs}
	return nil
}
