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
type executionSettings struct {
	localPack
	SiteProfile        string
	Hooks              hook.Site
	PlanFiles          pack.PlanFiles
	EngineParams       map[string]any
	Outputs            []runner.TraceOutput
	ReferenceRevisions []string
}

type executionPack struct {
	executionSettings
	RecoveryOnly bool
}

// The top-level position selects the default. Expand its legacy implicit
// grant once, before treating every entry as an independent selection.
func (d deployment) executions() []executionPack {
	entries := append([]executionPack{{executionSettings: d.executionSettings}}, d.ExecutionPacks...)
	if d.ReferenceRevisions == nil {
		if d.Reference != nil {
			entries[0].ReferenceRevisions = []string{d.Reference.Version}
		}
		for _, ref := range d.References {
			if ref != nil {
				entries[0].ReferenceRevisions = append(entries[0].ReferenceRevisions, ref.Version)
			}
		}
	}
	for i := range entries {
		if entries[i].ReferenceRevisions == nil {
			entries[i].ReferenceRevisions = []string{}
		}
	}
	return entries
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
	for i, p := range d.executions() {
		if err := register(p); err != nil {
			if i == 0 {
				return c, err
			}
			return c, fmt.Errorf("ExecutionPacks[%d]: %w", i-1, err)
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
	if e = p.checkEntry(src, ast, driver.Site); e != nil {
		return e
	}
	driver.PlanFiles, driver.Source = p.PlanFiles, ast.GitSource()
	if ast.Driver() == "nextflow" && images.CheckTasks(ctx, driver.Site, ast.Processes()) != nil {
		return errors.New("invalid Nextflow process image lock")
	}
	driver.FileOutputs = ast.FileOutputs() && ast.Driver() != "nextflow"
	c.Runs, c.Workflow, c.Hooks = svc, ast, p.Hooks
	if !p.RecoveryOnly {
		c.Environment = environment(ctx, driver.Site, driver.Work.Mount(), ast, p.Hooks, images)
	}
	c.Executor = &lifecycle.Executor{Store: db, Service: svc, Workflow: ast, Local: driver, Hooks: p.Hooks, Outputs: p.Outputs}
	return nil
}

// Site preparation can check the installed entry without starting a
// controller, probing the runtime or opening the control store.
func (p executionSettings) checkEntry(src *safefs.Root, ast *pack.AST, site runner.Site) error {
	if ast.Driver() == "nextflow" && len(p.Outputs) != 0 {
		return errors.New("unexpected Nextflow output override")
	}
	if site.CheckApptainerPath() != nil {
		return errors.New("invalid or unavailable site ApptainerPath")
	}
	if e := lifecycle.AdmitValidator(ast, site); e != nil {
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
	configured, e := os.Stat(site.Entry)
	if e != nil || !os.SameFile(admitted, configured) || !filepath.IsAbs(site.Entry) {
		return errors.New("engine entry differs from installed Pack")
	}
	source := ast.GitSource()
	if source.Commit != "" {
		dir, err := filepath.Abs(p.PackDir)
		if err != nil || site.Entry != filepath.Join(dir, ast.Entrypoint()) || source.Check(site.Entry) != nil {
			return errors.New("engine source differs from installed Pack")
		}
	}
	if site.NextflowProfile != "" && (!site.IncludeNextflowConfig || site.Engine != "nextflow") {
		return errors.New("NextflowProfile requires IncludeNextflowConfig on a Nextflow site")
	}
	if site.IncludeNextflowConfig {
		if source.Commit == "" {
			return errors.New("IncludeNextflowConfig requires a Nextflow Pack with upstream.git_root")
		}
		config, err := src.Read(filepath.Join(filepath.Dir(ast.Entrypoint()), "nextflow.config"))
		if err != nil {
			return errors.New("IncludeNextflowConfig requires nextflow.config beside the installed entry")
		}
		_ = config.Close()
	}
	if source.Commit == "" && (ast.Driver() == "custom" || ast.FileOutputs()) {
		raw, e := pack.Read(src, ast.Entrypoint(), 32<<20)
		if e != nil || pack.Digest(raw) != ast.EntrySHA256() {
			return errors.New("engine entry digest mismatch")
		}
	}
	return nil
}
