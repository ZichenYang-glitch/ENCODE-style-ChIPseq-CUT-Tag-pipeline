package main

import (
	"context"
	"errors"
	"fmt"
	"log"
	"os"
	"path/filepath"
	"sync"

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
	PackVersion        string `json:",omitempty"`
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

// Admit the entire deployment before opening or changing the control store.
// Keep the measured snapshots for the service, including recovery-only versions.
func (d deployment) executors(ctx context.Context, roots map[safefs.Role]*safefs.Root, scanner *pack.Scanner) (httpapi.Config, []*pack.Reference, error) {
	var c httpapi.Config
	registry, err := pack.NewReferenceRegistry(roots[safefs.Reference], d.Reference, d.References)
	if err != nil {
		return c, nil, fmt.Errorf("site.Reference 或 References: %w", err)
	}
	disk := lifecycle.Disk{Control: roots[safefs.Database], Work: roots[safefs.Work], Results: roots[safefs.Bundle], Verify: verifyAt, PrepareTracks: d.TrackPrecompute.Freeze}
	versions := &lifecycle.Versions{ByLock: map[string]*lifecycle.Executor{}, Control: disk.Control}
	var images runner.ImageAdmission
	planReady := sync.OnceValue(func() bool {
		if !probePlanMount(ctx) {
			log.Print("无法建立只读计划挂载。通用 doctor 未检查此项。请管理员核对临时目录、非特权用户和挂载命名空间及 mount_setattr 支持，修复后重启站点。")
			return false
		}
		return true
	})
	register := func(p executionPack) error {
		var next httpapi.Config
		if err := p.load(ctx, roots, &images, &next); err != nil {
			return err
		}
		lock := next.Workflow.LockDigest()
		if versions.ByLock[lock] != nil {
			return errors.New("duplicate execution version")
		}
		sources, err := registry.Register(next.Workflow, p.ReferenceRevisions)
		if err != nil {
			return fmt.Errorf("ReferenceRevisions: %w", err)
		}
		sources.Scanner, sources.Engine = scanner, p.EngineParams
		next.InputSources = sources
		next.Environment.Reference = next.Workflow.ReferenceReady(sources)
		next.Environment.HasParameterFile = p.PlanFiles.ForDriver(next.Workflow.Driver()).Parameters != ""
		next.Executor.Sources, next.Executor.Disk = sources, disk
		versions.ByLock[lock] = next.Executor
		if p.RecoveryOnly {
			return nil
		}
		if next.Executor.Local.NeedsPlanMount() && !planReady() {
			next.Environment.Isolation = "unavailable"
		}
		if c.Workflow == nil {
			c = next
			return nil
		}
		return c.RegisterActive(next)
	}
	for i, p := range d.executions() {
		if err := register(p); err != nil {
			// Only consult the approved identity on failure. A broken lock
			// cannot supply a trusted workflow ID.
			if lock, e := p.identity(); e == nil {
				err = fmt.Errorf("%w（%s@%s 未加载，站点启动失败）", err, lock.ID, lock.Version)
			} else {
				err = fmt.Errorf("%w（无法核实流程身份，站点启动失败）", err)
			}
			if i == 0 {
				return c, nil, fmt.Errorf("site.%w", err)
			}
			return c, nil, fmt.Errorf("site.ExecutionPacks[%d].%w", i-1, err)
		}
	}
	if err := registerCatalog(&c, d.ReadOnlyPacks); err != nil {
		return c, nil, err
	}
	c.Origin, c.Executor.Versions = d.Origin, versions
	return c, registry.Registered(), nil
}

func bindExecutors(ctx context.Context, db *sqlite.Store, c *httpapi.Config, refs []*pack.Reference) error {
	versions := c.Executor.Versions
	versions.Load = db.RunBinding
	db.CacheAbsent = c.Executor.Local.CacheAbsent
	for _, x := range versions.ByLock {
		x.Store, x.Service = db, bindController(db, x.Local)
	}
	c.Store, c.DraftWorkflow = db, db.DraftWorkflow
	c.Runs, db.ProjectDraft = c.Executor.Service, c.ProjectDraft
	c.Runs.Versions = versions
	for _, ref := range refs {
		if err := db.InstallReference(ctx, ref.Name, ref.Version, ref.ClosureSHA256); err != nil {
			return err
		}
	}
	return nil
}

func (p executionPack) load(ctx context.Context, roots map[safefs.Role]*safefs.Root, images *runner.ImageAdmission, c *httpapi.Config) error {
	if p.PackDir == "" {
		return errors.New("PackDir 请指定已安装的执行包目录")
	}
	src, e := openReference(p.PackDir)
	if e != nil {
		return errors.New("PackDir 无法读取，请检查目录和权限")
	}
	defer func() { _ = src.Close() }()
	ast, e := pack.Load(src, p.PackLockSHA256)
	if e != nil {
		return errors.New("PackDir 请核对 pack.lock.json 与站点已确认的 PackLockSHA256，并恢复完整的同版 Pack")
	}
	site, e := p.checkExecution(src, ast, false)
	if e != nil {
		return e
	}
	if !p.RecoveryOnly {
		if err := checkHostBinding(site); err != nil {
			return err
		}
	}
	if ast.Driver() == "nextflow" && images.CheckTasks(ctx, site, ast.Processes()) != nil {
		return errors.New("SiteProfile.TaskImages 请核对 Runtime、Version、各镜像键的摘要与本地可用性")
	}
	driver := &runner.Local{Site: site, DB: roots[safefs.Database], Work: roots[safefs.Work],
		PlanFiles: p.PlanFiles, Source: ast.GitSource(), FileOutputs: ast.FileOutputs() && ast.Driver() != "nextflow"}
	if len(ast.InternalImages()) > 0 {
		driver.OutputProcesses = ast.OutputProcesses()
	}
	c.Workflow, c.Hooks = ast, p.Hooks
	if !p.RecoveryOnly {
		c.Environment = environment(ctx, site, driver.Work.Mount(), ast, p.Hooks, images)
	}
	c.Executor = &lifecycle.Executor{Workflow: ast, Local: driver, Hooks: p.Hooks, Outputs: p.Outputs}
	return nil
}

// An offline catalog preview can describe a candidate before the host is
// configured. Report the missing binding there and require it on activation.
func checkHostBinding(site runner.Site) error {
	if !runner.SHA.MatchString(site.Profile) {
		return errors.New("SiteProfile.Profile 请填写核准的环境摘要")
	}
	if !runner.ID.MatchString(site.Endpoint) || site.Version == "" {
		return errors.New("SiteProfile 请核对 Endpoint 和 Version")
	}
	return site.CheckCommandBindings()
}

// The Pack lock covers workflow.yaml, including review_only. A review
// copy can describe the entire output contract for inspection. It has
// never been an execution version, including for recovery.
func (p executionPack) checkExecution(src *safefs.Root, ast *pack.AST, adding bool) (runner.Site, error) {
	var site runner.Site
	if ast.ReviewOnly() {
		return site, errors.New("PackDir 的 workflow.yaml 声明 review_only，仅供核对。请使用站点已授权的执行版本")
	}
	if p.PackVersion != "" && p.PackVersion != ast.Version() {
		return site, errors.New("PackVersion 与核准锁中的版本不一致")
	}
	if err := loadSiteConfig(p.SiteProfile, "SiteProfile", &site); err != nil {
		return site, err
	}
	if site.Engine != ast.Driver() {
		return site, errors.New("SiteProfile.Engine must match the installed Pack")
	}
	if !p.RecoveryOnly {
		// Legacy custom sites may open their reference views without a plan.
		noPlan := ast.Driver() == "custom" && p.PlanFiles == (pack.PlanFiles{}) && len(p.EngineParams) == 0
		if adding || !noPlan {
			if err := ast.CheckPlanLayout(p.PlanFiles.ForDriver(ast.Driver()), p.EngineParams); err != nil {
				return site, fmt.Errorf("PlanFiles 或 EngineParams: %w", err)
			}
		}
	}
	if err := p.checkEntry(src, ast, site); err != nil {
		return site, fmt.Errorf("SiteProfile.Entry 或 TableValidator: %w", err)
	}
	return site, nil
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
		if err != nil || site.Entry != filepath.Join(dir, ast.Entrypoint()) {
			return errors.New("engine source differs from installed Pack")
		}
		// Load just measured the entire Git tree through src. Reopen the
		// configured path without links and bind it to that same root.
		current, err := openReference(dir)
		if err != nil {
			return errors.New("engine source unavailable")
		}
		defer func() { _ = current.Close() }()
		if current.Mount() != src.Mount() {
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
	return ast.CheckEntryDigest(src)
}
