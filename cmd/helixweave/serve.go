package main

import (
	"context"
	"embed"
	"encoding/json/jsontext"
	jsonv2 "encoding/json/v2"
	"errors"
	"flag"
	"fmt"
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
	"strconv"
	"strings"
	"syscall"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/sqlite"
	"github.com/ZichenYang-glitch/helixweave/internal/track"
	"golang.org/x/sys/unix"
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
	executionSettings
	ManagedSite                        bool            `json:",omitempty"`
	ExecutionPacks                     []executionPack `json:",omitempty"`
	Reference                          *pack.Reference
	References                         []*pack.Reference
	ReadOnlyPacks                      []localPack `json:",omitempty"`
	ScanRoots                          map[string]string
	Volumes                            map[safefs.Role]string
	Listen, Origin, SlotID, SidecarURL string
	HeavyRoles                         []string
	TrackPrecompute                    track.Budget `json:"track_precompute"`
	TemporaryCI                        bool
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
	running.ManagedSite = next.ManagedSite // installer metadata does not change runtime settings
	if !reflect.DeepEqual(running, next) {
		return errors.New("changes outside ReadOnlyPacks require restart")
	}
	candidate := httpapi.Config{Workflow: active}
	if err := registerCatalog(&candidate, entries); err != nil {
		return errors.New("invalid ReadOnlyPacks")
	}
	return handler.ReplaceReadOnly(candidate)
}

// Drafts can contain placeholders. Reject them during typed site decoding,
// preserving the decoder's field path without printing the private value.
var errPlaceholder = errors.New("请补齐占位值，禁止建号和启动")
var siteStrings = jsonv2.UnmarshalFromFunc(func(d *jsontext.Decoder, v *string) error {
	if d.PeekKind() != '"' {
		return errors.ErrUnsupported
	}
	token, err := d.ReadToken()
	if err != nil {
		return err
	}
	*v = token.String()
	if strings.HasPrefix(*v, "<") && strings.Contains(*v, ">") {
		return errPlaceholder
	}
	return nil
})

func loadSiteConfig(path, label string, dst any) error {
	raw, err := os.ReadFile(path)
	if err != nil {
		return fmt.Errorf("%s 请检查配置文件路径和权限", label)
	}
	_, err = parseManifest(raw, dst, siteStrings)
	if err == nil {
		return nil
	}
	var ptr jsontext.Pointer
	if e, ok := errors.AsType[*jsonv2.SemanticError](err); ok {
		ptr = e.JSONPointer
	} else if e, ok := errors.AsType[*jsontext.SyntacticError](err); ok {
		ptr = e.JSONPointer
	}
	for token := range ptr.Tokens() {
		if _, err := strconv.Atoi(token); err == nil {
			label += "[" + token + "]"
		} else {
			label += "." + token
		}
	}
	if errors.Is(err, errPlaceholder) {
		return fmt.Errorf("%s %w", label, errPlaceholder)
	}
	return fmt.Errorf("%s 请检查 JSON、字段类型和重复拼写", label)
}

func serve(args []string) error {
	flags := flag.NewFlagSet("serve", flag.ContinueOnError)
	cfg := flags.String("config", "", "operator deployment JSON")
	static := flags.String("static-dir", "", "built workbench directory")
	if flags.Parse(args) != nil || flags.NArg() != 0 || *cfg == "" {
		return errors.New("serve requires --config")
	}
	return serveSite(*cfg, *static, "", "")
}

// Private entry from the installed launcher. Keep the operator's working
// directory and the original deployment bytes, including relative paths.
func startSite(args []string) error {
	if len(args) < 2 || len(args) > 3 || args[1] == "" {
		return errors.New("请使用 ./start-site 指定站点配置")
	}
	var user string
	if len(args) == 3 {
		user = args[2]
		if user == "" || len(user) > 128 {
			return errors.New("请指定首个管理员用户名")
		}
	}
	return serveSite(args[0], "", args[1], user)
}

func serveSite(cfg, static, demo, user string) error {
	var d deployment
	if e := loadSiteConfig(cfg, "site", &d); e != nil {
		return e
	}
	if !runner.SHA.MatchString(d.PackLockSHA256) {
		return errors.New("site.PackLockSHA256 缺少站点已确认的锁摘要，禁止建号和启动")
	}
	for i, p := range d.ExecutionPacks {
		if !runner.SHA.MatchString(p.PackLockSHA256) {
			return fmt.Errorf("site.ExecutionPacks[%d].PackLockSHA256 缺少站点已确认的锁摘要，禁止建号和启动", i)
		}
	}
	if demo != "" {
		for _, path := range d.Volumes {
			dir, err := filepath.Abs(path)
			if err != nil || dir == demo || strings.HasPrefix(dir, demo+"/") {
				return errors.New("demo-state 仅供 ./start-demo 使用，请选择独立站点卷")
			}
		}
	}
	host, _, e := net.SplitHostPort(d.Listen)
	if e != nil || net.ParseIP(host) == nil || !net.ParseIP(host).IsLoopback() {
		return errors.New("serve requires loopback listener")
	}
	ctx, cancel := signal.NotifyContext(context.Background(), os.Interrupt, syscall.SIGTERM)
	defer cancel()
	roots, e := safefs.OpenVolumes(d.Volumes, safefs.Options{TemporaryCI: d.TemporaryCI})
	if e != nil {
		return fmt.Errorf("site.Volumes 请核对四个卷及目录权限: %w", e)
	}
	for _, r := range roots {
		defer func() { _ = r.Close() }()
	}
	if d.TrackPrecompute.Bytes < 0 {
		return errors.New("invalid precompute budget")
	}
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
	c, refs, e := d.executors(ctx, roots, scanner)
	if e != nil {
		return e
	}
	db, e := openStore(ctx, roots[safefs.Database])
	if e != nil {
		return e
	}
	defer func() { _ = db.Close() }()
	if e = bindExecutors(ctx, db, &c, refs); e != nil {
		return e
	}
	if user != "" {
		if bootstrap(ctx, db, user) != nil {
			return errors.New("账号初始化失败。请检查密码。已有账号时去掉 --bootstrap。")
		}
		fmt.Println("首个管理员已创建。以后启动请去掉 --bootstrap。")
	}
	worker, ast := c.Executor, c.Workflow
	driver := worker.Local
	// All execution versions are admitted before recovery can change a Run.
	if e = reconcile(ctx, db, driver, c.Runs, worker.Disk, roots[safefs.Bundle], func(q *lifecycle.PublicationQuarantined) { log.Print(q) }); e != nil {
		return e
	}
	interrupted, e := db.InterruptedPlans(ctx)
	if e != nil {
		return e
	}
	if e = worker.RestorePlans(ctx, interrupted); e != nil {
		return e
	}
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
	if static != "" {
		root, e := os.OpenRoot(static)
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
				if err := reloadCatalog(cfg, d, ast, handler); err != nil {
					log.Printf("catalog reload rejected, previous catalog retained: %v", err)
				} else {
					log.Print("read-only catalog reloaded")
				}
			}
		}
	}()
	if demo != "" {
		if d.Origin == "http://"+d.Listen {
			fmt.Printf("正在启动本机站点。启动成功后打开 %s/workflows\n", d.Origin)
		} else {
			fmt.Println("请核对 Listen 和 Origin，用本站配置的地址打开 /workflows。")
		}
		fmt.Println("登录后选择 Ready → New Run 或 Resume Draft → Review。按 Ctrl+C 停止。排错见 SITE.md。")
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

// Exercise the same private mounts and capability drop as Launch without
// opening any plan, changing the server namespace or starting a workload.
func probePlanMount(ctx context.Context) bool {
	exe, err := os.Executable()
	if err != nil {
		return false
	}
	dir, err := os.MkdirTemp("", "helixweave-mount-")
	if err != nil {
		return false
	}
	defer func() { _ = os.RemoveAll(dir) }()
	if os.MkdirAll(filepath.Join(dir, "cache/config"), 0700) != nil || os.Mkdir(filepath.Join(dir, "plan"), 0700) != nil {
		return false
	}
	ctx, cancel := context.WithTimeout(ctx, 8*time.Second)
	defer cancel()
	cmd := exec.CommandContext(ctx, exe, "__probe", "plan")
	cmd.Dir = dir
	same := func(id int) []syscall.SysProcIDMap {
		return []syscall.SysProcIDMap{{ContainerID: id, HostID: id, Size: 1}}
	}
	cmd.SysProcAttr = &syscall.SysProcAttr{Cloneflags: unix.CLONE_NEWUSER, UidMappings: same(os.Getuid()), GidMappings: same(os.Getgid()), AmbientCaps: []uintptr{unix.CAP_SYS_ADMIN}}
	return cmd.Run() == nil
}

// executionPack.load has checked command bindings and any Nextflow image map.
func environment(ctx context.Context, site runner.Site, work safefs.Mount, ast *pack.AST, hooks hook.Site, images *runner.ImageAdmission) httpapi.Environment {
	ctx, cancel := context.WithTimeout(ctx, 8*time.Second)
	defer cancel()
	exe, err := os.Executable()
	env := httpapi.Environment{Isolation: "unavailable", Cleanup: "local_controller"}
	if err == nil {
		report, e := proctree.Run(ctx, site.Config, []string{exe, "__probe"}, nil, io.Discard, io.Discard)
		if e == nil && !report.Residual && report.ExitCode == 0 {
			env.Isolation, env.Cleanup = report.Level, report.Scope
		}
	}
	nextflow := ast.Driver() == "nextflow"
	if nextflow || site.Runtime == "local" {
		env.Offline = site.HostProgramReady()
	}
	if nextflow {
		digests := map[string]bool{}
		for _, ref := range site.TaskImages {
			digests[ref.SHA256] = true
		}
		env.Containers = len(digests)
		if site.Runtime == "apptainer" {
			// Only an explicit override needs Nextflow's private launcher on the work volume.
			env.Offline = env.Offline && site.ApptainerReady() && (site.ApptainerPath == "" || !work.NoExec)
		}
	} else {
		switch site.Runtime {
		case "docker":
			env.Containers = 1
			cmd := exec.CommandContext(ctx, runner.DockerProgram, "--host", "unix:///var/run/docker.sock", "image", "inspect", "--", site.Image)
			cmd.Env = []string{"PATH=/usr/bin:/bin"}
			env.Offline = cmd.Run() == nil
		case "apptainer":
			env.Containers = 1
			env.Offline = site.ApptainerReady() && images.CheckSingleSIF(site) == nil
		}
	}
	if env.Offline {
		env.Available = env.Containers
	}
	env.Offline = env.Offline && ast.Driver() == site.Engine
	for _, name := range []string{"validate", "plan", "extract", "qc"} {
		if h, ok := ast.Hook(name); ok {
			if _, ok := hooks.Interpreters[h.Interpreter]; !ok {
				env.Offline = false
			}
		}
	}
	return env
}
