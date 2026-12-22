package main

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"io"
	"maps"
	"net"
	"os"
	"path/filepath"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

const initPackUsage = `helixweave init DIR --pack PACK
仅核对候选，不读取站点配置，非零退出。
helixweave init DIR --pack PACK --profile local.json
用本机环境直接准备 Snakemake 或自建文件流程。
helixweave init DIR --pack PACK --config site.json [--local-admin | --approval approved.lock.json] [--reference REV | --reference-file ref.json] [--include-nextflow-config] [--nextflow-profile NAME] [--profile changes.json] [--image PROCESS=IMAGE@sha256:DIGEST] [--runtime docker|apptainer] [--offline | --online] [--input-dir DIR] [--reference-dir DIR]
提供站点配置或本机环境后，本机管理账号在终端核对并确认一次 [y/N]，回车取消。--json 只读。显式 --local-admin 或 --approval 保留两步预览。`

type siteDraft struct {
	Platform string         `json:"platform,omitempty"`
	Images   []installImage `json:"images,omitempty"`
	catalogChange
	Candidate      *pack.Candidate `json:"candidate,omitempty"`
	Ready          bool            `json:"ready"`
	ServiceChecked bool            `json:"service_checked"`
	PlanFiles      pack.PlanFiles  `json:"plan_files,omitzero"`
	EngineParams   map[string]any  `json:"engine_params,omitempty"`
	Filled         runner.Site     `json:"filled,omitzero"`
	ProfileSource  *profileSource  `json:"profile_source,omitempty"`
	InputDir       string          `json:"input_dir,omitempty"`
	ReferenceDir   string          `json:"reference_dir,omitempty"`
	Managed        bool            `json:"managed,omitempty"`
	ProfileTarget  string          `json:"profile_target,omitempty"`
	Site           string          `json:"site,omitempty"`
	Next           string          `json:"next"`
	imageSources   map[string][]string
	interactive    bool
}

func (r *siteDraft) need(field, next string) {
	r.Missing = append(r.Missing, field)
	if r.Next == "" {
		r.Next = next
	} else {
		r.Hint += " " + next
	}
}

type installOptions struct {
	args                                       []string // only for the operator-facing next command
	install, standalone, inspect, local, write bool
	dir, target, config, out                   string
	input, refs, manifest, revision            string
	approval, preview                          string
	manage                                     bool
	env                                        environmentOptions
}

type environmentOptions struct {
	profile, runtime, named string
	includeSet, includeCfg  bool
	images                  map[string]string
}

func (session *installSession) parse(args []string, machine, install bool) (siteDraft, error) {
	o := &session.options
	o.install = install
	var r siteDraft
	f := flag.NewFlagSet("init", flag.ContinueOnError)
	f.SetOutput(io.Discard)

	usage := initPackUsage
	if install {
		usage = installUsage
		if len(args) > 0 {
			o.dir = args[0]
		}
		o.config = "site.json"
		f.BoolVar(&o.manage, "manage-site", false, "")
		f.StringVar(&o.out, "out", "", "")
	} else {
		f.StringVar(&o.dir, "pack", "", "")
		f.StringVar(&o.input, "input-dir", "", "")
		f.StringVar(&o.refs, "reference-dir", "", "")
		f.StringVar(&o.manifest, "reference-file", "", "")
	}
	f.StringVar(&o.config, "config", o.config, "")
	var invalid string
	f.Func("approval", "", func(value string) error {
		if o.approval != "" || strings.TrimSpace(value) == "" {
			invalid = "approval"
		}
		o.approval = value
		return nil
	})
	f.BoolVar(&o.local, "local-admin", false, "")
	f.StringVar(&o.env.profile, "profile", "", "")
	f.StringVar(&o.env.runtime, "runtime", "", "")
	f.BoolVar(&o.env.includeCfg, "include-nextflow-config", false, "")
	f.StringVar(&o.env.named, "nextflow-profile", "", "")
	f.StringVar(&o.revision, "reference", "", "")
	f.BoolVar(&session.online, "online", false, "")
	f.BoolVar(&session.offline, "offline", false, "")
	f.BoolVar(&o.write, "write", false, "")
	f.StringVar(&o.preview, "preview-sha256", "", "")
	o.env.images = map[string]string{}
	f.Func("image", "", func(value string) error {
		process, image, ok := strings.Cut(value, "=")
		if !ok || process == "" || image == "" || o.env.images[process] != "" {
			return os.ErrInvalid
		}
		o.env.images[process] = image
		return nil
	})
	if len(args) == 0 || strings.HasPrefix(args[0], "-") || strings.TrimSpace(args[0]) == "" ||
		f.Parse(args[1:]) != nil || f.NArg() != 0 || o.dir == "" ||
		o.manage && o.out != "" || session.online && session.offline || o.manifest != "" && o.revision != "" || o.preview != "" && !o.write {
		r.Next = usage
		return r, os.ErrInvalid
	}
	if machine && o.write {
		r.Next = "安装命令的 --json 只读。核对预览后在终端执行完整的 next 命令，不加 --json。"
		return r, os.ErrPermission
	}
	// Explicit approval and write flags retain the two-command flow.
	o.standalone = !install && o.config == "" && o.env.profile != ""
	defaultLocal := (o.config != "" || o.standalone) && o.approval == "" && !o.write
	writeSet := false
	f.Visit(func(opt *flag.Flag) {
		if opt.Name == "local-admin" {
			defaultLocal = false
		}
		if opt.Name == "write" {
			writeSet = true
		}
		if opt.Name == "include-nextflow-config" {
			o.env.includeSet = true
		}
		if opt.Name != "image" && opt.Name != "approval" && opt.Name != "preview-sha256" && strings.TrimSpace(opt.Value.String()) == "" {
			invalid = opt.Name
		}
	})
	if invalid != "" {
		r.need(invalid, "管理员请为 --"+invalid+" 指定一个有效值。")
		return r, os.ErrInvalid
	}
	session.interactive = defaultLocal && !writeSet && !machine && session.terminal != nil && session.admin()
	if defaultLocal {
		o.local = true
		if !session.interactive {
			args = append(slices.Clone(args), "--local-admin")
		}
	}
	if o.local && o.approval != "" {
		r.need("approval", "已有独立记录时只用 --approval，不能与 --local-admin 混用。")
		return r, os.ErrInvalid
	}
	o.inspect = !install && !o.local && o.approval == "" && !o.write

	o.target, o.args = args[0], args
	return r, nil
}

// Reopen mutable inputs for each pass. No Pack or site handles survive a prompt.
func (session *installSession) prepare() (siteDraft, error) {
	var r siteDraft
	o := session.options
	install := o.install
	var source deployment
	var doc map[string]any
	var original []byte
	if !o.inspect && !o.standalone {
		doc, original = catalogSnapshot(o.config, &source)
		if doc == nil {
			r.need("config", "站点管理员请用 --config 指定可信的本站配置，核对字段和参考声明。")
			return r, os.ErrInvalid
		}
	}
	var d deployment
	var err error
	d.PackDir, err = filepath.Abs(o.dir)
	if err != nil {
		return r, err
	}
	src, err := openReference(d.PackDir)
	if err != nil {
		r.need("PackDir", "管理员请指定已安装的执行包目录。")
		return r, err
	}
	defer func() { _ = src.Close() }()
	if o.inspect {
		r.Candidate, err = pack.InspectInstalled(src)
		if err != nil {
			r.need("Pack", "安装内容不完整或不一致。管理员请从可信来源核对 Pack 声明、执行入口、安装锁和表单文件。")
			return r, err
		}
		if r.Candidate.ReviewOnly {
			r.need("Pack", "此包声明 review_only，仅供核对。请另选执行版本。")
			return r, os.ErrInvalid
		}
		r.need("approval", "核对来源和版本后，加 --config 指定站点模板。本地文件流程也可直接指定 --profile local.json。已有独立核准锁时才用 --approval。")
		r.Hint = "候选信息仅供比对，未读取站点配置，未核准、未写入。请勿复制待装包的锁充当核准。"
		return r, os.ErrInvalid
	}
	var wf *pack.AST
	if o.local {
		wf, err = pack.PreviewInstalled(src)
		if err != nil {
			r.need("Pack", "请对照可信发布记录恢复完整的 Pack、安装锁和表单。")
			return r, err
		}
		d.PackLockSHA256 = wf.LockDigest()
	} else {
		d.PackLockSHA256, err = initApproval(src, d.PackDir, o.approval)
		if err != nil {
			r.need("approval", "管理员请用 --approval 指定包外独立留存的核准锁原件，不能用待装包内的文件或链接。")
			return r, err
		}
		wf, err = pack.Load(src, d.PackLockSHA256)
		if err != nil {
			r.Next = "管理员请核对 --approval 与安装版本，按核准原件恢复完整 Pack。"
			err = r.diagnose(src, d.PackLockSHA256)
			return r, err
		}
	}
	r.ID, r.Version, r.Lock = wf.ID(), wf.Version(), wf.LockDigest()
	if o.local || install {
		d.PackVersion = r.Version
	}
	coords := wf.TaskCoordinates()
	if install {
		r.Candidate = wf.Candidate()
	} else {
		r.Action = "draft"
		r.Hint = "草稿尚未写入，未建号或启动。"
		if coords == nil && wf.Driver() == "nextflow" {
			r.Hint += " 未连接 Docker。"
		}
	}
	if wf.ReviewOnly() {
		r.need("Pack", "此包声明 review_only，仅供核对。请另选执行版本。")
		return r, os.ErrInvalid
	}
	native := wf.Driver() != "nextflow"
	if o.standalone && !native {
		r.need("config", "Nextflow 首装请用 --config 指定站点配置。")
		return r, os.ErrInvalid
	}
	if wf.Tier() != "standard" || native && !wf.FileOutputs() {
		r.need("Pack", "请使用标准 Nextflow 包或本地文件交付的标准 Snakemake、自建包。其他执行条目可用 pack add-execution。")
		return r, os.ErrInvalid
	}

	template := source
	change := installation{source: source, doc: doc, original: original}
	change.adopting = o.manage && !source.ManagedSite
	var env map[string]any
	if install {
		template, env = change.template(&r, wf.Driver())
		if env == nil || r.Filled.Engine != wf.Driver() {
			template.PlanFiles, template.EngineParams = pack.PlanFiles{}, nil
		}
	} else if !native || source.PackLockSHA256 == r.Lock {
		env = catalogDocument(source.SiteProfile, &r.Filled)
	}
	// Bind the selected source before an override can mask a change.
	change.sourceProfile = env
	// Local file workflows share the same two plan channels. Keep an
	// installed binding intact, but never copy another engine's layout.
	if native && change.prior == nil {
		template.PlanFiles = pack.PlanFiles{SampleSheet: "plan/samples.tsv", Parameters: "plan/params.json"}
		template.EngineParams = nil
	}
	d.PlanFiles = template.PlanFiles.ForDriver(wf.Driver())
	var params []struct{ Name, Status string }
	if err := json.Unmarshal(wf.ParameterCatalog(), &params); err != nil {
		return r, err
	}
	d.EngineParams = map[string]any{}
	for _, param := range params {
		if param.Status != "managed" || param.Name != "input" && param.Name != "outdir" {
			continue
		}
		if value, ok := template.EngineParams[param.Name]; ok {
			d.EngineParams[param.Name] = value
		} else if install || native {
			if param.Name == "input" {
				d.EngineParams[param.Name] = d.PlanFiles.SampleSheet
			} else {
				d.EngineParams[param.Name] = "results"
			}
		}
	}
	if wf.CheckPlanLayout(d.PlanFiles, d.EngineParams) != nil {
		r.need("PlanFiles", "管理员请选用与此 Pack 的 PlanFiles 和 EngineParams 匹配的本站模板。")
	}
	r.PlanFiles, r.EngineParams = d.PlanFiles, d.EngineParams
	oldProfile, oldInclude := r.Filled.NextflowProfile, r.Filled.IncludeNextflowConfig
	session.processes = wf.Processes()
	if native {
		if o.env.runtime != "" && o.env.runtime != "local" || o.env.named != "" || o.env.includeSet || len(o.env.images) != 0 || session.online {
			r.need("Runtime", "本地文件流程只使用 local 环境，请移除镜像、联网或 Nextflow 选项。")
			return r, os.ErrInvalid
		}
		r.localEnvironment(env, d, src, wf, o.env.profile, template.SiteProfile)
	} else {
		r.environment(env, template, d, src, wf, o.env, install, coords, session.online)
	}
	if coords != nil && r.Filled.Runtime == "docker" && r.Filled.Engine == "nextflow" && !slices.Contains(r.Missing, "SiteProfile") {
		r.planImages(session, source, coords)
	}
	if prior := change.prior; prior != nil && len(prior.ReferenceRevisions) != 0 && o.revision == "" {
		r.Contract, r.Slots = wf.ReferenceRequirements()
		d.ReferenceRevisions = prior.ReferenceRevisions
		r.Revisions = prior.ReferenceRevisions
	} else {
		r.resources(template, &d, wf, o.input, o.refs, o.revision, o.manifest, install)
	}
	// Only an unchanged registration without adoption or image repair
	// skips the confirmation pass and needs its grant checked now.
	unchanged := change.prior != nil && len(change.prior.ReferenceRevisions) > 0 && !change.adopting && !r.hasGaps()
	if len(r.Revisions) > 0 && (session.verifyFiles() || unchanged) {
		registry := source
		if !install {
			registry = d
		}
		if new(catalogChange).checkReferences(registry, wf, r.Revisions) != nil {
			r.need("Reference", "请核对参考卷、修订 "+strings.Join(r.Revisions, ", ")+" 的文件与清单。")
		}
	}
	if len(r.Missing) != 0 {
		return r, os.ErrInvalid
	}
	if install {
		err = r.install(change, d, session)
		if err != nil {
			r.Action, r.Apply = "", ""
		} else if r.Contract != "" && len(r.Revisions) == 0 {
			r.Hint += " 待补参考，ReferenceRevisions 为空。可先保存草稿。运行前请用包含此流程的配置再次执行 pack install，加 --reference REV 明确选择兼容修订，排空任务后重启。"
		} else if r.Action == "switch_execution" && (oldProfile != r.Filled.NextflowProfile || oldInclude != r.Filled.IncludeNextflowConfig) {
			r.Hint += fmt.Sprintf(" 换版设置变更，NextflowProfile %q → %q，IncludeNextflowConfig %t → %t。", oldProfile, r.Filled.NextflowProfile, oldInclude, r.Filled.IncludeNextflowConfig)
		}
	} else {
		if o.local || coords != nil {
			r.Candidate = wf.Candidate()
		}
		err = r.finish(change, d, session)
	}
	r.OK = err == nil
	return r, err
}

func (r *siteDraft) finish(change installation, d deployment, session *installSession) error {
	source := change.source
	target, err := filepath.Abs(session.options.target)
	if err != nil {
		return err
	}
	parent, err := openRoot(filepath.Dir(target), safefs.Work)
	if err != nil {
		r.need("DIR", "管理员请指定已有可访问父目录下的新目录。")
		return err
	}
	defer func() { _ = parent.Close() }()
	exe, err := os.Executable()
	if err != nil {
		return err
	}
	demo := filepath.Join(filepath.Dir(exe), "demo-state")
	if strings.HasPrefix(r.InputDir+"/", demo+"/") {
		r.need("ScanRoots.intake", "数据管理员请用 --input-dir 选择 demo-state 外的测试输入目录。")
	}
	if strings.HasPrefix(r.ReferenceDir+"/", demo+"/") {
		r.need("Volumes.reference_root", "参考管理员请用 --reference-dir 选择 demo-state 外的参考目录。")
	}
	if len(r.Missing) != 0 {
		return os.ErrInvalid
	}
	// A replaced resource may no longer exist. Keep protecting all existing
	// roots and never create the draft at a missing registration's location.
	if replacedRoot(source.PackDir, d.PackDir, target) {
		source.PackDir = d.PackDir
	}
	if replacedRoot(source.ScanRoots["intake"], r.InputDir, target) {
		source.ScanRoots = maps.Clone(source.ScanRoots)
		delete(source.ScanRoots, "intake")
	}
	if replacedRoot(source.Volumes[safefs.Reference], r.ReferenceDir, target) {
		source.Volumes = maps.Clone(source.Volumes)
		delete(source.Volumes, safefs.Reference)
	}
	if _, err := os.Lstat(target); !errors.Is(err, os.ErrNotExist) || strings.ContainsAny(target, ",:\r\n") ||
		strings.HasPrefix(target+"/", demo+"/") || !source.permitsOutput(parent, "") || !d.permitsOutput(parent, "") {
		r.need("DIR", "管理员请在 Pack、现有卷和输入目录之外另选新目录，保留原件。")
		return os.ErrInvalid
	}
	r.Site = filepath.Join(target, "site.json")
	d.ManagedSite, r.Managed = true, true
	r.ProfileTarget = filepath.Join(target, "profile.json")
	// The two-step format binds only the resolved draft. In one terminal
	// session also notice changes to the source while the prompt is open.
	snapshot := []any{r.Site, d, r.Filled}
	if session.interactive {
		snapshot = append(snapshot, change.doc, change.sourceProfile)
	}
	raw, err := json.Marshal(snapshot)
	if err != nil {
		return err
	}
	digest := pack.Digest(raw)
	if r.Filled.Runtime == "apptainer" && session.verifyFiles() {
		if r.Filled.CheckImages(context.Background(), session.processes) != nil {
			r.need("TaskImages", "请核对 --profile 的进程键集、本地 SIF 路径及文件 SHA256。")
			return os.ErrInvalid
		}
		r.Hint += fmt.Sprintf(" 已核对 %d 个进程键的本地 SIF 文件摘要。", len(session.processes))
	}
	if err := r.confirm(exe, digest, session); err != nil {
		return err
	}
	if session.options.write {
		if err := r.verifyAfterPull(d.executionSettings, d); err != nil {
			return err
		}
		if err := writeDraft(parent, target, &d, r.Filled); err != nil {
			r.need("DIR", "草稿未写完。请保留现场，检查磁盘和权限后另选新目录。")
			return err
		}
		r.Written = true
		r.Hint = "草稿已保存，尚未建号或启动。可用下方 doctor 命令检查目录和进程隔离。"
		doctor := []string{exe, "doctor", "--json"}
		for _, role := range []safefs.Role{safefs.Database, safefs.Work, safefs.Bundle, safefs.Reference} {
			doctor = append(doctor, "--"+strings.ReplaceAll(string(role), "_", "-"), d.Volumes[role])
		}
		if !r.Filled.Config.AllowSubreaper {
			doctor = append(doctor, "--require-cgroup-v2")
		}
		if p := r.Filled.Config.CgroupParent; p != "" {
			doctor = append(doctor, "--cgroup-parent", p)
		}
		r.Next = initCommand(doctor)
	}
	if r.Filled.Runtime == "apptainer" {
		if !r.Filled.ApptainerReady() {
			r.Hint += " 本机未找到服务可用的 Apptainer 程序，请管理员在启动前补齐。"
		}
	} else if r.Filled.Runtime == "docker" && !(runner.Site{Program: runner.DockerProgram}).HostProgramReady() {
		r.Hint += " 本机未找到服务可用的 Docker 程序，请管理员在启动前补齐。"
	}
	return nil
}

func (r *siteDraft) confirm(exe, digest string, session *installSession) error {
	o := &session.options
	write, local, preview := o.write, o.local, o.preview
	var cmd []string
	if !write {
		cmd = []string{exe, "init"}
		if o.install {
			cmd = []string{exe, "pack", "install"}
		}
		cmd = append(cmd, o.args...)
	}
	digest = r.imageDigest(digest)
	if !write && session.interactive {
		// Keep the planner's hints intact. Only the two-command path needs
		// instructions for copying next and typing the approval phrase.
		if r.hasGaps() && !session.online {
			r.Hint += " 请先导入缺少的镜像。允许联网查询和补缺时，可用 --online 重新预览并确认。"
			r.Next = initCommand(append(cmd, "--online"))
		} else {
			o.preview = digest
		}
		return nil
	}
	if !write {
		if r.hasGaps() {
			if !session.online {
				cmd = append(cmd, "--online")
			}
			r.Hint += " 允许联网时才执行带 --online 的命令，核对解析结果后按摘要补缺。离线请加 --offline 重新预览。"
		}
		r.Hint += " 管理员请核对环境、参考和镜像绑定，确认后执行完整的 next 命令。"
		if local {
			r.Hint += " 尚未核准。指定的 Linux 管理账号（可沿用维护人已有非 root 账号）须对照独立可信发布记录核对 candidate，并在终端输入 approve 包ID@版本。"
		}
		r.Next = initCommand(append(cmd, "--write", "--preview-sha256", digest))
	} else if preview == "" {
		r.Next = "管理员请去掉 --write 重新预览，核对后执行完整的 next 命令。"
		return r.fail("PREVIEW_REQUIRED", "缺少预览摘要，未写入草稿。")
	} else if preview != digest {
		r.Next = "管理员请去掉 --write 和 --preview-sha256 参数重新预览，核对后执行新的 next 命令。"
		return r.fail("PREVIEW_CHANGED", "目标或有效配置与预览不一致，未写入草稿。")
	} else if local && !session.admin() {
		r.need("approval", "请由实验室在 /etc/helixweave-admin.uid 指定的 Linux 管理账号确认（可沿用维护人已有非 root 账号）。")
		return os.ErrPermission
	}
	if write {
		return r.applyImages(session, local, preview)
	}
	return nil
}

func replacedRoot(old, selected, target string) bool {
	if selected == "" || old == selected {
		return false
	}
	if old == "" {
		return true
	}
	dir, err := filepath.Abs(old)
	if err != nil || strings.HasPrefix(dir+"/", target+"/") {
		return false
	}
	_, err = os.Lstat(dir)
	return errors.Is(err, os.ErrNotExist)
}

func initCommand(args []string) string {
	quoted := []string{}
	for _, arg := range args {
		quoted = append(quoted, "'"+strings.ReplaceAll(arg, "'", "'\\''")+"'")
	}
	return strings.Join(quoted, " ")
}

// The retained bytes identify the exact version. pack.Load verifies the
// installed lock, sources and generated contract against that digest.
func initApproval(src *safefs.Root, dir, file string) (string, error) {
	if file == "" {
		return "", os.ErrInvalid
	}
	root, err := openReference(filepath.Dir(file))
	if err != nil {
		return "", err
	}
	defer func() { _ = root.Close() }()
	if src.Contains(root) {
		return "", os.ErrInvalid
	}
	f, err := root.Read(filepath.Base(file))
	if err != nil {
		return "", err
	}
	defer func() { _ = f.Close() }()
	info, err := f.Stat()
	if err != nil {
		return "", err
	}
	if lock, err := os.Lstat(filepath.Join(dir, "pack.lock.json")); err == nil && os.SameFile(info, lock) {
		return "", os.ErrInvalid
	}
	raw, err := io.ReadAll(io.LimitReader(f, pack.MaxCompiledFile+1))
	if err != nil || len(raw) > pack.MaxCompiledFile {
		return "", os.ErrInvalid
	}
	return pack.Digest(raw), nil
}

// Use only the selected default, never a recovery entry or an arbitrary
// matching process from another registration.
func (r *siteDraft) environment(doc map[string]any, source, d deployment, src *safefs.Root, wf *pack.AST, env environmentOptions, install bool, coords map[string]string, online bool) {
	profile, runtime, named := env.profile, env.runtime, env.named
	includeSet, includeCfg, images := env.includeSet, env.includeCfg, env.images
	mapped := coords != nil
	s := &r.Filled
	var pins map[string]runner.TaskImage
	fullProfile := install && (doc == nil || s.Engine != "" && s.Engine != wf.Driver() || s.Runtime != "docker") && profile != ""
	// A mapped Pack can only inherit verified coordinates, never matching names.
	if mapped {
		s.TaskImages = nil
	}
	if fullProfile {
		*s = runner.Site{}
		doc = catalogDocument(profile, s)
		profile = ""
	} else if install {
		pins = maps.Clone(s.TaskImages)
	}
	if doc == nil {
		r.need("SiteProfile", "请核对 SiteProfile。增装时如无唯一可用环境，请用 --profile 指定完整的 Nextflow + Docker 配置。")
		return
	}
	s.Entry = filepath.Join(d.PackDir, wf.Entrypoint())
	if !fullProfile && source.PackLockSHA256 != r.Lock {
		s.IncludeNextflowConfig, s.NextflowProfile = false, ""
	}
	if s.Engine != "" && s.Engine != wf.Driver() {
		r.need("Engine", "管理员请选用已确认的 Nextflow 环境。")
		return
	}
	apptainer := !install && mapped && s.Runtime == "apptainer" && runtime != "docker"
	if !mapped && s.Runtime == "apptainer" {
		s.TaskImages = nil
	}
	if !apptainer {
		s.ApptainerPath = ""
	}
	if !wf.Tables() {
		s.TableValidator = nil
	}
	s.Image, s.ImageSHA = "", ""
	hasConfig := doc[fieldKey(doc, "Config")] != nil
	if profile != "" {
		placeholder := s.Config.CgroupParent == "<delegated-cgroup>"
		patch := catalogDocument(profile, s)
		if patch == nil {
			r.need("SiteProfile", "管理员请检查 --profile 补充文件的字段和类型。")
			return
		}
		if cfg, ok := patch[fieldKey(patch, "Config")]; ok {
			hasConfig = cfg != nil
			if cfgMap, ok := cfg.(map[string]any); ok && placeholder {
				if _, hasParent := cfgMap[fieldKey(cfgMap, "CgroupParent")]; !hasParent {
					s.Config.CgroupParent = ""
				}
			}
		}
	}
	if s.Engine != wf.Driver() {
		r.need("Engine", "管理员请用 --profile 补充已核准的 Nextflow 环境字段 Engine。")
		return
	}
	if runtime != "" {
		s.Runtime = runtime
	}
	if includeSet {
		if !includeCfg && named != "" {
			r.need("IncludeNextflowConfig", "使用 --nextflow-profile 时不能关闭 --include-nextflow-config。")
			return
		}
		s.IncludeNextflowConfig = includeCfg
	}
	if named != "" {
		raw, _ := json.Marshal(named)
		if s.NextflowProfile.UnmarshalJSON(raw) != nil {
			r.need("NextflowProfile", "管理员请用 --nextflow-profile 选择一个有效的具名配置。")
			return
		}
		s.IncludeNextflowConfig = true
	}
	if apptainer && s.Runtime == "apptainer" {
		if online || len(images) != 0 || s.Image != "" || s.ImageSHA != "" {
			r.need("Runtime", "Apptainer 首装只接受 --profile 中的本地 SIF 映射，请移除单镜像设置、--image 和 --online。")
			return
		}
	} else if s.Runtime != "docker" || s.ApptainerPath != "" || s.Image != "" || s.ImageSHA != "" {
		r.need("Runtime", "管理员请确认 Docker 环境后指定 --runtime docker。")
		return
	}

	r.checkEnvironment(d, src, wf, hasConfig)

	if s.Runtime == "apptainer" {
		r.sifBindings(coords)
		return
	}
	processes := wf.Processes()
	r.images(processes, images, mapped)
	if !mapped {
		r.imageSummary(pins, processes)
	}
}

// Local preview metadata only. The effective values are already in filled.
type profileSource struct {
	From     string   `json:"from"`
	Path     string   `json:"path"`
	Defaults []string `json:"defaults,omitempty"`
}

// A local interpreter or Snakemake launcher belongs to the site. Never
// discover executable programs from the incoming Pack or an unrelated site entry.
func (r *siteDraft) localEnvironment(doc map[string]any, d deployment, src *safefs.Root, wf *pack.AST, profile, registered string) {
	s := &r.Filled
	source := &profileSource{From: "SiteProfile", Path: registered}
	if profile != "" {
		*s = runner.Site{}
		doc = catalogDocument(profile, s)
		source.From, source.Path = "--profile", profile
	}
	if doc == nil || s.Engine != wf.Driver() || s.Runtime != "local" {
		r.need("SiteProfile", "请用 --profile 指定本站 "+wf.Driver()+" 的 local 环境，填写 Engine、Runtime、Program 和 Version。")
		return
	}
	if len(s.TaskImages) != 0 || s.Image != "" || s.ImageSHA != "" || s.ApptainerPath != "" || s.IncludeNextflowConfig || s.NextflowProfile != "" {
		r.need("SiteProfile", "本地文件流程不使用容器或 Nextflow 设置。")
		return
	}
	r.ProfileSource = source
	if doc[fieldKey(doc, "Config")] == nil {
		source.Defaults = append(source.Defaults, "Config")
	}
	if s.Endpoint == "" {
		s.Endpoint = "local"
		source.Defaults = append(source.Defaults, "Endpoint")
	}
	if !wf.Tables() {
		s.TableValidator = nil
	}
	if s.Profile == "" {
		s.Entry = ""
		raw, err := json.Marshal(s)
		if err != nil {
			r.need("Profile", "请核对本机环境配置。")
			return
		}
		s.Profile = pack.Digest(raw)
		source.Defaults = append(source.Defaults, "Profile")
	}
	s.Entry = filepath.Join(d.PackDir, wf.Entrypoint())
	r.checkEnvironment(d, src, wf, true)
}

func (r *siteDraft) checkEnvironment(d deployment, src *safefs.Root, wf *pack.AST, hasConfig bool) {
	s := &r.Filled
	if !filepath.IsAbs(s.Program) || !s.HostProgramReady() {
		r.need("Program", "管理员请通过 --profile 补充获准且可执行的离线启动器 Program 绝对路径。")
	}
	if !runner.ID.MatchString(s.Version) {
		r.need("Version", "管理员请通过 --profile 补充启动器 Version。")
	}
	if !runner.ID.MatchString(s.Endpoint) {
		r.need("Endpoint", "管理员请通过 --profile 补充本站 Endpoint。")
	}
	if !runner.SHA.MatchString(s.Profile) {
		r.need("Profile", "管理员请通过 --profile 提供已核准的环境摘要 Profile。")
	}
	if p := s.Config.CgroupParent; !hasConfig || p != "" && !filepath.IsAbs(p) {
		r.need("Config", "管理员请通过 --profile 提供本站核准的进程隔离 Config。")
	}
	if strings.ContainsAny(s.Entry, ",:\r\n") {
		r.need("Entry", "管理员请选择路径中没有逗号、冒号或换行的安装目录。")
	} else if err := d.checkEntry(src, wf, *s); err != nil {
		field := "Entry"
		switch {
		case strings.Contains(err.Error(), "ApptainerPath"):
			field = "ApptainerPath"
		case strings.Contains(err.Error(), "validator"):
			field = "TableValidator"
		case strings.Contains(err.Error(), "NextflowConfig"):
			field = "IncludeNextflowConfig"
		}
		r.need(field, "管理员请核对 "+field+" 和获准的执行包。"+err.Error())
	}
}

// The approved SIF table must preserve the locked coordinate groups.
func (r *siteDraft) sifBindings(coords map[string]string) {
	byCoord := map[string]runner.TaskImage{}
	byPath := map[string]string{}
	var missing []string
	for _, key := range slices.Sorted(maps.Keys(coords)) {
		ref, ok := r.Filled.TaskImages[key]
		if !ok {
			missing = append(missing, "TaskImages."+key)
			continue
		}
		coord := coords[key]
		prev, bound := byCoord[coord]
		other, used := byPath[ref.Image]
		if (bound && prev != ref) || (used && other != coord) {
			r.need("TaskImages."+key, "请按上游坐标核对 --profile，同一坐标须使用相同 SIF 绑定，不同坐标须使用不同路径。")
			return
		}
		byCoord[coord], byPath[ref.Image] = ref, coord
		r.addImage(ref.Image, "confirm", []string{key})
	}
	if len(missing) > 0 {
		r.need(missing[0], "请用 --profile 补齐所有进程的 TaskImages，填写获准的 SIF 绝对路径 Image 和文件 SHA256。")
		r.Missing = append(r.Missing, missing[1:]...)
	}
}

// Apply explicit per-key overrides before the optional coordinate lookup.
func (r *siteDraft) images(processes map[string]bool, images map[string]string, mapped bool) {
	s := &r.Filled
	for _, name := range slices.Sorted(maps.Keys(images)) {
		image := images[name]
		if !processes[name] {
			r.need("TaskImages."+name, "管理员请移除未声明镜像键的 --image 参数。")
			continue
		}
		if s.TaskImages == nil {
			s.TaskImages = map[string]runner.TaskImage{}
		}
		s.TaskImages[name] = runner.DockerPin(image)
	}
	maps.DeleteFunc(s.TaskImages, func(name string, _ runner.TaskImage) bool { return !processes[name] })
	if mapped {
		return
	}
	var missing []string
	for _, name := range slices.Sorted(maps.Keys(processes)) {
		ref := s.TaskImages[name]
		if !ref.DockerPinned() {
			missing = append(missing, "TaskImages."+name)
		}
	}
	if len(missing) > 0 {
		override := "--image " + strings.TrimPrefix(missing[0], "TaskImages.") + "=仓库@sha256:摘要"
		next := "镜像管理员请用 " + override + " 补齐核准的 Docker 镜像。"
		if len(missing) > 1 {
			next = "镜像管理员请用 --profile changes.json 一次补齐 missing 中的 TaskImages。按缺少的键名填写核准的 Image（完整 Docker 引用）和 SHA256（仅摘要）。单项可用 " + override + " 覆盖。"
		}
		r.need(missing[0], next)
		r.Missing = append(r.Missing, missing[1:]...)
	}
}

func (r *siteDraft) resources(source deployment, d *deployment, wf *pack.AST, input, refs, revision, manifest string, install bool) {
	d.Volumes = map[safefs.Role]string{}
	d.ReferenceRevisions = []string{}
	if install && len(wf.PathColumns()) != 0 {
		if len(source.ScanRoots) == 0 {
			r.need("ScanRoots", "请在站点登记获准的输入目录。")
		}
	} else if len(wf.PathColumns()) != 0 || input != "" {
		r.InputDir = source.ScanRoots["intake"]
		if input != "" {
			r.InputDir, _ = filepath.Abs(input)
		}
		if !initResource(source, r.InputDir) {
			r.need("ScanRoots.intake", "数据管理员请用 --input-dir 指定私有卷之外获准的测试输入目录。")
		} else {
			d.ScanRoots = map[string]string{"intake": r.InputDir}
		}
	}
	r.Contract, r.Slots = wf.ReferenceRequirements()
	if r.Contract == "" {
		if revision != "" || refs != "" || manifest != "" {
			r.need("ReferenceRevisions", "此包不使用参考，请去掉参考相关参数。")
		}
		return
	}
	if manifest != "" {
		var ref pack.Reference
		if catalogDocument(manifest, &ref) == nil {
			r.need("Reference", "参考管理员请用 --reference-file 指定 pack reference 输出的完整清单。")
			return
		}
		source.Reference, source.References, revision = &ref, nil, ref.Version
	} else if revision == "" && source.PackLockSHA256 == r.Lock && len(source.ReferenceRevisions) == 1 {
		revision = source.ReferenceRevisions[0]
	}
	var selected *pack.Reference
	var err error
	r.Candidates, selected, err = wf.ReferenceCandidates(source.Reference, source.References, revision)
	if install {
		if err != nil {
			r.need("Reference", "请核对站点参考清单和修订号是否唯一。")
			return
		}
		if revision == "" {
			// A matching declaration is not a grant, even for a unique candidate.
			return
		}
		if selected == nil {
			r.need("ReferenceRevisions", "请用 --reference 指定兼容修订。没有候选时请先在站点登记符合契约的参考。")
			return
		}
		d.ReferenceRevisions = []string{revision}
		r.ReferenceDir, r.Revisions = source.Volumes[safefs.Reference], d.ReferenceRevisions
		return
	}
	if selected == nil && revision != "" {
		field := "ReferenceRevisions"
		if manifest != "" {
			field = "Reference"
		}
		r.need(field, fmt.Sprintf("未找到符合契约 %s 和所列槽位的修订 %q。参考管理员请核对修订号，或改用 --reference-file 指定该修订的核准清单。", r.Contract, revision))
		return
	}
	if err != nil || len(r.Candidates) == 0 {
		r.need("Reference", "参考管理员请用 --reference-file 提供符合 "+r.Contract+" 和所列槽位的参考声明。")
		return
	}
	if selected == nil {
		next := "管理员请用 --reference 选择一个已核准的候选修订。"
		if len(r.Candidates) == 1 {
			next = "管理员请核对修订，确认后追加 --reference " + r.Candidates[0].Revision + "。"
		}
		r.need("ReferenceRevisions", next)
		return
	}
	r.ReferenceDir = source.Volumes[safefs.Reference]
	if refs != "" {
		r.ReferenceDir, _ = filepath.Abs(refs)
	}
	d.Volumes[safefs.Reference] = r.ReferenceDir
	d.Reference, d.ReferenceRevisions = selected, []string{revision}
	if !initResource(source, r.ReferenceDir) {
		r.need("Volumes.reference_root", "参考管理员请用 --reference-dir 指定私有卷之外的参考根。")
		return
	}
	r.Revisions = d.ReferenceRevisions
}

// The new service checks its own private volumes. Also keep the selected
// site's control state, working files and results out of the new scan roots.
func initResource(source deployment, dir string) bool {
	if !filepath.IsAbs(dir) {
		return false
	}
	root, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if err != nil {
		return false
	}
	defer func() { _ = root.Close() }()
	for role, path := range source.Volumes {
		if role == safefs.Reference {
			continue
		}
		private, err := openReference(path)
		if err != nil {
			return false
		}
		overlap := root.Overlaps(private)
		_ = private.Close()
		if overlap {
			return false
		}
	}
	return true
}

// Publish site.json last. Each file and directory is exclusive, even if the
// destination was created by another process after preview.
func writeDraft(parent *safefs.Root, target string, d *deployment, site runner.Site) error {
	listener, err := net.Listen("tcp4", "127.0.0.1:0")
	if err != nil {
		return err
	}
	d.Listen = listener.Addr().String()
	_ = listener.Close()
	d.Origin = "http://" + d.Listen
	d.SiteProfile = filepath.Join(target, "profile.json")
	base := filepath.Base(target)
	if err := parent.Mkdir(base); err != nil {
		return err
	}
	for _, role := range []safefs.Role{safefs.Database, safefs.Work, safefs.Bundle, safefs.Reference} {
		if d.Volumes[role] != "" {
			continue
		}
		d.Volumes[role] = filepath.Join(target, string(role))
		if err := parent.Mkdir(filepath.Join(base, string(role))); err != nil {
			return err
		}
	}
	return writeSiteFiles(parent, base, &site, d)
}

func writeSiteFiles(parent *safefs.Root, base string, site *runner.Site, doc any) error {
	if site != nil {
		if err := writeSiteJSON(parent, filepath.Join(base, "profile.json"), site, false); err != nil {
			return err
		}
	}
	return writeSiteJSON(parent, filepath.Join(base, "site.json"), doc, false)
}

func writeSiteJSON(parent *safefs.Root, name string, value any, replace bool) error {
	data, err := json.MarshalIndent(value, "", "  ")
	if err != nil {
		return err
	}
	return parent.Write(name, bytes.NewReader(append(data, '\n')), replace)
}
