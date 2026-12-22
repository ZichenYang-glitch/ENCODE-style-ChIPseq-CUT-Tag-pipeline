package main

import (
	"bytes"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"maps"
	"os"
	"path/filepath"
	"reflect"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"golang.org/x/sys/unix"
)

const installUsage = `helixweave pack install PACK [--config site.json] [--manage-site | --out NEW_DIR] [--reference REV] [--profile changes.json] [--image KEY=IMAGE@sha256:DIGEST] [--include-nextflow-config] [--nextflow-profile NAME] [--local-admin | --approval LOCK] [--offline | --online] [--json]
已有站点增装、补选参考、只读转执行或换版。Standard 本地 Snakemake、自建文件流程用 --profile 指向本站 local 环境。
指定的本机管理账号在交互终端核对预览后输入 y 确认 [y/N]，回车取消。
新版 init 的站点按原路径保存，排空任务后沿原入口重启一次。手工站点默认另存，可用 --manage-site 一次纳入。--out 只导出。
--online 允许确认前查询镜像清单，确认后只拉取缺项。
--json 始终只读。非交互默认只预览。显式 --local-admin 或 --approval 仍按 next 分两步操作。`

type installImage struct {
	Coordinates []string `json:"coordinates,omitempty"`
	Image       string   `json:"image,omitempty"`
	Keys        []string `json:"keys"`
	Status      string   `json:"status"`
}

// Retain only this preview's lock identities for the catalog planner.
type installation struct {
	source             deployment
	doc, sourceProfile map[string]any
	original           []byte
	adopting           bool
	prior              *executionPack
	known              map[localPack]catalogLock
}

// A version switch starts with that workflow's environment. For additions
// use the default, or a single compatible alternative. Never use history.
func (c *installation) template(r *siteDraft, driver string) (deployment, map[string]any) {
	source := c.source
	entries := source.executions()
	c.known = make(map[localPack]catalogLock)
	for _, p := range entries {
		if p.RecoveryOnly {
			continue
		}
		lock, err := p.identity()
		if err != nil {
			r.need("PackDir", "请先恢复站点已核准的包目录和锁。")
			return source, nil
		}
		c.known[p.localPack] = lock
		if lock.ID == r.ID {
			if p.PackLockSHA256 == r.Lock {
				c.prior = &p
			}
			source.executionSettings = p.executionSettings
			return source, catalogDocument(p.SiteProfile, &r.Filled)
		}
	}
	if driver != "nextflow" {
		return source, nil
	}
	var env map[string]any
	var chosen *executionPack
	for i, p := range entries {
		if p.RecoveryOnly {
			continue
		}
		var site runner.Site
		doc := catalogDocument(p.SiteProfile, &site)
		if doc == nil || site.Engine != "nextflow" || site.Runtime != "docker" {
			continue
		}
		if chosen == nil {
			chosen, env, r.Filled = &entries[i], doc, site
			if i == 0 {
				break
			}
		} else if chosen.SiteProfile != p.SiteProfile {
			r.Filled = runner.Site{}
			return source, nil
		}
	}
	if chosen != nil {
		source.executionSettings = chosen.executionSettings
	}
	return source, env
}

// One pinned image can supply several keys. Even an exact match here only
// describes the reviewed configuration. Startup still verifies local images.
func (r *siteDraft) imageSummary(pins map[string]runner.TaskImage, keys map[string]bool) {
	seen := map[runner.TaskImage]bool{}
	for _, pin := range pins {
		seen[pin] = true
	}
	for _, key := range slices.Sorted(maps.Keys(keys)) {
		pin := r.Filled.TaskImages[key]
		status := "confirm"
		if seen[pin] {
			status = "reuse"
		}
		if !pin.DockerPinned() {
			status = "missing"
		}
		r.addImage(pin.Image, status, []string{key})
	}
}

func (r *siteDraft) install(c installation, d deployment, session *installSession) error {
	o := session.options
	r.Managed = o.out == "" && (c.source.ManagedSite || o.manage)
	out := o.out
	if r.Managed {
		out = o.config
	} else if out == "" {
		out = filepath.Join(filepath.Dir(o.config), "site-"+r.Lock[:12])
	}
	target, err := filepath.Abs(out)
	if err != nil {
		return err
	}
	r.Site = filepath.Join(target, "site.json")
	d.SiteProfile = filepath.Join(target, "profile.json")
	if r.Managed {
		r.Site = target
		d.SiteProfile = filepath.Join(filepath.Dir(target), "profile-"+r.Lock+".json")
	}
	if err := r.planInstall(c, d); err != nil {
		return err
	}
	if c.prior == nil {
		r.ProfileTarget = d.SiteProfile
	}
	if r.Action == "unchanged" && c.adopting {
		r.Action = "manage_site"
	}

	exe, err := os.Executable()
	if err != nil {
		return err
	}
	const check = "请用 pack list 核实服务实际加载的流程，另查参考和运行预检。"
	if r.Action == "unchanged" {
		r.Site, r.Hint, r.Next = o.config, "磁盘配置无变化，未写入。未核实服务状态。", check
		if r.Contract != "" && len(r.Revisions) == 0 {
			r.Next += " 请核对候选修订。没有候选时请先登记兼容参考。"
		}
		if !r.hasGaps() {
			if o.write && o.preview != "" {
				return r.stale()
			}
			return nil
		}
		raw, err := json.Marshal([]any{o.config, c.doc, r.Filled, o.local})
		if err != nil {
			return err
		}
		return r.confirm(exe, pack.Digest(raw), session)
	}
	parent, err := openRoot(filepath.Dir(target), safefs.Work)
	if err != nil {
		r.need("DIR", "请核对配置目录权限，或用 --out 指定已有父目录下的新目录。")
		return err
	}
	defer func() { _ = parent.Close() }()
	demo := filepath.Join(filepath.Dir(exe), "demo-state")
	if strings.ContainsAny(target, ",:\r\n") || strings.HasPrefix(target+"/", demo+"/") || !c.source.permitsOutput(parent, d.PackDir) {
		r.need("DIR", "请用 --out 在 Pack、站点卷和输入目录之外指定新目录，保留原件。")
		return os.ErrInvalid
	}
	key := fieldKey(c.doc, "ManagedSite")
	if r.Managed {
		info, err := os.Lstat(target)
		if err != nil || !info.Mode().IsRegular() {
			r.need("config", "请指定实际站点配置文件，不可使用链接。")
			return os.ErrInvalid
		}
		c.doc[key] = true
		r.Hint = "确认后更新固定配置。当前服务不变，可连续增装后沿原入口重启一次。"
		if c.adopting {
			r.Hint = "本次将此配置纳入管理，以后增装默认更新此文件。" + r.Hint
		}
	} else {
		if _, err := os.Lstat(target); !errors.Is(err, os.ErrNotExist) {
			r.need("DIR", "请用 --out 指定尚不存在的新目录。")
			return os.ErrInvalid
		}
		if c.source.ManagedSite {
			delete(c.doc, key)
		}
		r.Hint = "确认后只写新配置。现有站点保持运行，排空活动任务后再切换。"
	}
	raw, err := json.Marshal([]any{r.Site, pack.Digest(c.original), c.doc, c.sourceProfile, r.Filled, r.Action, o.local})
	if err != nil {
		return err
	}
	if err := r.confirm(exe, pack.Digest(raw), session); err != nil || !o.write {
		return err
	}
	if err := r.verifyAfterPull(d.executionSettings, c.source); err != nil {
		return err
	}
	if r.Managed {
		if err := r.publish(parent, c); err != nil {
			if r.Code == "" {
				r.need("config", "固定配置保存未确认。请核对配置和环境文件、磁盘及权限后重新预览。")
			}
			return err
		}
		r.Hint = "固定配置已保存。服务加载和运行就绪情况未核实。"
		r.Next = check
		if r.Apply == "restart" {
			r.Next = "可继续增装，排空任务后沿原命令重启一次。" + check
		}
	} else {
		base := filepath.Base(target)
		if err := parent.Mkdir(base); err != nil {
			return err
		}
		var profile *runner.Site
		if c.prior == nil {
			profile = &r.Filled
		}
		if err := writeSiteFiles(parent, base, profile, c.doc); err != nil {
			r.need("DIR", "新配置未写完。原配置仍可用，请检查磁盘和权限后另选目录。")
			return err
		}
		r.Hint = "新配置已保存，尚未加载。原配置不变。排空活动任务并停止原服务后再切换。" + check
		r.Next = initCommand([]string{exe, "serve", "--config", r.Site})
	}
	r.Written = true
	return nil
}

func (r *siteDraft) planInstall(c installation, d deployment) error {
	if prior := c.prior; prior != nil {
		// A generated filename is not a new execution setting. Compare actual
		// bindings, including any overrides, before reusing the registered entry.
		var active runner.Site
		if catalogDocument(prior.SiteProfile, &active) == nil || !reflect.DeepEqual(active, r.Filled) ||
			d.PackDir != prior.PackDir || prior.PackVersion != "" && prior.PackVersion != r.Version ||
			len(prior.ReferenceRevisions) != 0 && !slices.Equal(d.ReferenceRevisions, prior.ReferenceRevisions) {
			r.Next = "请核对目录、环境和参考权限。"
			return r.fail("VERSION_CONFLICT", "同一版本与锁已登记了不同的执行设置。")
		}
		d.executionSettings = prior.executionSettings
	}
	// Preserve unrelated site fields and exact numbers, as in catalog edits.
	raw, err := json.Marshal(d.executionSettings)
	if err != nil {
		return err
	}
	var entry map[string]any
	if err := json.Unmarshal(raw, &entry); err != nil {
		return err
	}
	if err := r.plan(c.source, executionPack{executionSettings: d.executionSettings}, c.doc, entry, "", c.known); err != nil {
		if r.Code == "REFERENCE_INVALID" {
			r.Next = "请用 --reference 指定已登记的兼容修订后重新预览。"
		} else {
			r.Next = "请核对站点登记和版本。同版本不能替换已核准的锁。"
		}
		return err
	}
	return nil
}

func (r *siteDraft) stale() error {
	r.Next = "请重新预览并核对最新配置。"
	return r.fail("PREVIEW_CHANGED", "站点、执行包或资源与预览不一致，未写入。")
}

// The directory stays stable across site.json renames. Never hold the
// lock while prompting, checking reference contents or pulling images.
func (r *siteDraft) publish(parent *safefs.Root, c installation) error {
	dir, err := parent.Directory(".")
	if err != nil {
		return err
	}
	defer func() { _ = dir.Close() }()
	if err := unix.Flock(int(dir.Fd()), unix.LOCK_EX); err != nil {
		return err
	}
	name := filepath.Base(r.Site)
	current, err := parent.Read(name)
	if err != nil {
		return r.stale()
	}
	defer func() { _ = current.Close() }()
	raw, err := io.ReadAll(current)
	if err != nil || !bytes.Equal(raw, c.original) {
		return r.stale()
	}
	if r.ProfileTarget != "" {
		if err := writeSiteJSON(parent, filepath.Base(r.ProfileTarget), r.Filled, false); err != nil {
			if errors.Is(err, os.ErrExist) {
				r.Next = "请核对目标环境文件及其使用情况。保留在用文件，将已确认未使用的残留文件移出后重新预览。"
				return r.fail("PROFILE_EXISTS", "目标环境文件已存在，未覆盖或更改站点配置。")
			}
			return err
		}
	}
	return writeSiteJSON(parent, name, c.doc, true)
}

// Keep the shell command directly copyable. --json retains the full structured
// preview for tools, including the per-key image bindings.
func (r siteDraft) installText() string {
	if r.interactive && r.Written {
		return fmt.Sprintf("已保存 %s@%s  %s\n%s\n%s\n", r.ID, r.Version, r.Site, r.Hint, r.Next)
	}
	var b strings.Builder
	if r.ID != "" {
		action := map[string]string{"add_execution": "增装", "promote_execution": "只读登记转执行", "switch_execution": "切换版本", "grant_reference": "补选参考", "unchanged": "已登记", "manage_site": "纳入管理", "draft": "首装草稿"}[r.Action]
		if !r.OK {
			action = "未应用"
		}
		fmt.Fprintf(&b, "%s  %s@%s\n", action, r.ID, r.Version)
		if r.Previous != nil {
			fmt.Fprintf(&b, "原登记  %s  %s  参考 %v\n", r.Previous.Version, r.Previous.Lock, r.Previous.Revisions)
		}
		if c := r.Candidate; c != nil {
			fmt.Fprintf(&b, "来源  %s  %s  入口 %s\n锁    %s\n", c.Upstream, c.Revision, c.Entrypoint, c.Lock)
		}
	}
	if s := r.Filled; s.Engine != "" {
		if src := r.ProfileSource; src != nil {
			fmt.Fprintf(&b, "环境来源  %s %q\n", src.From, src.Path)
			if len(src.Defaults) > 0 {
				fmt.Fprintln(&b, "默认项 ", strings.Join(src.Defaults, "、"))
			}
			cfg := s.Config
			fmt.Fprintf(&b, "隔离 Config  CgroupParent=%q  AllowSubreaper=%t  Grace=%s\n", cfg.CgroupParent, cfg.AllowSubreaper, cfg.Grace)
			if slices.Contains(src.Defaults, "Config") {
				fmt.Fprintln(&b, "驱动默认要求 cgroup v2。本站另有隔离要求时，请在 --profile 文件中填写 Config。")
			}
		}
		fmt.Fprintf(&b, "环境  %s / %s  %s  %s  %s\n环境摘要  %s\n", s.Engine, s.Runtime, s.Endpoint, s.Version, s.Program, s.Profile)
		if s.NextflowProfile != "" {
			fmt.Fprintln(&b, "Nextflow profile ", s.NextflowProfile)
		} else if s.IncludeNextflowConfig {
			fmt.Fprintln(&b, "Nextflow config  upstream/nextflow.config")
		}
	}
	if r.Platform != "" {
		missing, pulled := 0, 0
		for _, img := range r.Images {
			if img.Status == "missing" {
				missing++
			}
			if img.Status == "pulled" {
				pulled++
			}
		}
		fmt.Fprintf(&b, "镜像  %s  共 %d 个，复用 %d 个，待补 %d 个，已下载 %d 个。用 --json 预览详情。\n", r.Platform, len(r.Images), len(r.Images)-missing-pulled, missing, pulled)
		for _, img := range r.Images {
			if img.Status == "missing" && !slices.Contains(r.Missing, img.Image) {
				fmt.Fprintln(&b, "待补 ", img.Image)
			}
		}
		fmt.Fprintf(&b, "written=%t  ready=false  service_checked=false\n", r.Written)
	} else {
		for _, img := range r.Images {
			label := map[string]string{"reuse": "复用", "confirm": "待核对", "missing": "待补齐"}[img.Status]
			image, keys := img.Image, strings.Join(img.Keys, ", ")
			if r.Filled.Runtime == "apptainer" {
				image += "  sha256:" + r.Filled.TaskImages[img.Keys[0]].SHA256
				if len(img.Keys) > 1 {
					keys = fmt.Sprintf("%d 项共用", len(img.Keys))
				}
			}
			fmt.Fprintf(&b, "镜像  %s  %s  %s\n", label, keys, image)
		}
	}
	if r.InputDir != "" {
		fmt.Fprintln(&b, "输入 ", r.InputDir)
	}
	if r.ReferenceDir != "" {
		fmt.Fprintln(&b, "参考目录 ", r.ReferenceDir)
	}
	if len(r.Revisions) > 0 {
		fmt.Fprintln(&b, "参考 ", strings.Join(r.Revisions, ", "))
	} else {
		for _, c := range r.Candidates {
			fmt.Fprintf(&b, "候选  %s  --reference %s\n", c.Name, c.Revision)
		}
	}
	if len(r.Missing) > 0 {
		fmt.Fprintln(&b, "缺项 ", strings.Join(r.Missing, ", "))
	}
	if r.ProfileTarget != "" {
		fmt.Fprintln(&b, "新环境文件 ", r.ProfileTarget)
	}
	if r.Site != "" {
		fmt.Fprintln(&b, "配置 ", r.Site)
	}
	if r.Apply == "restart" {
		fmt.Fprintln(&b, "生效  需计划重启一次，启动后再检查就绪状态。")
	}
	if r.Code != "" {
		fmt.Fprintln(&b, r.Code)
	}
	if r.Hint != "" {
		fmt.Fprintln(&b, r.Hint)
	}
	fmt.Fprintln(&b, r.Next)
	return b.String()
}
