package main

import (
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"maps"
	"os"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
)

// A session lives only for this invocation. Keep the resolved pins across
// the terminal prompt, never the open Pack, target directory or site files.
type installSession struct {
	docker          runner.DockerImages
	admin           func() bool
	terminal        io.ReadWriter
	interactive     bool
	options         installOptions
	decide          func(string, string) string
	offline, online bool
	processes       map[string]bool
	approved        string
	resolved        map[string]runner.TaskImage
}

var errRecheck = errors.New("recheck installation after terminal confirmation")

func preparePack(args []string, machine, install bool) (siteDraft, error) {
	session := installSession{admin: localAdmin, decide: localDecision}
	if !machine {
		if tty := adminTerminal(); tty != nil {
			defer func() { _ = tty.Close() }()
			session.terminal = tty
		}
	}
	return session.run(args, machine, install)
}

func (s installSession) run(args []string, machine, install bool) (siteDraft, error) {
	r, err := s.parse(args, machine, install)
	if err != nil {
		return r, err
	}
	r, err = s.prepare()
	if err == nil && s.interactive && s.options.preview != "" {
		err = r.applyImages(&s, true, s.options.preview)
		if err != errRecheck {
			r.OK, r.Action, r.Apply = false, "", ""
		}
	}
	if err == errRecheck {
		s.options.write = true
		r, err = s.prepare()
		if s.interactive && r.Code == "PREVIEW_CHANGED" {
			r.Next = "请运行原安装命令重新预览并核对变化。"
		}
	}
	r.interactive = s.interactive
	return r, err
}

// Explicit previews retain their diagnostics. Defer large file reads
// until approval when the interactive path will have a second pass.
func (s *installSession) verifyFiles() bool {
	return s.approved != "" || !s.interactive && (!s.options.write || !s.options.local)
}

type sitePin struct {
	pin     runner.TaskImage
	sources []string
}

// Same-lock pins are authoritative even after an explicit mirror override.
// For other active locks only the exact upstream coordinate is reusable.
func (r *siteDraft) sitePins(source deployment, keys map[string]bool, coords map[string]string) (map[string]sitePin, error) {
	pins := map[string]sitePin{}
	for _, entry := range source.executions() {
		if entry.RecoveryOnly || !runner.SHA.MatchString(entry.PackLockSHA256) {
			continue
		}
		var site runner.Site
		if catalogDocument(entry.SiteProfile, &site) == nil || site.Runtime != "docker" || site.Engine != "nextflow" {
			continue
		}
		if entry.PackLockSHA256 == r.Lock {
			if _, err := site.TaskBindings(keys); err != nil {
				return nil, err
			}
			same := map[string]sitePin{}
			for key, coord := range coords {
				pin := site.TaskImages[key]
				if explicit, ok := r.Filled.TaskImages[key]; ok && pin != explicit {
					return nil, os.ErrInvalid
				}
				if fixed := runner.DockerPin(coord); fixed.DockerPinned() && fixed != pin {
					return nil, os.ErrInvalid
				}
				if prev, ok := same[coord]; ok && prev.pin != pin {
					return nil, os.ErrInvalid
				}
				same[coord] = sitePin{pin: pin, sources: []string{r.Lock}}
			}
			return same, nil
		}
		src, err := openReference(entry.PackDir)
		if err != nil {
			continue
		}
		old := pack.RegisteredCoordinates(src, entry.PackLockSHA256)
		_ = src.Close()
		for _, key := range slices.Sorted(maps.Keys(old)) {
			coord := old[key]
			pin := site.TaskImages[key]
			if !pin.RepositoryMatch(coord) {
				continue
			}
			prev, ok := pins[coord]
			if ok && prev.pin != pin {
				// Conflicting active approvals require an explicit choice.
				pin = runner.TaskImage{}
			}
			pins[coord] = sitePin{pin: pin, sources: append(prev.sources, entry.PackLockSHA256+":"+key)}
		}
	}
	return pins, nil
}

func (r *siteDraft) planImages(s *installSession, source deployment, coords map[string]string) {
	r.Platform = runner.DockerPlatform
	r.Hint += " 预览只查本机 Docker，不下载、不写入。"
	registered, err := r.sitePins(source, s.processes, coords)
	if err != nil {
		r.need("TaskImages", "请恢复同锁已核准的原镜像配置。")
		return
	}
	groups := map[string][]string{}
	overrides := map[string]runner.TaskImage{}
	for _, key := range slices.Sorted(maps.Keys(coords)) {
		coord := coords[key]
		groups[coord] = append(groups[coord], key)
		if pin, ok := r.Filled.TaskImages[key]; ok {
			fixed := runner.DockerPin(coord)
			prior, seen := overrides[coord]
			if !pin.DockerPinned() || fixed.DockerPinned() && fixed != pin || seen && prior != pin {
				r.need("TaskImages."+key, "请为同一上游镜像指定一致的固定引用，并保留包内摘要。")
				return
			}
			overrides[coord] = pin
		}
	}
	r.Filled.TaskImages = map[string]runner.TaskImage{}
	// Bind only the selected sources. A local tag can yield the same pin
	// after a non-default registration stops supplying it.
	r.imageSources = map[string][]string{}
	ids := map[runner.TaskImage]string{}
	for _, coord := range slices.Sorted(maps.Keys(groups)) {
		prior, known := registered[coord]
		pin := prior.pin
		if fixed := runner.DockerPin(coord); fixed.DockerPinned() {
			pin = fixed
		} else if override, ok := overrides[coord]; ok {
			pin = override
			r.imageSources[coord] = []string{"override"}
		} else if known {
			if pin.Image == "" {
				r.need(coord, "站点有多个固定版本，请用 --image 显式选择。")
				return
			}
			r.imageSources[coord] = prior.sources
		}
		var tagID string
		if pin.Image == "" {
			pin, tagID, err = s.docker.CachedTag(coord)
		}
		id, checked := ids[pin]
		if err == nil && pin.Image != "" && !checked {
			id, err = s.docker.CachedPin(pin)
			ids[pin] = id
		}
		if err != nil {
			r.need("Docker", "无法核对本机 Docker，请检查服务、客户端和访问权限后重试。")
			return
		}
		if tagID != "" && tagID != id {
			pin, id = runner.TaskImage{}, ""
		}
		ref, status := pin.Image, "cached"
		if id == "" {
			status = "missing"
		}
		if ref == "" {
			ref = coord
		}
		r.addImage(ref, status, groups[coord], coord)
		if pin.Image != "" {
			for _, key := range groups[coord] {
				r.Filled.TaskImages[key] = pin
			}
		}
	}
	if s.offline && r.hasGaps() {
		for _, img := range r.Images {
			if img.Status == "missing" {
				r.Missing = append(r.Missing, img.Image)
			}
		}
		const hint = "离线缺少镜像，请导入可按仓库摘要查询的本机镜像后重试，或用 --image 指定已导入的固定引用。"
		if r.Next == "" {
			r.Next = hint
		} else {
			r.Hint += " " + hint
		}
	}
}

func (r *siteDraft) addImage(ref, status string, keys []string, coords ...string) {
	for i, img := range r.Images {
		if img.Image == ref {
			r.Images[i].Keys = append(img.Keys, keys...)
			r.Images[i].Coordinates = append(img.Coordinates, coords...)
			return
		}
	}
	r.Images = append(r.Images, installImage{Image: ref, Status: status, Keys: keys, Coordinates: coords})
}

func (r siteDraft) hasGaps() bool {
	return r.Platform != "" && slices.ContainsFunc(r.Images, func(img installImage) bool { return img.Status == "missing" })
}

func (r *siteDraft) imageError(ref string) error {
	r.Next = "请核对仓库、平台与 Docker 连接后重新预览，或导入固定镜像后使用 --offline。已下载的缓存保留。"
	return r.fail("IMAGE_UNAVAILABLE", "无法准备镜像 "+ref+"，未写入站点。")
}

// The local preview binds unresolved coordinates as well as every known pin.
// Resolve only after that preview matches. The terminal decision additionally
// binds the final pins. On the second pass replay them without resolving again.
func (r *siteDraft) applyImages(s *installSession, local bool, preview string) error {
	var detail strings.Builder
	prompt := local
	if r.Platform != "" {
		if r.hasGaps() && !s.online {
			r.Next = "若允许联网，请执行预览中带 --online 的完整命令。离线请先导入缺少的镜像。"
			return os.ErrPermission
		}
		// Keep the complete local inventory for diagnostics until every
		// resolution and the resulting task bindings have been checked.
		resolved := siteDraft{Filled: r.Filled}
		resolved.Filled.TaskImages = make(map[string]runner.TaskImage, len(s.processes))
		if s.approved == "" {
			s.resolved = map[string]runner.TaskImage{}
		}
		fmt.Fprintf(&detail, "目标平台 %s\n", r.Platform)
		for _, img := range r.Images {
			pin := runner.DockerPin(img.Image)
			if !pin.DockerPinned() {
				prompt = true
				if s.approved == "" {
					p, err := s.docker.Resolve(img.Image)
					if err != nil {
						return r.imageError(img.Image)
					}
					s.resolved[img.Image] = p
				}
				pin = s.resolved[img.Image]
				fmt.Fprintf(&detail, "本次解析 %s → %s\n", img.Image, pin.Image)
			} else if img.Status == "missing" {
				fmt.Fprintf(&detail, "补回固定镜像 %s\n", pin.Image)
			}
			for _, key := range img.Keys {
				resolved.Filled.TaskImages[key] = pin
			}
			resolved.addImage(pin.Image, img.Status, img.Keys, img.Coordinates...)
		}
		if _, err := resolved.Filled.TaskBindings(s.processes); err != nil {
			return r.imageError("TaskImages")
		}
		r.Images, r.Filled.TaskImages = resolved.Images, resolved.Filled.TaskImages
	}
	final := r.imageDigest(preview)
	if prompt && s.approved == "" {
		if len(s.resolved) > 0 {
			fmt.Fprintf(&detail, "含本次解析结果的确认摘要 %s\n", final)
		}
		var confirmed bool
		if s.interactive {
			confirmed = r.confirmInstall(s.terminal, preview, detail.String())
		} else {
			confirmed = s.decide(preview, detail.String()) == "approve "+r.ID+"@"+r.Version
		}
		if !confirmed {
			r.Next = "请在交互终端核对可信发布记录、版本和本次配置后重试。"
			return r.fail("NOT_CONFIRMED", "未确认本次版本，未下载或写入。")
		}
		s.approved = final
		return errRecheck
	}
	if prompt && s.approved != final {
		r.Next = "请重新预览后确认镜像。"
		return r.fail("PREVIEW_CHANGED", "镜像与确认内容不同，未写入站点。")
	}
	if r.Platform != "" {
		for i, img := range r.Images {
			// planImages just inspected this digest again after confirmation.
			if img.Status == "cached" {
				continue
			}
			pulled, err := s.docker.Ensure(runner.DockerPin(img.Image), s.online)
			if err != nil {
				return r.imageError(img.Image)
			}
			r.Images[i].Status = "cached"
			if pulled {
				r.Images[i].Status = "pulled"
			}
		}
	}
	return nil
}

// A pull can outlast the Pack and reference files checked at confirmation.
// Reopen by path before taking the publication lock, only after a real pull.
func (r *siteDraft) verifyAfterPull(entry executionSettings, registry deployment) error {
	if !slices.ContainsFunc(r.Images, func(img installImage) bool { return img.Status == "pulled" }) {
		return nil
	}
	src, err := openReference(entry.PackDir)
	if err != nil {
		return r.stale()
	}
	defer func() { _ = src.Close() }()
	wf, err := pack.Load(src, r.Lock)
	if err != nil || entry.checkEntry(src, wf, r.Filled) != nil {
		return r.stale()
	}
	if len(r.Revisions) != 0 && new(catalogChange).checkReferences(registry, wf, r.Revisions) != nil {
		return r.stale()
	}
	return nil
}

func (r siteDraft) imageDigest(base string) string {
	if r.Platform == "" {
		return base
	}
	data, _ := json.Marshal([]any{base, r.Platform, r.Images, r.imageSources})
	return pack.Digest(data)
}
