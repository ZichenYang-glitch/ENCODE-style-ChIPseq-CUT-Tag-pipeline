package runner

import (
	"context"
	"encoding/json"
	"errors"
	"os/exec"
	"runtime"
	"slices"
	"strings"
	"time"
)

// DockerImages is scoped to installation. Execution never resolves tags or pulls.
// The zero value uses the same fixed client, environment and socket as CheckTasks.
type DockerImages struct {
	Command func(context.Context, ...string) (string, error)
}

const DockerPlatform = "linux/" + runtime.GOARCH

func (d DockerImages) call(timeout time.Duration, args ...string) (string, error) {
	ctx, cancel := context.WithTimeout(context.Background(), timeout)
	defer cancel()
	if d.Command != nil {
		return d.Command(ctx, args...)
	}
	return docker(ctx, args...)
}

// A config ID identifies the local object, never the repository manifest.
type localImage struct {
	ID, OS, Architecture string
	RepoDigests          []string
}

func (d DockerImages) inspect(ref string) (localImage, error) {
	var img localImage
	const format = `{"ID":{{json .Id}},"OS":{{json .Os}},"Architecture":{{json .Architecture}},"RepoDigests":{{json .RepoDigests}}}`
	raw, err := d.call(30*time.Second, "image", "inspect", "--format", format, ref)
	if err != nil {
		var exit *exec.ExitError
		if errors.As(err, &exit) && (strings.Contains(string(exit.Stderr), "No such image") || strings.Contains(string(exit.Stderr), "No such object")) {
			return img, nil
		}
		return img, err
	}
	if json.Unmarshal([]byte(raw), &img) != nil || !strings.HasPrefix(img.ID, "sha256:") || !SHA.MatchString(strings.TrimPrefix(img.ID, "sha256:")) {
		return localImage{}, errors.New("invalid image metadata")
	}
	if img.OS+"/"+img.Architecture != DockerPlatform {
		return localImage{}, nil
	}
	return img, nil
}

func DockerPin(ref string) TaskImage {
	_, sha, _ := strings.Cut(ref, "@sha256:")
	return TaskImage{Image: ref, SHA256: sha}
}

// RepositoryMatch compares the full repository, including a possible registry port.
func (t TaskImage) RepositoryMatch(tag string) bool {
	i := strings.LastIndexByte(tag, ':')
	return i > strings.LastIndexByte(tag, '/') && t.DockerPinned() && strings.HasPrefix(t.Image, tag[:i]+"@sha256:")
}

// CachedTag returns only an unambiguous upstream digest. The caller must still
// look up the fixed reference and compare its local ID with the tag's ID.
func (d DockerImages) CachedTag(tag string) (TaskImage, string, error) {
	img, err := d.inspect(tag)
	if err != nil {
		return TaskImage{}, "", err
	}
	var pin TaskImage
	for _, s := range img.RepoDigests {
		p := DockerPin(s)
		if !p.RepositoryMatch(tag) {
			continue
		}
		if pin.Image != "" && pin != p {
			return TaskImage{}, "", nil
		}
		pin = p
	}
	return pin, img.ID, nil
}

func (d DockerImages) CachedPin(pin TaskImage) (string, error) {
	if !pin.DockerPinned() {
		return "", errors.New("expected a fixed image")
	}
	img, err := d.inspect(pin.Image)
	if err != nil || !slices.Contains(img.RepoDigests, pin.Image) {
		return "", err
	}
	return img.ID, nil
}

// Resolve accepts both a single verbose manifest and a list of per-platform
// descriptors. Never use the config digest or silently pick the first match.
func (d DockerImages) Resolve(tag string) (TaskImage, error) {
	i := strings.LastIndexByte(tag, ':')
	if i <= strings.LastIndexByte(tag, '/') || strings.Contains(tag, "@") {
		return TaskImage{}, errors.New("expected a tagged image")
	}
	repo := tag[:i]
	raw, err := d.call(2*time.Minute, "manifest", "inspect", "--verbose", tag)
	if err != nil {
		return TaskImage{}, err
	}
	if !strings.HasPrefix(strings.TrimSpace(raw), "[") {
		raw = "[" + raw + "]"
	}
	type descriptor struct {
		Digest   string
		Platform struct{ OS, Architecture, Variant string }
	}
	var manifests []struct {
		Ref        string
		Descriptor *descriptor
		descriptor // older CLI output
	}
	invalid := errors.New("no unique target manifest")
	if json.Unmarshal([]byte(raw), &manifests) != nil {
		return TaskImage{}, invalid
	}
	var pin TaskImage
	for _, m := range manifests {
		d := m.descriptor
		if m.Descriptor != nil {
			d = *m.Descriptor
		}
		p := d.Platform
		variant := p.Variant == "" || p.Architecture == "amd64" && p.Variant == "v1" || p.Architecture == "arm64" && p.Variant == "v8"
		if p.OS+"/"+p.Architecture != DockerPlatform || !variant {
			continue
		}
		candidate := DockerPin(repo + "@" + d.Digest)
		// Docker may retain the queried tag on a multi-platform child.
		// Match the entire reference, but always return the untagged pin.
		if m.Ref != tag && m.Ref != candidate.Image && m.Ref != tag+"@"+d.Digest {
			return TaskImage{}, invalid
		}
		if !candidate.RepositoryMatch(tag) || pin.Image != "" && pin != candidate {
			return TaskImage{}, invalid
		}
		pin = candidate
	}
	if pin.Image == "" {
		return TaskImage{}, invalid
	}
	return pin, nil
}

// Ensure rechecks the cache after confirmation. Pulls always use the digest.
func (d DockerImages) Ensure(pin TaskImage, online bool) (bool, error) {
	id, err := d.CachedPin(pin)
	if err != nil || id != "" {
		return false, err
	}
	if !online {
		return false, errors.New("image no longer present")
	}
	if _, err = d.call(time.Hour, "pull", "--quiet", "--platform", DockerPlatform, pin.Image); err != nil {
		return false, err
	}
	if id, err = d.CachedPin(pin); err != nil || id == "" {
		return false, errors.New("downloaded image not available by digest")
	}
	return true, nil
}
