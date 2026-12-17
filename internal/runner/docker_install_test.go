package runner

import (
	"context"
	"fmt"
	"os/exec"
	"runtime"
	"strings"
	"testing"
)

func TestDockerManifestLayouts(t *testing.T) {
	const tag = "registry.example:4321/a/b:1.2"
	pin := "registry.example:4321/a/b@sha256:" + strings.Repeat("a", 64)
	fields := fmt.Sprintf(`"Digest":"sha256:%s","Platform":{"OS":"linux","Architecture":%q}`, strings.Repeat("a", 64), runtime.GOARCH)
	for _, response := range []string{
		`{"Ref":"` + tag + `",` + fields + `}`,
		`[{"Ref":"` + pin + `","Descriptor":{` + fields + `}}]`,
	} {
		docker := DockerImages{Command: func(_ context.Context, args ...string) (string, error) {
			if args[len(args)-1] != tag {
				t.Fatal(args)
			}
			return response, nil
		}}
		got, err := docker.Resolve(tag)
		if err != nil || got != DockerPin(pin) {
			t.Fatal(response, got, err)
		}
	}
}

func TestDockerTaggedChildManifest(t *testing.T) {
	const tag = "registry.example:4321/a/b:1.2"
	digest := "sha256:" + strings.Repeat("a", 64)
	other := "sha256:" + strings.Repeat("b", 64)
	child := func(ref, digest string) string {
		return fmt.Sprintf(`{"Ref":%q,"Descriptor":{"digest":%q,"platform":{"os":"linux","architecture":%q}}}`, ref, digest, runtime.GOARCH)
	}
	valid := child(tag+"@"+digest, digest)
	for name, children := range map[string]string{
		"exact":      valid,
		"repository": child("registry.example:4321/a/c:1.2@"+digest, digest),
		"tag":        child(tag+"0@"+digest, digest),
		"digest":     child(tag+"@"+other, digest),
		"ambiguous":  valid + "," + child(tag+"@"+other, other),
	} {
		t.Run(name, func(t *testing.T) {
			docker := DockerImages{Command: func(context.Context, ...string) (string, error) {
				return "[" + children + "]", nil
			}}
			got, err := docker.Resolve(tag)
			if name == "exact" {
				if err != nil || got != DockerPin("registry.example:4321/a/b@"+digest) {
					t.Fatal(got, err)
				}
			} else if err == nil || got.Image != "" {
				t.Fatal("accepted inconsistent child manifest", got, err)
			}
		})
	}
}

func TestDockerCacheIdentityAndPullVerification(t *testing.T) {
	const tag = "registry.example/thing:tag"
	pin := "registry.example/thing@sha256:" + strings.Repeat("a", 64)
	other := "registry.example/thing@sha256:" + strings.Repeat("b", 64)
	raw := fmt.Sprintf(`{"Id":"sha256:%s","Os":"linux","Architecture":%q,"RepoDigests":[%q,%q]}`, strings.Repeat("c", 64), runtime.GOARCH, pin, other)
	docker := DockerImages{Command: func(_ context.Context, _ ...string) (string, error) { return raw, nil }}
	if p, _, err := docker.CachedTag(tag); err != nil || p.Image != "" {
		t.Fatal("ambiguous RepoDigests", p, err)
	}
	if id, err := docker.CachedPin(DockerPin(pin)); err != nil || id == "" {
		t.Fatal("explicit digest unavailable", err)
	}
	for _, bad := range []string{
		strings.Replace(raw, "linux", "other", 1),
		strings.Replace(raw, runtime.GOARCH, "other", 1),
		strings.Replace(raw, pin, "wrong.example/thing@sha256:"+strings.Repeat("a", 64), 1),
	} {
		pulled := false
		d := DockerImages{Command: func(_ context.Context, args ...string) (string, error) {
			if args[0] == "pull" {
				pulled = true
				return "", nil
			}
			if pulled {
				return bad, nil
			}
			return "", &exec.ExitError{Stderr: []byte("Error: No such object: " + pin)}
		}}
		if _, err := d.Ensure(DockerPin(pin), true); err == nil || !pulled {
			t.Fatal("unverified pull", bad)
		}
	}
}
