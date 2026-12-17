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
