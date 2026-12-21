package main

import (
	"bytes"
	"encoding/json"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

// Exercise the shipped author tool against the same declaration and pre-existing
// lock. No service, Git executable or original repository is needed to recheck.
func TestPrepareGitSource(t *testing.T) {
	kit := t.TempDir()
	tool := filepath.Join(kit, "prepare-git-source")
	requireOK(t, os.WriteFile(tool, []byte(readFixture(t, "../../packaging/linux", "prepare-git-source")), 0700))
	requireOK(t, os.Symlink(buildService(t), filepath.Join(kit, "helixweave")))
	for _, format := range []string{"sha1", "sha256"} {
		t.Run(format, func(t *testing.T) {
			dir := t.TempDir()
			requireOK(t, os.CopyFS(dir, os.DirFS(bulkDir)))
			target := filepath.Join(dir, "source")
			requireOK(t, os.MkdirAll(filepath.Join(target, "lib"), 0700))
			writeFixture(t, target, "main.nf", emptyEntry)
			writeFixture(t, target, "lib/mod", "a")
			requireOK(t, os.Chmod(filepath.Join(target, "lib/mod"), 0700))
			gitFixture(t, target, "init", "-q", "--template=", "--object-format="+format, "-b", "test/base")
			gitFixture(t, target, "add", ".")
			gitFixture(t, target, "commit", "-qm", "fixture")
			commit := gitFixture(t, target, "rev-parse", "HEAD")
			decl := readFixture(t, dir, "workflow.yaml")
			old := lockInputPack(t, dir)
			writeFixture(t, dir, "workflow.yaml", strings.Replace(decl, "revision: "+old.Revision(), "git_root: source\n  revision: "+commit, 1))
			legacy := lockInputPack(t, dir)
			source := legacy.GitSource()
			entry := filepath.Join(target, "main.nf")
			requireOK(t, source.Check(entry))

			origin := t.TempDir()
			loose := filepath.Join(origin, "local source")
			requireOK(t, os.Rename(target, loose))
			clone := filepath.Join(origin, "packed")
			gitFixture(t, origin, "clone", "-q", "--no-local", loose, clone)
			object := filepath.Join(".git", "objects", commit[:2], commit[2:])
			prepare := func(repo string, ok bool) {
				t.Helper()
				cmd := exec.CommandContext(t.Context(), tool, repo, target)
				cmd.Dir = kit
				cmd.Env = []string{"PATH=/nonexistent", "GIT_DIR=/nonexistent", "GIT_CONFIG_GLOBAL=" + filepath.Join(repo, ".git/config")}
				raw, err := cmd.CombinedOutput()
				if (err == nil) != ok || bytes.Contains(raw, []byte("Traceback")) {
					t.Fatalf("prepare %s: %v %s", repo, err, raw)
				}
				if readFixture(t, dir, "pack.lock.json") != string(legacy.Lock()) {
					t.Fatal("preparation changed the lock")
				}
				if ok {
					var id map[string]string
					requireOK(t, json.Unmarshal(raw, &id))
					if id["commit"] != commit || id["entry_sha256"] != pack.Digest([]byte(emptyEntry)) {
						t.Fatal(id)
					}
				}
			}
			absent := func(path string) {
				t.Helper()
				if _, err := os.Lstat(path); !os.IsNotExist(err) {
					t.Fatalf("unexpected path %s: %v", path, err)
				}
			}
			reject := func() {
				t.Helper()
				prepare(clone, false)
				absent(target)
			}
			absent(filepath.Join(clone, object))
			// Both the unmodified clone and the legacy loose checkout work
			// before either repository has been changed or collected.
			for _, repo := range []string{loose, clone} {
				prepare(repo, true)
				requireOK(t, source.Check(entry))
				requireOK(t, os.RemoveAll(target))
			}
			absent(filepath.Join(clone, object))
			saved := readFixture(t, clone, ".git/HEAD")
			gitFixture(t, clone, "commit", "--allow-empty", "-qm", "same tree, wrong HEAD")
			reject()
			gitFixture(t, clone, "switch", "-q", "--detach", commit)
			writeFixture(t, clone, "main.nf", "// B\n")
			reject()
			writeFixture(t, clone, "main.nf", emptyEntry)
			writeFixture(t, clone, "lib/mod", "b")
			reject()
			writeFixture(t, clone, "lib/mod", "a")
			requireOK(t, os.Chmod(filepath.Join(clone, "lib/mod"), 0600))
			reject()
			requireOK(t, os.Chmod(filepath.Join(clone, "lib/mod"), 0700))
			writeFixture(t, clone, "extra", "untracked")
			reject()
			requireOK(t, os.Remove(filepath.Join(clone, "extra")))
			requireOK(t, os.Symlink("main.nf", filepath.Join(clone, "alias")))
			reject()
			requireOK(t, os.Remove(filepath.Join(clone, "alias")))
			// Neither the local nor the injected global configuration is usable.
			writeFixture(t, clone, ".git/config", "[invalid\n")
			writeFixture(t, clone, ".git/objects/info/alternates", filepath.Join(loose, ".git/objects")+"\n")
			// A complete alternate cannot supply missing local objects.
			packs := filepath.Join(clone, ".git/objects/pack")
			requireOK(t, os.Rename(packs, packs+".saved"))
			requireOK(t, os.Mkdir(packs, 0700))
			reject()
			requireOK(t, os.Remove(packs))
			requireOK(t, os.Rename(packs+".saved", packs))
			gitFixture(t, loose, "gc", "--prune=now")
			absent(filepath.Join(loose, object))
			absent(filepath.Join(loose, ".git/refs/heads/test/base"))
			if readFixture(t, loose, ".git/HEAD") != saved {
				t.Fatal("expected the same symbolic branch")
			}

			t.Setenv("PATH", "")
			for _, repo := range []string{clone, loose} {
				prepare(repo, true)
				absent(filepath.Join(repo, object))
				prepare(repo, false) // No overwrite.
				cmd := exec.CommandContext(t.Context(), tool, repo, filepath.Join(dir, "other"))
				if err := cmd.Run(); err == nil {
					t.Fatal("existing source proved an unrelated copy")
				}
				absent(filepath.Join(dir, "other"))
				requireOK(t, source.Check(entry))
				root, err := openReference(dir)
				requireOK(t, err)
				got, err := pack.Compile(root)
				requireOK(t, root.Close())
				requireOK(t, err)
				if !bytes.Equal(got.Lock(), legacy.Lock()) || got.GitSource() != source {
					t.Fatal("storage layout changed the locked identity")
				}
				writeFixture(t, target, "main.nf", "// B\n")
				if source.Check(entry) == nil {
					t.Fatal("accepted changed installed bytes")
				}
				writeFixture(t, target, "main.nf", emptyEntry)
				requireOK(t, os.Remove(filepath.Join(target, object)))
				if source.Check(entry) == nil {
					t.Fatal("accepted missing proof")
				}
				requireOK(t, os.RemoveAll(target))
			}
		})
	}
}
