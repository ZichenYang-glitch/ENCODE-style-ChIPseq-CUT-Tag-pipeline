package pack

import (
	"errors"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"golang.org/x/sys/unix"
)

func TestReferenceRegistry(t *testing.T) {
	dir, root := fixture(t)
	decl := strings.Replace(fixtureText(t, dir, "workflow.yaml"), "reference: null", "reference: {contract: local, bind_params: {x: resource}}", 1)
	compile := func(workflow, constraint string) *AST {
		t.Helper()
		put(t, dir, "workflow.yaml", []byte(workflow))
		put(t, dir, "upstream/params.json", []byte(`{"$schema":"`+draft+`","properties":{"unit":{"type":"string"},"resource":{"type":"string",`+constraint+`}}}`))
		a, err := Compile(root)
		if err != nil {
			t.Fatal(err)
		}
		return a
	}
	const filePath = `"format":"file-path"`
	file := compile(decl, filePath)
	multi := compile(strings.Replace(decl, "path_columns: []", "path_columns: []\n    internal_columns: [reference_id]", 1), filePath)
	text := compile(decl, filePath+`,"mimetype":"text/plain"`)
	directory := compile(decl, `"format":"directory-path"`)
	other := compile(strings.Replace(decl, "contract: local", "contract: other", 1), filePath)

	ref := func(t *testing.T, id, path, data string) *Reference {
		t.Helper()
		put(t, dir, path, []byte(data))
		members := []ReferenceMember{{Slot: "x", Path: path, Size: int64(len(data)), SHA: Digest([]byte(data))}}
		raw, err := canonical(members)
		if err != nil {
			t.Fatal(err)
		}
		return &Reference{Name: "test", Assembly: "test", Contract: "local", Version: id, Members: members, ClosureSHA256: Digest(raw)}
	}
	one := ref(t, "v1", "a", "hello")
	two := ref(t, "v2", "b", "\x00data")
	for _, refs := range [][]*Reference{{one, one}, {nil}, {{Version: ""}}} {
		if _, err := NewReferenceRegistry(root, nil, refs); err == nil {
			t.Fatal("invalid registry accepted", refs)
		}
	}
	if _, err := NewReferenceRegistry(root, one, []*Reference{two}); err == nil {
		t.Fatal("mixed declarations accepted")
	}
	r, err := NewReferenceRegistry(root, nil, []*Reference{one, two})
	if err != nil {
		t.Fatal(err)
	}
	all, err := r.Register(multi, nil)
	if err != nil || all.Reference != nil || len(all.References) != 2 {
		t.Fatal("expected both revisions", err)
	}
	t.Run("selection", func(t *testing.T) {
		empty, err := r.Register(&AST{}, []string{})
		if err != nil || empty.Reference != nil || len(empty.References) != 0 {
			t.Fatal("empty selection inherited references", err)
		}
		pending, err := r.Register(multi, []string{})
		if err != nil || multi.ReferenceReady(pending) || !multi.ReferenceReady(all) || len(pending.References) != 0 {
			t.Fatal("empty selection must grant no revisions", err)
		}
		if _, err := multi.Register(root, nil, nil); err == nil {
			t.Fatal("implicit registration without required references")
		}
		for _, ids := range [][]string{{"v1", "v1"}, {"v1", "missing"}} {
			if _, err := r.Register(multi, ids); !errors.Is(err, errClosure) {
				t.Fatal("expected closure error for invalid selection", ids, err)
			}
		}
		for _, a := range []*AST{file, {}} {
			if _, err := r.Register(a, nil); err == nil {
				t.Fatal("incompatible revision count accepted")
			}
		}
		subset, err := r.Register(multi, []string{"v1"})
		if err != nil {
			t.Fatal(err)
		}
		row := object{"sample": "S", "fragments": 1, "reference_id": "v2"}
		input := object{"config": object{}, "options": object{}, "samples": []any{row}}
		if _, err := multi.Admit(subset, input, nil); err == nil {
			t.Fatal("unselected revision admitted")
		}
		if _, err := multi.Admit(all, input, nil); err != nil {
			t.Fatal("changed an earlier selection", err)
		}
	})

	t.Run("compatibility", func(t *testing.T) {
		for name, a := range map[string]*AST{"contract": other, "slot": directory, "MIME": text} {
			if _, err := r.Register(a, []string{"v2"}); err == nil {
				t.Fatalf("prior registration bypassed %s check", name)
			}
		}
	})

	t.Run("reuse", func(t *testing.T) {
		shared := *one
		shared.Version = "shared"
		replaced := *one
		replaced.Version = "replaced"
		reg, err := NewReferenceRegistry(root, nil, []*Reference{one, &shared, &replaced})
		if err != nil {
			t.Fatal(err)
		}
		if _, err := reg.Register(file, []string{one.Version}); err != nil {
			t.Fatal(err)
		}
		// Observe content reads only. A compatible registration still has to reopen
		// and stat the file, including after a stricter Pack verified its MIME type.
		fd, err := unix.InotifyInit1(unix.IN_NONBLOCK | unix.IN_CLOEXEC)
		if err != nil {
			t.Fatal(err)
		}
		defer func() { _ = unix.Close(fd) }()
		if _, err := unix.InotifyAddWatch(fd, filepath.Join(dir, "a"), unix.IN_ACCESS); err != nil {
			t.Fatal(err)
		}
		for i, step := range []struct {
			workflow *AST
			ref      *Reference
			read     bool
		}{
			{file, &shared, false},
			{text, one, true},
			{file, one, false},
			{text, &shared, false},
		} {
			s, err := reg.Register(step.workflow, []string{step.ref.Version})
			if err != nil || s.Reference != step.ref || len(s.References) != 1 || s.References[step.ref.Version] != step.ref {
				t.Fatal("incorrect selection", err)
			}
			n, err := unix.Read(fd, make([]byte, 256))
			if step.read && n <= 0 || !step.read && !errors.Is(err, unix.EAGAIN) {
				t.Fatalf("unexpected content access at step %d: %d, %v", i, n, err)
			}
		}
		put(t, dir, "replacement", []byte("hello"))
		if err := os.Rename(filepath.Join(dir, "replacement"), filepath.Join(dir, "a")); err != nil {
			t.Fatal(err)
		}
		for _, id := range []string{one.Version, replaced.Version} {
			if _, err := reg.Register(file, []string{id}); err == nil {
				t.Fatal("accepted a new inode with identical content", id)
			}
		}
		if _, err := file.Register(root, one, nil); err != nil {
			t.Fatal("fresh registration inherited another load's stamps", err)
		}
	})

	t.Run("directory", func(t *testing.T) {
		if err := os.Mkdir(filepath.Join(dir, "d"), 0700); err != nil {
			t.Fatal(err)
		}
		group := ref(t, "v3", "d/item", "data")
		group.Slots = map[string]ReferenceSlot{"x": {"directory", "d"}}
		reg, err := NewReferenceRegistry(root, group, nil)
		if err != nil {
			t.Fatal(err)
		}
		if _, err := reg.Register(directory, nil); err != nil {
			t.Fatal(err)
		}
		put(t, dir, "d/extra", []byte("extra"))
		if _, err := reg.Register(directory, nil); err == nil {
			t.Fatal("reused registration despite extra directory entry")
		}
	})
}
