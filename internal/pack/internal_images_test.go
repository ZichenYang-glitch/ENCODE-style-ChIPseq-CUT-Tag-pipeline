package pack

import (
	"fmt"
	"maps"
	"slices"
	"strings"
	"testing"
)

func TestInternalImages(t *testing.T) {
	dir, root := fixture(t)
	raw, _, _ := strings.Cut(fixtureText(t, dir, "workflow.yaml"), "hooks:")
	const keys = "internal_images: [COUNT, 'SHARED:TOOL']"
	decl := strings.NewReplacer(
		"qualified", "standard",
		"driver: custom", "driver: nextflow\n  output_mode: files\n  "+keys,
		"resume_capability: none", "resume_capability: nextflow",
		"role: counts, glob:", "role: counts, process: COUNT, run_tag: total, task_path: total.tsv, glob:",
	).Replace(raw)
	compile := func(s string) (*AST, error) {
		put(t, dir, "workflow.yaml", []byte(s))
		return Compile(root)
	}
	a, err := compile(decl)
	if err != nil {
		t.Fatal(err)
	}
	contract := string(a.ResultContract())
	if !strings.Contains(contract, `"schema_version":"1.10"`) || !strings.Contains(contract, `"internal_images":["COUNT","SHARED:TOOL"]`) ||
		strings.Contains(contract, `"processes"`) || !strings.Contains(contract, `"task_path":"total.tsv"`) || !strings.Contains(contract, `"run_tag":"total"`) {
		t.Fatal(contract)
	}
	a.InternalImages()[0] = "changed"
	delete(a.OutputProcesses(), "COUNT")
	inventory := ProcessInventory{"COUNT": "output", "SHARED:TOOL": "internal"}
	if !slices.Equal(a.InternalImages(), []string{"COUNT", "SHARED:TOOL"}) || !maps.Equal(a.OutputProcesses(), map[string]bool{"COUNT": true}) ||
		!maps.Equal(a.Processes(), inventory.Names()) || !a.Processes()["SHARED:TOOL"] {
		t.Fatal("incorrect or mutable image inventory")
	}
	// Same binding set, different permission to share a producer's image.
	b, err := compile(strings.Replace(decl, keys, "internal_images: ['SHARED:TOOL']", 1))
	if err != nil || !maps.Equal(a.Processes(), b.Processes()) || string(b.ResultContract()) == contract || b.LockDigest() == a.LockDigest() {
		t.Fatal("sharing permission not bound", err)
	}
	for _, bad := range []string{
		"internal_images: []", "internal_images: null", "internal_images: [COUNT, COUNT]",
		"internal_images: ['file:KEY']", "internal_images: [A-B]", "internal_images: ['A::B']",
		keys + "\n  processes: {COUNT: output}", "processes: {COUNT: output, POOL: internal}",
	} {
		if _, err := compile(strings.Replace(decl, keys, bad, 1)); err == nil {
			t.Errorf("accepted %q", bad)
		}
	}
	for _, bad := range []string{
		strings.Replace(decl, "standard", "qualified", 1),
		strings.Replace(decl, "output_mode: files", "", 1),
		strings.NewReplacer("qualified", "standard", "driver: custom", "driver: custom\n  output_mode: files\n  "+keys).Replace(raw),
	} {
		if _, err := compile(bad); err == nil {
			t.Error("accepted internal_images outside standard Nextflow file outputs")
		}
	}
}

func TestInternalImageBindingLimit(t *testing.T) {
	dir, root := fixture(t)
	raw, _, _ := strings.Cut(fixtureText(t, dir, "workflow.yaml"), "hooks:")
	keys := make([]string, 4096)
	for i := range keys {
		keys[i] = fmt.Sprintf("I%d", i)
	}
	decl := strings.NewReplacer("qualified", "standard",
		"driver: custom", "driver: nextflow\n  output_mode: files\n  internal_images: ["+strings.Join(keys, ",")+"]",
		"resume_capability: none", "resume_capability: nextflow",
		"role: counts, glob:", "role: counts, process: I0, glob:",
	).Replace(raw)
	put(t, dir, "workflow.yaml", []byte(decl))
	a, err := Compile(root)
	if err != nil || len(a.Processes()) != 4096 {
		t.Fatal("shared binding counted twice", err)
	}
	put(t, dir, "workflow.yaml", []byte(strings.Replace(decl, "process: I0", "process: OTHER", 1)))
	if _, err := Compile(root); err == nil {
		t.Fatal("accepted 4097 distinct bindings")
	}
}

func TestTaskCoordinates(t *testing.T) {
	dir, root := fixture(t)
	raw, _, _ := strings.Cut(fixtureText(t, dir, "workflow.yaml"), "hooks:")
	const ref = "registry.example:5000/path/worker:1--build"
	const mapping = "task_coordinates: {COUNT: '" + ref + "', 'STAGE:COUNT': '" + ref + "'}"
	decl := strings.NewReplacer("qualified", "standard", "driver: custom", "driver: nextflow\n  output_mode: files\n  internal_images: ['STAGE:COUNT']", "resume_capability: none", "resume_capability: nextflow", "role: counts, glob:", "role: counts, process: COUNT, glob:").Replace(raw)
	write := func(s string) { put(t, dir, "workflow.yaml", []byte(s)) }
	write(decl)
	old, err := Compile(root)
	if err != nil || old.TaskCoordinates() != nil {
		t.Fatal(err)
	}
	put(t, dir, "pack.lock.json", old.Lock())
	mapped := strings.Replace(decl, "driver: nextflow", "driver: nextflow\n  "+mapping, 1)
	write(mapped)
	if _, err := Load(root, old.LockDigest()); err == nil {
		t.Fatal("added unapproved mapping")
	}
	a, err := Compile(root)
	if err != nil {
		t.Fatal(err)
	}
	if old.LockDigest() == a.LockDigest() || string(old.ResultContract()) != string(a.ResultContract()) {
		t.Fatal("wrong lock or output contract")
	}
	put(t, dir, "pack.lock.json", a.Lock())
	coords := a.TaskCoordinates()
	if !maps.Equal(coords, map[string]string{"COUNT": ref, "STAGE:COUNT": ref}) || !maps.Equal(coords, RegisteredCoordinates(root, a.LockDigest())) {
		t.Fatal(coords)
	}
	delete(coords, "COUNT")
	if a.TaskCoordinates()["COUNT"] != ref {
		t.Fatal("mutable coordinates")
	}
	write(strings.Replace(mapped, ref, "registry.example/path/worker@sha256:"+Digest(nil), 1))
	if _, err := Compile(root); err != nil {
		t.Fatal(err)
	}
	if _, err := Load(root, a.LockDigest()); err == nil || RegisteredCoordinates(root, a.LockDigest()) != nil {
		t.Fatal("coordinate drift")
	}
	for _, bad := range []string{
		"review_only: true\n" + mapped,
		strings.Replace(mapped, "standard", "qualified", 1),
		strings.Replace(mapped, mapping, "task_coordinates: {}", 1),
		strings.Replace(mapped, mapping, "task_coordinates: {COUNT: '"+ref+"'}", 1),
		strings.Replace(mapped, mapping, "task_coordinates: {COUNT: '"+ref+"', COUNT: '"+ref+"', 'STAGE:COUNT': '"+ref+"'}", 1),
		strings.Replace(mapped, "'STAGE:COUNT':", "'COUNT2':", 1),
		strings.Replace(mapped, ref, "worker:latest", 1),
		strings.Replace(mapped, ref, "registry.example/worker", 1),
		strings.Replace(mapped, ref, "registry.example/worker:${version}", 1),
		strings.Replace(mapped, ref, "registry.example/worker@sha256:abcd", 1),
		strings.Replace(mapped, ref, "--flag.invalid/worker:tag", 1),
	} {
		write(bad)
		if _, err := Compile(root); err == nil {
			t.Errorf("accepted %s", bad)
		}
	}
	write(decl)
	if _, err := Load(root, old.LockDigest()); err == nil {
		t.Fatal("stale installed lock")
	}
	restored, err := Compile(root)
	if err != nil || restored.LockDigest() != old.LockDigest() {
		t.Fatal("legacy lock drift", err)
	}
}
