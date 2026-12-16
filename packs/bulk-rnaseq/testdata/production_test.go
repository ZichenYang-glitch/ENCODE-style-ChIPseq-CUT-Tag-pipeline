// Loaded into internal/runner only by the offline Pack test's go -overlay.
package runner

import (
	"context"
	"encoding/json"
	"errors"
	"io/fs"
	"maps"
	"os"
	"path/filepath"
	"slices"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func TestBulkProductionReview(t *testing.T) {
	dir := os.Getenv("PRODUCTION_REVIEW_FIXTURE")
	read := func(name string) []byte {
		t.Helper()
		raw, err := os.ReadFile(filepath.Join(dir, name))
		traceOK(t, err)
		return raw
	}
	root, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
	traceOK(t, err)
	defer root.Close()
	a, err := pack.Load(root, pack.Digest(read("pack.lock.json")))
	traceOK(t, err)
	var table struct {
		Processes map[string]struct {
			Coordinate string `json:"image_coordinate"`
		}
	}
	traceOK(t, json.Unmarshal(read("production-images.json"), &table))
	names := map[string]bool{}
	images := map[string]TaskImage{}
	for process, row := range table.Processes {
		names[process] = true
		images[process] = TaskImage{SHA256: pack.Digest([]byte(row.Coordinate))}
	}
	outputs := map[string]bool{
		"CUSTOM_TX2GENE": true, "RSEQC_TIN": true, "SALMON_QUANT": true,
		"STAR_ALIGN": true, "MULTIQC": true, "TXIMETA_TXIMPORT": true,
	}
	approved := a.Processes()
	if len(names) != 56 || names["BBMAP_BBSPLIT"] || !names["FASTQC"] || !maps.Equal(approved, names) {
		t.Fatal("wrong production scope")
	}

	for _, backend := range []string{"docker", "apptainer"} {
		t.Run(backend, func(t *testing.T) {
			// A cancelled context reaches the Docker inspect boundary without
			// spawning the client. SIF stand-ins are inert coordinate strings.
			ctx, cancel := context.WithCancel(t.Context())
			cancel()
			site := Site{Engine: "nextflow", Version: "25.10.2", Runtime: backend, TaskImages: maps.Clone(images)}
			temp := t.TempDir()
			for name, ref := range site.TaskImages {
				ref.Image = "example.invalid/review@sha256:" + ref.SHA256
				if backend == "apptainer" {
					ref.Image = filepath.Join(temp, ref.SHA256+".sif")
					traceOK(t, os.WriteFile(ref.Image, []byte(table.Processes[name].Coordinate), 0600))
				}
				site.TaskImages[name] = ref
			}
			var admission ImageAdmission
			if err := admission.CheckTasks(ctx, site, approved); backend == "docker" && !errors.Is(err, context.Canceled) || backend == "apptainer" && err != nil {
				t.Fatal("image-field check not reached", err)
			}
			// Cancellation stops at the first inspect in an unordered map.
			// Check every Docker selector in isolation as well.
			if backend == "docker" {
				for name, ref := range site.TaskImages {
					row := site
					row.TaskImages = map[string]TaskImage{name: ref}
					if !errors.Is(row.CheckImages(ctx, map[string]bool{name: approved[name]}), context.Canceled) {
						t.Fatal("inspect boundary not reached", name)
					}
				}
				t.Log("56 selectors reach the cancelled Docker inspect boundary, no client launched")
			} else {
				if len(admission.sifs) != 34 {
					t.Fatal("wrong number of measured SIF stand-ins", len(admission.sifs))
				}
				t.Log("56 selectors verified against 34 coordinate-text SIF stand-ins")
			}
			for _, change := range []string{"outputs-only", "missing", "extra", "case", "test", "digest"} {
				bad := site
				bad.TaskImages = maps.Clone(site.TaskImages)
				switch change {
				case "outputs-only":
					maps.DeleteFunc(bad.TaskImages, func(name string, _ TaskImage) bool { return !outputs[name] })
				case "missing":
					delete(bad.TaskImages, "FASTQC")
				case "extra":
					bad.TaskImages["UNLISTED"] = bad.TaskImages["FASTQC"]
				case "case":
					bad.TaskImages["fastqc"] = bad.TaskImages["FASTQC"]
					delete(bad.TaskImages, "FASTQC")
				case "test":
					bad.TaskImages["BBMAP_BBSPLIT"] = bad.TaskImages["FASTQC"]
					delete(bad.TaskImages, "FASTQC")
				case "digest":
					// Every row must fail before inspect, regardless of map order.
					for name, ref := range bad.TaskImages {
						ref.SHA256 = pack.Digest([]byte("wrong"))
						bad.TaskImages[name] = ref
					}
				}
				if err := bad.CheckImages(ctx, approved); !errors.Is(err, fs.ErrInvalid) {
					t.Fatal("did not reject", change, err)
				}
			}
			t.Log("rejected 6 outputs only, missing, extra, same-size rename, test substitution and wrong digest")
		})
	}

	// S2f counterexample. The same process without a handoff cannot
	// represent even one tagged sample, or two untagged rows.
	proposed := TracePlan{Processes: pack.ProcessInventory{"FASTQC": "auxiliary"}}
	one := TaskEvidence{Process: "FASTQC", Tag: "-"}
	if _, err := proposed.assign([]TaskEvidence{one}, true); err != nil {
		t.Fatal(err)
	}
	for _, rows := range [][]TaskEvidence{
		{{Process: "FASTQC", Tag: "s000001"}},
		{{Process: "FASTQC", Tag: "s000001"}, {Process: "FASTQC", Tag: "s000002"}},
		{one, one},
	} {
		if _, err := proposed.assign(rows, true); !errors.Is(err, fs.ErrInvalid) {
			t.Fatal("unsupported ownership")
		}
	}

	fr, err := safefs.Open(safefs.Reference, os.Getenv("BULK_REVIEW_INPUTS"), safefs.Options{})
	traceOK(t, err)
	defer fr.Close()
	data, err := pack.Read(fr, "conformance.json", 1<<20)
	traceOK(t, err)
	var fixtures []struct {
		Inputs    any
		Reference *pack.Reference
		Engine    map[string]any `json:"engine_params"`
	}
	traceOK(t, json.Unmarshal(data, &fixtures))
	f := fixtures[0]
	admitted, err := a.AdmitFixture(fr, f.Reference, nil, f.Inputs, f.Engine)
	traceOK(t, err)
	doc, err := a.PlanDocument(admitted.Inputs, admitted.References, nil)
	traceOK(t, err)
	p, err := bundle.Plan(a.ResultContract(), doc)
	traceOK(t, err)
	if len(p.Processes) != len(names) {
		t.Fatal("incomplete dictionary")
	}
	plan := TracePlan{Processes: p.Processes}
	for name := range names {
		if outputs[name] {
			if p.Processes[name] != "output" {
				t.Fatal("missing output selector", name)
			}
			continue
		}
		if p.Processes[name] != "image_only" {
			t.Fatal("unexpected task rights", name)
		}
		// Even a partial attempt must reject a row before binding producers.
		for _, task := range []TaskEvidence{
			{Process: name, Tag: "-", Status: "COMPLETED"},
			{Process: name, Tag: "s000001", Status: "COMPLETED"},
			{Process: name, Tag: "unknown", Status: "COMPLETED"},
			{Process: name, Tag: "-", Status: "FAILED", Exit: 1},
			{Process: name, Tag: "-", Status: "CACHED", Origin: "prior"},
		} {
			if _, err := plan.assign([]TaskEvidence{task}, false); !errors.Is(err, fs.ErrInvalid) {
				t.Fatal("accepted image-only task", name, task.Tag, task.Status)
			}
		}
	}
	t.Log("50 image-only names each reject untagged, sample-tagged, unknown-tagged, failed and cached tasks")
	keys := map[[2]string]bool{}
	var paths []string
	for _, rule := range p.Tasks {
		keys[[2]string{rule.Process, rule.Tag}] = true
		paths = append(paths, rule.Pattern)
	}
	if len(p.Rows) != 7 || len(p.Owners) != 5 || len(keys) != 18 || len(paths) != 31 || !keys[[2]string{"SALMON_QUANT", "s000001"}] || !keys[[2]string{"MULTIQC", "-"}] {
		t.Fatal("unexpected synthetic output plan")
	}
	if _, err := p.Select(paths); err != nil {
		t.Fatal(err)
	}
	for i := range paths {
		if _, err := p.Select(slices.Delete(slices.Clone(paths), i, i+1)); err == nil {
			t.Fatal("missing required output", paths[i])
		}
	}
	t.Log("7 rows, 5 owners, 18 planned task keys, 31 required outputs, 31 omissions rejected")
}
