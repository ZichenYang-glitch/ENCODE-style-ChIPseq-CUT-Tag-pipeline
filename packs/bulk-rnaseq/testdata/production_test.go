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
	if len(names) != 56 || names["BBMAP_BBSPLIT"] || !names["FASTQC"] || !maps.Equal(a.Processes(), map[string]bool{
		"CUSTOM_TX2GENE": true, "RSEQC_TIN": true, "SALMON_QUANT": true,
		"STAR_ALIGN": true, "MULTIQC": true, "TXIMETA_TXIMPORT": true,
	}) {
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
			if err := site.CheckImages(ctx, names); backend == "docker" && !errors.Is(err, context.Canceled) || backend == "apptainer" && err != nil {
				t.Fatal("image-field check not reached", err)
			}
			// Cancellation stops at the first inspect in an unordered map.
			// Check every Docker selector in isolation as well.
			if backend == "docker" {
				for name, ref := range site.TaskImages {
					row := site
					row.TaskImages = map[string]TaskImage{name: ref}
					if !errors.Is(row.CheckImages(ctx, map[string]bool{name: true}), context.Canceled) {
						t.Fatal("inspect boundary not reached", name)
					}
				}
			}
			// This separate call is the actual execution path. Do not pass the
			// review list as if S2f could assign missing task ownership.
			if !errors.Is(site.CheckImages(ctx, a.Processes()), fs.ErrInvalid) {
				t.Fatal("unverified execution accepted")
			}
			for _, change := range []string{"missing", "extra", "test", "digest"} {
				bad, allowed := site, names
				bad.TaskImages = maps.Clone(site.TaskImages)
				switch change {
				case "missing":
					delete(bad.TaskImages, "FASTQC")
				case "extra":
					bad.TaskImages["UNLISTED"] = bad.TaskImages["FASTQC"]
				case "test":
					bad.TaskImages["BBMAP_BBSPLIT"] = bad.TaskImages["FASTQC"]
					delete(bad.TaskImages, "FASTQC")
					if backend == "docker" {
						// Isolate the substitution before a valid row can reach inspect.
						allowed = map[string]bool{"FASTQC": true}
						bad.TaskImages = map[string]TaskImage{"BBMAP_BBSPLIT": site.TaskImages["FASTQC"]}
					}
				case "digest":
					// Every row must fail before inspect, regardless of map order.
					for name, ref := range bad.TaskImages {
						ref.SHA256 = pack.Digest([]byte("wrong"))
						bad.TaskImages[name] = ref
					}
				}
				if !errors.Is(bad.CheckImages(ctx, allowed), fs.ErrInvalid) {
					t.Fatal("did not reject", change)
				}
			}
			t.Logf("56 review names reach image fields, execution with %d selectors blocked", len(a.Processes()))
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
