package runner

import (
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"slices"
	"strings"
	"testing"
	"text/template"
	"time"
)

// Exercise the actual CLI template, including quoting and the ID returned by Docker.
func inspectRow(t *testing.T, format, id, label, status, ref, dir, config string, exit int) string {
	t.Helper()
	tmpl, err := template.New("inspect").Funcs(template.FuncMap{"json": func(v any) string {
		b, e := json.Marshal(v)
		traceOK(t, e)
		return string(b)
	}}).Parse(format)
	traceOK(t, err)
	var b strings.Builder
	traceOK(t, tmpl.Execute(&b, map[string]any{
		"Id": id, "Image": config,
		"Config": map[string]any{"Labels": map[string]string{"helixweave.task": label}, "WorkingDir": dir, "Image": ref},
		"State":  map[string]any{"Status": status, "ExitCode": exit},
	}))
	return b.String()
}

func TestDockerTaskBatch(t *testing.T) {
	d, i, _ := setup(t, "nextflow", "docker")
	h := handle(i)
	putTrace(t, d.DB, area(h)+"/exit", Reconciliation{Scope: h.Scope})
	config := "sha256:" + strings.Repeat("e", 64)
	ref := "local/task@" + config
	ids := make([]string, 300)
	for j := range ids {
		ids[j] = fmt.Sprintf("%064x", j)
	}
	var removed []string
	query, cancel := context.WithTimeout(t.Context(), 5*time.Second)
	defer cancel()
	queryEnd, _ := query.Deadline()
	calls := map[string]int{}
	d.dockerCommand = func(ctx context.Context, args ...string) (string, error) {
		calls[args[0]]++
		switch args[0] {
		case "ps":
			return strings.Join(ids, "\n"), nil
		case "inspect":
			var rows []string
			for _, id := range slices.Backward(args[5:]) {
				rows = append(rows, inspectRow(t, args[4], id, h.containerName(), "exited", ref, "/work/"+id, config, slices.Index(ids, id)%10))
			}
			return strings.Join(rows, "\n"), nil
		case "image":
			return config, nil
		case "rm":
			deadline, ok := ctx.Deadline()
			if !ok || !deadline.After(queryEnd) || time.Until(deadline) > 12*time.Second {
				t.Fatal("cleanup did not get an independent timeout")
			}
			removed = append(removed, args[1:]...)
			return "", nil
		}
		t.Fatalf("unexpected call %v", args)
		return "", nil
	}
	r, err := d.finishTasks(query, h, Reconciliation{Scope: h.Scope})
	traceOK(t, err)
	t.Logf("300 containers: %v total=%d", calls, calls["ps"]+calls["inspect"]+calls["image"]+calls["rm"])
	if calls["ps"] != 1 || calls["inspect"] != 3 || calls["image"] != 1 || calls["rm"] != 3 {
		t.Errorf("unexpected CLI call counts %v", calls)
	}
	if !slices.Equal(removed, ids) || len(r.Containers) != len(ids) || !r.Drained || !r.InventoryComplete {
		t.Fatal("incomplete inventory or cleanup")
	}
	for j, f := range r.Containers {
		if f.ID != ids[j] || f.Workdir != "/work/"+ids[j] || f.Exit != j%10 || f.Image != ref || f.ImageID != config || f.ExpectedID != config {
			t.Fatal(j, f)
		}
	}
}

func TestDockerTaskBatchRetry(t *testing.T) {
	d, i, _ := setup(t, "nextflow", "docker")
	h := handle(i)
	pending := Reconciliation{Scope: h.Scope, Observation: Observation{Status: "unknown"}}
	putTrace(t, d.DB, area(h)+"/permit", h)
	putTrace(t, d.DB, area(h)+"/exit", pending)
	config := "sha256:" + strings.Repeat("e", 64)
	ref := "local/task@" + config
	ids := make([]string, 130)
	for j := range ids {
		ids[j] = fmt.Sprintf("%064x", j)
	}
	var removed, stopped []string
	mode := ""
	d.dockerCommand = func(_ context.Context, args ...string) (string, error) {
		switch args[0] {
		case "ps":
			if mode == "duplicate-list" {
				return ids[0] + "\n" + ids[0], nil
			}
			return strings.Join(ids, "\n"), nil
		case "inspect":
			var rows []string
			var err error
			for _, id := range args[5:] {
				label, status := h.containerName(), "exited"
				if id == ids[129] {
					switch mode {
					case "missing":
						continue
					case "duplicate":
						id = ids[128]
					case "other-batch":
						id = ids[0]
					case "unknown":
						id = strings.Repeat("a", 64)
						status = "running"
					case "wrong-label":
						label = "other"
						status = "running"
					case "running":
						status = "running"
					case "timeout":
						err = context.DeadlineExceeded
					}
				}
				rows = append(rows, inspectRow(t, args[4], id, label, status, ref, "/work/\t\n"+id, config, 0))
			}
			return strings.Join(rows, "\n"), err
		case "image":
			return config, nil
		case "stop":
			stopped = append(stopped, args[len(args)-1])
			return "", nil
		case "rm":
			receipt, err := d.proof(h)
			traceOK(t, err)
			if !receipt.Drained || !receipt.InventoryComplete || len(receipt.Containers) != len(ids) {
				t.Fatal("premature cleanup")
			}
			removed = append(removed, args[1:]...)
			return "", nil
		}
		t.Fatalf("unexpected call %v", args)
		return "", nil
	}
	for _, mode = range []string{"duplicate-list", "missing", "duplicate", "other-batch", "unknown", "wrong-label", "running", "timeout"} {
		r, err := d.finishTasks(t.Context(), h, pending)
		if !errors.Is(err, ErrUnknown) || r.Drained || r.InventoryComplete || len(removed) != 0 {
			t.Fatal(mode, r, err)
		}
		prior, err := d.proof(h)
		traceOK(t, err)
		if prior.Status != "unknown" || prior.Drained || prior.InventoryComplete || len(prior.Containers) != 0 {
			t.Fatal(mode, "lost pending receipt")
		}
	}
	if !slices.Equal(stopped, ids[129:]) {
		t.Fatal("wrong stop targets", stopped)
	}
	mode = ""
	r, err := d.finishTasks(t.Context(), h, pending)
	traceOK(t, err)
	if !slices.Equal(removed, ids) || r.Containers[129].Workdir != "/work/\t\n"+ids[129] {
		t.Fatal("retry lost scoped inventory")
	}
}
