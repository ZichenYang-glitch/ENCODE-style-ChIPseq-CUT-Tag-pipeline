package httpapi

import (
	"bytes"
	"context"
	"database/sql"
	"encoding/json"
	"errors"
	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"io"
	"io/fs"
	"net/http"
	"regexp"
	"strconv"
	"strings"
	"time"
)

const defaultPageSize = 100

func pageArgs(r *http.Request) (int64, int, error) {
	var cursor int64
	limit := defaultPageSize
	var err error
	if v := r.URL.Query().Get("cursor"); v != "" {
		cursor, err = strconv.ParseInt(v, 10, 64)
		if err != nil || cursor < 0 {
			return 0, 0, invalid
		}
	}
	if v := r.URL.Query().Get("limit"); v != "" {
		limit, err = strconv.Atoi(v)
		if err != nil || limit < 1 || limit > 200 {
			return 0, 0, invalid
		}
	}
	return cursor, limit, nil
}
func (s *server) page(r *http.Request, p run.Principal, kind string) (object, error) {
	cursor, limit, e := pageArgs(r)
	if e != nil {
		return nil, e
	}
	id := r.PathValue("run_id")
	if kind == "profiles" {
		// Only advertise revisions admitted by this deployment. The database
		// also retains revisions belonging to older deployment manifests.
		active := map[string]string{}
		for version, ref := range s.References {
			active[version] = ref.Name
		}
		raw, err := json.Marshal(active)
		if err != nil {
			return nil, err
		}
		id = string(raw)
	}
	return s.Store.Page(r.Context(), p, kind, id, cursor, limit)
}
func timestamp(t time.Time) any {
	if t.IsZero() {
		return nil
	}
	return t.UTC()
}
func (s *server) evidence(r *http.Request, p run.Principal, logs bool) (object, error) {
	id, q := r.PathValue("run_id"), r.URL.Query()
	cursor, limit, e := pageArgs(r)
	if e != nil {
		return nil, e
	}
	attempt, artifact := q.Get("attempt_id"), q.Get("artifact_id")
	if logs && artifact != "engine.log" {
		if ref, part, ok := strings.Cut(artifact, "."); ok {
			if !identifier.MatchString(ref) || attempt != "" && attempt != ref {
				return nil, invalid
			}
			attempt, artifact = ref, part
		}
	}
	a, e := s.Store.Attempt(r.Context(), p, id, attempt)
	empty := object{"run_id": id, "attempt_id": a.Intent.Attempt, "items": []object{}, "issues": []object{}, "complete": true, "next_cursor": nil}
	if !logs && errors.Is(e, sql.ErrNoRows) && q.Get("attempt_id") == "" {
		return empty, nil
	}
	if e != nil {
		return nil, e
	}
	if s.Executor == nil {
		return nil, unavailable
	}
	i := a.Intent
	if logs {
		// Explicit artifact IDs address a published log. A stream selector
		// without an artifact addresses the corresponding attempt stream.
		if artifact == "" {
			switch q.Get("stream_name") {
			case "", "stdout", ".command.out":
				artifact = "stdout"
			case "stderr", ".command.err":
				artifact = "stderr"
			case "engine.log":
				artifact = "engine.log"
			default:
				return nil, invalid
			}
		}
		return s.logPage(r.Context(), i, artifact, cursor, q.Get("tail"))
	}
	rows := []object{}
	add := func(key, process, status, hash, sample string, exit *int) {
		if !identifier.MatchString(key) {
			return
		}
		if !identifier.MatchString(process) {
			process = i.Engine
		}
		if i.Engine != "nextflow" && !identifier.MatchString(sample) {
			sample = ""
		}
		if q.Get("sample_id") != "" && q.Get("sample_id") != sample || q.Get("execution") != "" && q.Get("execution") != status {
			return
		}
		attribution := "UNASSIGNED"
		if sample != "" {
			attribution = "TAG"
		}
		if strings.Trim(hash, "0123456789abcdef/") != "" || len(hash) > 64 {
			hash = ""
		}
		rows = append(rows, object{"task_key": key, "attempt_id": i.Attempt, "process": process, "execution": status, "sample_id": nullable(sample), "sample_attribution": attribution, "task_hash": hash, "filtered_upstream": false, "native_id": nil, "exit_status": exit, "started_at": nil, "completed_at": nil, "duration_seconds": nil, "log_artifact_id": nil})
	}
	phases := map[string]string{"reserved": "PENDING", "launching": "PENDING", "running": "RUNNING", "succeeded": "SUCCEEDED", "failed": "FAILED", "cancelled": "ABORTED", "interrupted": "INTERRUPTED", "COMPLETED": "SUCCEEDED", "CACHED": "CACHED", "FAILED": "FAILED", "ABORTED": "ABORTED", "RUNNING": "RUNNING", "SUBMITTED": "PENDING"}
	switch i.Engine {
	case "nextflow":
		tasks, e := s.Executor.Local.Tasks(i)
		if e != nil {
			empty["issues"] = []object{issue("TRACE_UNAVAILABLE", "trace")}
			empty["complete"] = false
			return empty, nil
		}
		for _, task := range tasks {
			status := phases[task.Status]
			if status == "" {
				status = "UNKNOWN"
			}
			before := len(rows)
			add(task.ID, task.Process, status, task.Hash, task.Sample, &task.Exit)
			if len(rows) > before {
				row := rows[before]
				row["process"] = task.Process
				row["image_sha256"] = task.Image
				row["produced_by_attempt_id"] = nullable(task.Origin)
			}
		}
	case "custom":
		status := phases[a.Phase]
		if status == "" {
			status = "UNKNOWN"
			if a.Exit != nil && *a.Exit == 0 {
				status = "SUCCEEDED"
			}
		}
		add(i.Attempt, i.Engine, status, "", "", a.Exit)
		if len(rows) > 0 {
			rows[0]["started_at"] = timestamp(a.Claimed)
			rows[0]["completed_at"] = timestamp(a.Finished)
			rows[0]["log_artifact_id"] = i.Attempt + ".stdout"
		}
	default:
		empty["issues"] = []object{issue("TRACE_UNAVAILABLE", "trace")}
		empty["complete"] = false
		return empty, nil
	}
	start := min(cursor, int64(len(rows)))
	end := min(start+int64(limit), int64(len(rows)))
	empty["items"] = rows[start:end]
	if end < int64(len(rows)) {
		empty["next_cursor"] = strconv.FormatInt(end, 10)
		empty["complete"] = false
	}
	return empty, nil
}

// The initial engine log can precede the session receipt. Cover this
// window as well as previous sessions mentioned by a resumed launch.
var nextflowSession = regexp.MustCompile(`(?i)[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}`)

func (s *server) logPage(ctx context.Context, i run.Intent, artifact string, cursor int64, tail string) (object, error) {
	if artifact == "" {
		artifact = "stdout"
	}
	if artifact != "stdout" && artifact != "stderr" && artifact != "engine.log" {
		return nil, fs.ErrNotExist
	}
	f, e := s.Executor.Disk.Work.Read("runs/" + i.Run + "/attempts/" + i.Attempt + "/" + artifact)
	if e != nil {
		return nil, e
	}
	defer func() { _ = f.Close() }()
	st, e := f.Stat()
	if e != nil {
		return nil, e
	}
	const maxPage = 32 << 10
	size := st.Size()
	if cursor > size {
		return nil, invalid
	}
	nlines := 0
	if tail != "" {
		n, e := strconv.Atoi(tail)
		if e != nil || n < 1 || n > 1000 || cursor != 0 {
			return nil, invalid
		}
		nlines = n
		cursor = max(0, size-maxPage)
	}
	raw, e := io.ReadAll(io.NewSectionReader(f, cursor, min(maxPage, size-cursor)))
	if e != nil {
		return nil, e
	}
	end := cursor + int64(len(raw))
	// Redact only complete lines. An arbitrary offset inside a credential never reveals its suffix.
	if cursor > 0 {
		var prev [1]byte
		if _, e = f.ReadAt(prev[:], cursor-1); e != nil {
			return nil, e
		}
		if prev[0] != '\n' {
			_, raw, _ = bytes.Cut(raw, []byte{'\n'})
		}
	}
	if end < size {
		if cut := bytes.LastIndexByte(raw, '\n'); cut >= 0 {
			end -= int64(len(raw) - cut - 1)
			raw = raw[:cut+1]
		} else {
			raw = nil
		}
	}
	if nlines > 0 {
		lines := bytes.SplitAfter(raw, []byte{'\n'})
		if len(lines) > 0 && len(lines[len(lines)-1]) == 0 {
			lines = lines[:len(lines)-1]
		}
		raw = bytes.Join(lines[max(0, len(lines)-nlines):], nil)
	}
	if i.Engine == "nextflow" {
		raw = nextflowSession.ReplaceAll(raw, []byte("[redacted]"))
	}
	result := auth.NewRedactor(nil, nil).Text(string(raw))
	if len(result) > maxPage {
		result = result[:maxPage]
	}
	out := object{"attempt_id": i.Attempt, "artifact_id": artifact, "text": result, "next_cursor": nil, "complete": end >= size}
	chunks := []object{}
	if result != "" {
		chunks = append(chunks, object{"cursor": strconv.FormatInt(cursor, 10), "text": result})
	}
	out["chunks"] = chunks
	if end < size {
		out["next_cursor"] = strconv.FormatInt(end, 10)
	}
	return out, ctx.Err()
}
