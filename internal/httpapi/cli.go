package httpapi

import (
	"cmp"
	"context"
	"crypto/rand"
	"encoding/json"
	"errors"
	"flag"
	"io"
	"os"
	"slices"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

type runResponse struct {
	Run struct {
		ID         string `json:"run_id"`
		Generation string `json:"current_generation_id"`
		State      string
		Revision   int64
	}
}

// Command maps the scripted surface onto the same routes as stdio MCP.
func (c *Client) Command(ctx context.Context, args []string) (any, error) {
	if len(args) == 0 {
		return nil, invalid
	}
	name := args[0]
	args = args[1:]
	if name != "validate" {
		if len(args) == 0 {
			return nil, invalid
		}
		if name == "run" && !slices.Contains(strings.Fields("list get start submit cancel logs evidence delete"), args[0]) {
			name = "run get"
		} else {
			name += " " + args[0]
			args = args[1:]
		}
	}
	f := flag.NewFlagSet(name, flag.ContinueOnError)
	f.SetOutput(io.Discard)
	var id string
	if len(args) > 0 && !strings.HasPrefix(args[0], "-") {
		id = args[0]
		args = args[1:]
	}
	workflow := f.String("workflow", id, "Pack ID")
	file := f.String("file", "", "request JSON")
	generation := f.String("generation", "", "generation ID")
	attempt := f.String("attempt", "", "attempt ID")
	status := f.String("status", "", "execution status")
	artifact := f.String("artifact", "", "log artifact")
	rev := f.Int64("if-revision", -1, "expected revision")
	contract := f.String("contract-sha256", "", "draft contract")
	issue := f.Bool("issue-snapshot", false, "issue a validation snapshot")
	canonical := f.Bool("raw-canonical", false, "write original bundle bytes")
	wait := f.Bool("wait", false, "wait for terminal Run")
	snap := f.String("snapshot-id", "", "validated snapshot")
	confirm := f.String("confirm-snapshot", "", "confirmed snapshot digest")
	root := f.String("root", "", "intake root ID")
	cursor := f.String("cursor", "", "page cursor")
	tail := f.String("tail", "", "tail lines")
	yes := f.Bool("yes", false, "confirm deletion")
	role := f.String("role", "", "eligible artifact role to prune")
	manifest := f.String("manifest-sha256", "", "confirmed generation manifest digest")
	mode := f.String("mode", "", "run or work deletion mode")
	key := f.String("operation-key", "", "idempotency key")
	if e := f.Parse(args); e != nil || f.NArg() != 0 || *canonical && name != "bundle handoff" {
		return nil, invalid
	}
	ops := map[string]string{"validate": "validateWorkflow", "draft get": "getIntakeDraft", "draft put": "putIntakeDraft", "pack list": "listWorkflows", "pack schema": "getWorkflowSchema", "ref list": "listCompatibleReferenceProfiles", "intake roots": "listIntakeScanRoots", "intake scan": "createIntakeScan", "run list": "listRuns", "run get": "getRun", "run evidence": "getRunTaskEvidence", "run logs": "listRunLogs", "run start": "startRun", "run submit": "createRun", "run cancel": "cancelRun", "bundle list": "listRunGenerations", "bundle handoff": "getRunGenerationHandoff", "bundle prune": "deleteGeneration", "bundle delete": "deleteRun", "run delete": "deleteRun", "generation prune": "deleteGeneration", "generation delete": "deleteGeneration"}
	op := ops[name]
	if op == "" {
		return nil, invalid
	}
	if name == "run evidence" && *status != "" {
		*status = strings.ToUpper(*status)
		if !slices.Contains(strings.Fields("PENDING RUNNING SUCCEEDED CACHED FAILED ABORTED INTERRUPTED UNKNOWN"), *status) {
			return nil, problem{422, "INVALID_EXECUTION_STATUS"}
		}
	}
	params := map[string]string{}
	var body object
	if *file != "" {
		fd, e := os.Open(*file)
		if e != nil {
			return nil, e
		}
		defer func() { _ = fd.Close() }()
		raw, e := io.ReadAll(io.LimitReader(fd, (2<<20)+1))
		if e != nil || len(raw) > 2<<20 {
			return nil, invalid
		}
		body, e = parseObject(raw)
		if e != nil {
			return nil, e
		}
	}
	switch name {
	case "validate", "draft get", "draft put", "pack schema", "ref list", "run submit":
		params["workflow_id"] = *workflow
	case "pack list", "intake roots", "intake scan", "run list":
	default:
		params["run_id"] = id
	}
	if name == "bundle handoff" && *generation == "" || name == "run cancel" && *rev < 1 {
		raw, e := c.Call(ctx, "getRun", params, nil, 1<<20)
		if e != nil {
			return nil, e
		}
		var st runResponse
		if json.Unmarshal(raw, &st) != nil || st.Run.Revision < 1 {
			return nil, invalid
		}
		*rev = st.Run.Revision
		if name == "bundle handoff" {
			if st.Run.Generation == "" {
				return nil, problem{404, "GENERATION_NOT_FOUND"}
			}
			*generation = st.Run.Generation
		}
	}
	if op == "deleteRun" || op == "deleteGeneration" {
		if !*yes || *role != "" && !strings.HasSuffix(name, " prune") || *manifest != "" && *generation == "" || body != nil && (*mode != "" || *role != "" || *key != "" || *rev >= 0 || *manifest != "" || *generation != "") {
			return nil, invalid
		}
		if body == nil {
			body = object{"operation_key": *key, "expected_revision": *rev}
			switch {
			case strings.HasSuffix(name, " prune"):
				body["mode"], body["artifact_roles"] = "artifacts", []string{*role}
			case name == "generation delete" || name == "bundle delete" && *generation != "":
				body["mode"] = "generation"
			default:
				body["mode"] = cmp.Or(*mode, "run")
			}
			if *generation != "" {
				body["generation_id"], body["manifest_sha256"] = *generation, *manifest
			}
		}
		if name == "bundle delete" && body["mode"] == "generation" {
			op = "deleteGeneration"
		}
		if name == "generation delete" && body["mode"] != "generation" || strings.HasSuffix(name, " prune") && body["mode"] != "artifacts" || *mode != "" && body["mode"] != *mode {
			return nil, invalid
		}
	} else if *generation != "" {
		params["generation_id"] = *generation
	}
	for k, v := range map[string]string{"attempt_id": *attempt, "execution": *status, "artifact_id": *artifact} {
		if v != "" {
			params[k] = v
		}
	}
	switch name {
	case "validate", "draft put":
		if body == nil {
			return nil, invalid
		}
		if *rev >= 0 {
			body["base_revision"] = *rev
		}
		if *contract != "" {
			body["contract_sha256"] = *contract
		}
		if name == "validate" {
			body["mode"] = "shadow"
			if *issue {
				body["mode"] = "issue_snapshot"
			}
		}
	case "intake scan":
		if body == nil {
			body = object{"root_id": *root}
		}
		if *cursor != "" {
			body["cursor"] = *cursor
		}
	case "run logs":
		if *tail != "" {
			params["tail"] = *tail
		}
	case "run submit":
		if *confirm == "" || *snap == "" {
			return nil, invalid
		}
		if *key == "" {
			*key = rand.Text()
		}
		body = object{"create_key": *key, "snapshot_id": *snap, "snapshot_sha256": *confirm}
	case "run cancel":
		body = object{"expected_run_revision": *rev}
	}
	if *cursor != "" && name != "intake scan" {
		params["cursor"] = *cursor
	}
	if *issue && (*rev < 1 || *contract == "") {
		return nil, invalid
	}
	if *wait && name != "run submit" && name != "run get" && name != "run start" {
		return nil, invalid
	}
	for {
		var raw json.RawMessage
		var e error
		if op == "createRun" {
			raw, e = c.submit(ctx, params, body)
		} else {
			raw, e = c.Call(ctx, op, params, body, 4<<20)
		}
		if e != nil {
			if _, missing := e.(missingPackVersion); missing {
				return object{"ok": false, "error": e.Error(), "issues": []object{packVersionIssue()}}, e
			}
			return nil, e
		}
		if name == "validate" {
			var v struct{ Valid bool }
			if json.Unmarshal(raw, &v) != nil {
				return nil, invalid
			}
			if !v.Valid {
				return raw, problem{422, "INVALID_INPUTS"}
			}
		}
		if *canonical {
			return canonicalBundle(raw)
		}
		if !*wait {
			return raw, nil
		}
		var st runResponse
		if json.Unmarshal(raw, &st) != nil || st.Run.State == "" {
			return nil, errors.New("missing Run state")
		}
		switch st.Run.State {
		case "succeeded":
			return raw, nil
		case "failed", "cancelled", "retryable", "verification_failed":
			return raw, problem{409, "RUN_STOPPED"}
		}
		select {
		case <-ctx.Done():
			return nil, ctx.Err()
		case <-time.After(time.Second):
		}
		params = map[string]string{"run_id": st.Run.ID}
		op, body = "getRun", nil
	}
}

func (c *Client) submit(ctx context.Context, params map[string]string, body object) (json.RawMessage, error) {
	raw, e := c.Call(ctx, "createRun", params, body, 1<<20)
	if e != nil {
		return nil, e
	}
	var st runResponse
	if e = json.Unmarshal(raw, &st); e != nil {
		return nil, e
	}
	params = map[string]string{"run_id": st.Run.ID}
	if st.Run.State == "created" {
		raw, e = c.Call(ctx, "triggerPreflight", params, object{"expected_run_revision": st.Run.Revision}, 1<<20)
		if e != nil {
			return nil, e
		}
		if e = json.Unmarshal(raw, &st); e != nil {
			return nil, e
		}
	}
	if st.Run.State == "planned" {
		key := pack.Digest([]byte("start/" + str(body["create_key"])))
		return c.Call(ctx, "startRun", params, object{"schema_version": "run-start-v1", "mode": "initial", "expected_run_revision": st.Run.Revision, "operation_key": key, "parent_attempt_id": nil, "cache_envelope_sha256": nil}, 1<<20)
	}
	return raw, nil
}
