package httpapi

import (
	"cmp"
	"context"
	"crypto/rand"
	"encoding/json"
	jsonv2 "encoding/json/v2"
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

// Use the same command names for local help, dispatch and the run ID shorthand.
const (
	removeRun        = "RUN [--mode run|work] --if-revision N --operation-key KEY --yes"
	removeGeneration = "RUN --generation ID --manifest-sha256 SHA --if-revision N --operation-key KEY --yes"
)

var cliCommands = map[string]struct{ op, usage string }{
	"pack list":         {"listWorkflows", "[--cursor C]"},
	"pack schema":       {"getWorkflowSchema", "PACK"},
	"ref list":          {"listCompatibleReferenceProfiles", "PACK [--cursor C]"},
	"intake roots":      {"listIntakeScanRoots", ""},
	"intake scan":       {"createIntakeScan", "(--root ID [--workflow PACK] | --file REQUEST.json) [--prefix RELATIVE_DIR] [--cursor C]"},
	"draft get":         {"getIntakeDraft", "PACK"},
	"draft put":         {"putIntakeDraft", "PACK --file DRAFT.json [--if-revision N] [--contract-sha256 SHA]"},
	"validate":          {"validateWorkflow", "PACK --file REQUEST.json [--issue-snapshot --if-revision N --contract-sha256 SHA]"},
	"run list":          {"listRuns", "[--cursor C]"},
	"run get":           {"getRun", "RUN [--wait]"},
	"run evidence":      {"getRunTaskEvidence", "RUN [--attempt ID] [--status STATE] [--cursor C]"},
	"run logs":          {"listRunLogs", "RUN [--attempt ID] [--artifact ID] [--tail N] [--cursor C]"},
	"run start":         {"startRun", "RUN --file REQUEST.json [--wait]"},
	"run submit":        {"createRun", "PACK --snapshot-id ID --confirm-snapshot SHA [--operation-key KEY] [--wait]"},
	"run cancel":        {"cancelRun", "RUN [--if-revision N]"},
	"bundle list":       {"listRunGenerations", "RUN [--cursor C]"},
	"bundle handoff":    {"getRunGenerationHandoff", "RUN [--generation ID] [--raw-canonical]"},
	"bundle prune":      {"deleteGeneration", removeGeneration + " --role ROLE"},
	"bundle delete":     {"deleteRun", removeRun + " 或 " + removeGeneration},
	"run delete":        {"deleteRun", removeRun},
	"generation prune":  {"deleteGeneration", removeGeneration + " --role ROLE"},
	"generation delete": {"deleteGeneration", removeGeneration},
}

const scanHint = "多流程站点请用 helixweave pack list 和 helixweave intake roots 核对 ID。例如 helixweave intake scan --root intake --workflow extra-count"

// CommandHelp needs neither a site nor a bearer token.
func CommandHelp(path []string) string {
	name := strings.Join(path, " ")
	cmd, ok := cliCommands[name]
	if !ok || !slices.Equal(path, strings.Fields(name)) {
		return ""
	}
	usage := strings.TrimSpace("helixweave "+name+" "+cmd.usage) + " [--json]\n"
	if name == "intake scan" {
		usage += scanHint + "\n指定流程后，按组扫描目录并绑定当前草稿。续页保持流程和目录不变，用 --cursor 传入 next_cursor。草稿变更后请从首页重扫。\n--file 与 --root、--workflow 互斥。非空 --prefix 和 --cursor 覆盖文件中的对应字段。\n"
	}
	return usage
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
		if name == "run" && cliCommands["run "+args[0]].op == "" {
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
	var prefix string
	if name == "intake scan" {
		f.StringVar(&prefix, "prefix", "", "relative subdirectory within the intake root")
	}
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
	op := cliCommands[name].op
	if op == "" {
		return nil, invalid
	}
	if name == "intake scan" {
		// A file supplies its own target. Only paging and directory overrides apply to both modes.
		bad := id != "" || (*file == "") == (*root == "")
		f.Visit(func(arg *flag.Flag) {
			switch arg.Name {
			case "prefix", "cursor":
			case "root", "file", "workflow":
				if arg.Value.String() == "" || *file != "" && arg.Name == "workflow" {
					bad = true
				}
			default:
				bad = true
			}
		})
		if bad {
			return nil, invalid
		}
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
		if *workflow != "" {
			raw, err := c.Call(ctx, "getIntakeDraft", map[string]string{"workflow_id": *workflow}, nil, 4<<20)
			if err != nil {
				return nil, err
			}
			var d struct {
				Workflow string `json:"workflow_id"`
				ID       string `json:"draft_id"`
				Revision *int64 `json:"revision"`
				Contract string `json:"contract_sha256"`
			}
			if jsonv2.Unmarshal(raw, &d) != nil || d.Workflow != *workflow || d.ID == "" || d.Revision == nil || *d.Revision < 0 || d.Contract == "" {
				return nil, invalid
			}
			body["draft_id"], body["base_revision"], body["contract_sha256"] = d.ID, *d.Revision, d.Contract
			body["view"] = "groups"
		}
		if prefix != "" {
			body["prefix"] = prefix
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
			if name == "intake scan" && e == invalid && *file == "" && *workflow == "" {
				return object{"ok": false, "error": e.Error(), "hint": scanHint}, e
			}
			if missing, ok := e.(missingRunBinding); ok {
				return object{"ok": false, "error": e.Error(), "issues": []object{missing.issue.public()}}, e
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
