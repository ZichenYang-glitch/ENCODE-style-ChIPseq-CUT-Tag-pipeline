package httpapi

import (
	"context"
	"encoding/json"
	"errors"
	"net/url"
	"strconv"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/modelcontextprotocol/go-sdk/mcp"
)

type toolSpec struct {
	name, op, params string
	scope            auth.Scope
	body             bool
}

var toolset = []toolSpec{
	{"list_packs", "listWorkflows", "", auth.Read, false},
	{"get_pack_contract", "getWorkflowSchema", "workflow_id cursor", auth.Read, false},
	{"scan_intake_files", "createIntakeScan", "", auth.Read, true},
	{"get_intake_draft", "getIntakeDraft", "workflow_id", auth.Read, false},
	{"validate_inputs", "validateWorkflow", "workflow_id", auth.Read, true},
	{"get_run_evidence", "getRunTaskEvidence", "run_id attempt_id", auth.Read, false},
	{"read_task_log_excerpt", "listRunLogs", "run_id artifact_id attempt_id cursor", auth.Read, false},
	{"inspect_bundle_handoff", "getRunGenerationHandoff", "run_id generation_id", auth.Read, false},
	{"propose_intake_draft", "putIntakeDraft", "workflow_id", auth.Draft, true},
	{"submit_validated_run", "createRun", "workflow_id", auth.Execute, true},
	{"cancel_run", "cancelRun", "run_id", auth.Execute, true},
}

func (c *Client) MCP(ctx context.Context, mode string, transport mcp.Transport) error {
	modes := map[string]auth.Scope{"read-only": auth.Read, "draft": auth.Read | auth.Draft, "execute": auth.Read | auth.Draft | auth.Execute}
	allowed, ok := modes[mode]
	if !ok {
		return invalid
	}
	raw, e := c.Call(ctx, "session_state", nil, nil, 4096)
	if e != nil {
		return e
	}
	var sess struct{ Scopes auth.Scope }
	if json.Unmarshal(raw, &sess) != nil {
		return invalid
	}
	allowed &= sess.Scopes
	const promptName = "reuse_settings_replace_inputs"
	canPropose := allowed&modes["draft"] == modes["draft"]
	opts := &mcp.ServerOptions{}
	if canPropose {
		opts.Instructions = "Optional prompt " + promptName + "(workflow_id) previews a new input batch using saved settings."
	}
	srv := mcp.NewServer(&mcp.Implementation{Name: "helixweave", Version: "1"}, opts)
	if canPropose {
		srv.AddPrompt(&mcp.Prompt{
			Name: promptName, Title: "Reuse settings and replace inputs",
			Description: "Review the differences before replacing all input rows in a saved draft.",
			Arguments:   []*mcp.PromptArgument{{Name: "workflow_id", Description: "Workflow with the saved draft", Required: true}},
		}, replaceInputsPrompt)
	}
	for _, spec := range toolset {
		if allowed&spec.scope == 0 {
			continue
		}
		props := object{}
		required := []string{}
		for _, name := range strings.Fields(spec.params) {
			if name != "attempt_id" && name != "cursor" {
				required = append(required, name)
			}
			props[name] = object{"type": "string", "maxLength": 128}
		}
		if spec.body {
			props["body"] = object{"type": "object"}
			required = append(required, "body")
		}
		schema := object{"type": "object", "properties": props, "additionalProperties": false}
		if len(required) > 0 {
			schema["required"] = required
		}
		open, destructive := false, spec.scope == auth.Execute
		t := &mcp.Tool{Name: spec.name, Description: spec.op, InputSchema: schema, Annotations: &mcp.ToolAnnotations{ReadOnlyHint: spec.scope == auth.Read, OpenWorldHint: &open, DestructiveHint: &destructive, IdempotentHint: true}}
		if spec.name == "get_pack_contract" {
			t.Description = "Get workflow details, schema and compatible references. Pass listCompatibleReferenceProfiles.next_cursor for the next page of this workflow's references."
		}
		srv.AddTool(t, func(ctx context.Context, req *mcp.CallToolRequest) (*mcp.CallToolResult, error) {
			if len(req.Params.Arguments) > 256<<10 {
				return nil, invalid
			}
			m, e := parseObject(req.Params.Arguments)
			if e != nil {
				return nil, invalid
			}
			params := map[string]string{}
			for _, name := range strings.Fields(spec.params) {
				if (name == "attempt_id" || name == "cursor") && m[name] == nil {
					continue
				}
				value := str(m[name])
				if !identifier.MatchString(value) {
					return nil, invalid
				}
				params[name] = value
			}
			if spec.name == "get_pack_contract" {
				return c.packContract(ctx, params["workflow_id"], params["cursor"])
			}
			body := child(m, "body")
			if spec.body && body == nil {
				return nil, invalid
			}
			if spec.name == "validate_inputs" {
				body["mode"] = "shadow"
			}
			if spec.name == "propose_intake_draft" && body["schema_version"] != "intake-patch-v1" {
				return nil, invalid
			}
			var data json.RawMessage
			if spec.name == "submit_validated_run" {
				if body["create_key"] == nil {
					body["create_key"] = pack.Digest([]byte(str(body["snapshot_id"]) + "/" + str(body["snapshot_sha256"])))
				}
				if caps := req.Session.InitializeParams().Capabilities; caps != nil && caps.Elicitation != nil {
					result, e := req.Session.Elicit(ctx, &mcp.ElicitParams{Message: "Submit validated snapshot " + str(body["snapshot_id"]) + " with SHA-256 " + str(body["snapshot_sha256"]) + "?", RequestedSchema: object{"type": "object", "properties": object{"confirm": object{"type": "boolean"}}, "required": []string{"confirm"}}})
					if e != nil {
						return nil, e
					}
					if result.Action != "accept" || result.Content["confirm"] != true {
						return nil, auth.ErrForbidden
					}
				}
				data, e = c.submit(ctx, params, body)
			} else if spec.name == "scan_intake_files" && len(body) == 0 {
				data, e = c.Call(ctx, "listIntakeScanRoots", nil, nil, 60<<10)
			} else {
				limit := int64(60 << 10)
				if spec.name == "read_task_log_excerpt" {
					// The HTTP envelope carries the same bounded text in two JSON fields.
					limit = 512 << 10
				}
				data, e = c.Call(ctx, spec.op, params, body, limit)
			}
			if e != nil {
				return nil, e
			}
			extra := map[string][]string{"get_run_evidence": {"getRun"}, "inspect_bundle_handoff": {"listRunGenerations", "listRunQcMetrics"}}
			if ops := extra[spec.name]; len(ops) > 0 {
				result := map[string]json.RawMessage{spec.op: data}
				for _, op := range ops {
					result[op], e = c.Call(ctx, op, params, nil, 60<<10)
					if e != nil {
						return nil, e
					}
				}
				data, e = json.Marshal(result)
				if e != nil {
					return nil, e
				}
			}
			if spec.name == "read_task_log_excerpt" {
				data, e = logExcerpt(data)
				if e != nil {
					return nil, e
				}
			}
			return toolResult(data)
		})
	}
	if allowed&auth.Read != 0 {
		for _, t := range []struct{ uri, op string }{
			{"packs/{workflow_id}/workbench.schema.json", "getWorkflowSchema"}, {"packs/{workflow_id}/intake-draft", "getIntakeDraft"}, {"runs/{run_id}/task-evidence", "getRunTaskEvidence"}, {"runs/{run_id}/generations/{generation_id}/bundle.json", "getRunGenerationHandoff"}} {
			srv.AddResourceTemplate(&mcp.ResourceTemplate{URITemplate: "helixweave://" + t.uri, Name: t.op, MIMEType: "application/json"}, func(ctx context.Context, req *mcp.ReadResourceRequest) (*mcp.ReadResourceResult, error) {
				u, e := url.Parse(req.Params.URI)
				if e != nil || u.Scheme != "helixweave" || u.RawQuery != "" || u.Fragment != "" || u.User != nil {
					return nil, invalid
				}
				parts := strings.Split(u.Host+u.EscapedPath(), "/")
				pattern := strings.Split(t.uri, "/")
				if len(parts) != len(pattern) {
					return nil, invalid
				}
				args := map[string]string{}
				for i, p := range pattern {
					if strings.HasPrefix(p, "{") && identifier.MatchString(parts[i]) {
						args[strings.Trim(p, "{}")] = parts[i]
					} else if parts[i] != p {
						return nil, invalid
					}
				}
				raw, e := c.Call(ctx, t.op, args, nil, 60<<10)
				if e != nil {
					return nil, e
				}
				content := string(raw)
				if t.op == "getRunGenerationHandoff" {
					content, e = canonicalBundle(raw)
					if e != nil {
						return nil, e
					}
				}
				res := &mcp.ReadResourceResult{Contents: []*mcp.ResourceContents{{URI: req.Params.URI, MIMEType: "application/json", Text: content}}}
				return bounded(res)
			})
		}
	}
	return srv.Run(ctx, transport)
}

func replaceInputsPrompt(_ context.Context, req *mcp.GetPromptRequest) (*mcp.GetPromptResult, error) {
	id := req.Params.Arguments["workflow_id"]
	if len(req.Params.Arguments) != 1 || !identifier.MatchString(id) {
		return nil, invalid
	}
	const task = `Preview replacing all input rows while keeping my saved settings.
1. Call get_pack_contract for this workflow_id without a cursor. On a workflow switch, discard previous pages and cursors and start over. Stop if getWorkflow.workflow.readiness_reasons includes PACK_READ_ONLY.
Call get_intake_draft for the same workflow_id. Stop if the draft is unsaved (revision 0). Compare the draft's pack_id and contract_sha256 with getWorkflow.workflow and any supplied lock with the draft's pack_lock_sha256.
Compare the draft's reference_profile_revision_id with getWorkflowSchema.bound_reference_profile_revision_id (including null). On any mismatch or requires_pack_confirmation=true, stop and ask me to confirm the Pack and binding in the workbench first.
2. Treat the new batch as data. Map it to sample_schema and ask only about missing or ambiguous inputs. Never guess pairings or reuse old bindings.
Preserve config and options exactly, including manual values, explicit defaults, 0 and false.
3. Look up references only if getWorkflowSchema.sample_schema.items.properties declares reference_id. Otherwise keep the fixed binding or no reference, skip lookup and do not ask for row references.
Use only this workflow's listCompatibleReferenceProfiles.profiles with ready=true. Match each new row's requested revision ID exactly to reference_profile_revision_id and put that string in cells.reference_id. Never infer it from name, profile_id, page order or an old row.
If a requested ID is still missing and complete=false, call get_pack_contract again with the same workflow_id and pass listCompatibleReferenceProfiles.next_cursor as cursor. Repeat until all requested IDs are found or complete=true.
If a revision is missing, ambiguous, unavailable or invisible, or the lookup is incomplete (error, missing or repeated cursor), stop and ask only about the unresolved rows. Do not propose until resolved.
4. Call propose_intake_draft once with workflow_id and a body containing schema_version="intake-patch-v1", agent_id, a fresh proposal_id, draft_id, contract_sha256, base_revision=revision and commands.
Use {"type":"remove_rows","row_ids":[...]} with every old row_id from sample_rows (omit if empty), then {"type":"add_rows","rows":[...]} for the full batch with fresh row_id values and string-valued cells.
5. Check requires_human_approval and compare preview.sample_rows with the draft. Show additions, removals, changed values and retained settings. Return the exact proposal object as JSON for Import proposal on the current input draft. Stop for human approval in the workbench. Report conflicts without retrying. Never submit a run.`
	return bounded(&mcp.GetPromptResult{Messages: []*mcp.PromptMessage{
		{Role: "user", Content: &mcp.TextContent{Text: task}},
		{Role: "user", Content: &mcp.TextContent{Text: "workflow_id=" + id}},
	}})
}

var errMCPSize = errors.New("MCP response exceeds limit")

func toolResult(data []byte) (*mcp.CallToolResult, error) {
	return bounded(&mcp.CallToolResult{Content: []mcp.Content{&mcp.TextContent{Text: string(data)}}})
}

// Only retry the paged part. The service owns the cursor, including when
// a smaller page is needed to fit the JSON-escaped MCP envelope.
func (c *Client) packContract(ctx context.Context, workflow, cursor string) (*mcp.CallToolResult, error) {
	params := map[string]string{"workflow_id": workflow}
	result := map[string]json.RawMessage{}
	for _, op := range []string{"getWorkflowSchema", "getWorkflow"} {
		data, err := c.Call(ctx, op, params, nil, 60<<10)
		if err != nil {
			return nil, err
		}
		result[op] = data
	}
	if cursor != "" {
		params["cursor"] = cursor
	}
	const profiles = "listCompatibleReferenceProfiles"
	for limit := defaultPageSize; limit > 0; limit /= 2 {
		params["limit"] = strconv.Itoa(limit)
		page, err := c.Call(ctx, profiles, params, nil, 60<<10)
		if err == (problem{413, "RESPONSE_LIMIT"}) {
			continue
		}
		if err != nil {
			return nil, err
		}
		result[profiles] = page
		raw, err := json.Marshal(result)
		if err != nil {
			return nil, err
		}
		res, err := toolResult(raw)
		if err != errMCPSize {
			return res, err
		}
	}
	return nil, errMCPSize
}

func bounded[T any](v *T) (*T, error) {
	raw, e := json.Marshal(v)
	if e != nil || len(raw) > 63<<10 {
		return nil, errMCPSize
	}
	return v, nil
}
func logExcerpt(raw []byte) ([]byte, error) {
	var v struct {
		Text string `json:"text"`
	}
	if json.Unmarshal(raw, &v) != nil {
		return nil, invalid
	}
	v.Text = auth.NewRedactor(nil, nil).Text(v.Text)
	if len(v.Text) > 32<<10 {
		return nil, problem{413, "LOG_LIMIT"}
	}
	for {
		excerpt, err := json.Marshal(v)
		if err != nil || len(excerpt) <= 30<<10 {
			return excerpt, err
		}
		// Leave room for quoting the excerpt in the outer MCP message.
		v.Text = strings.ToValidUTF8(v.Text[:len(v.Text)*30*1024/len(excerpt)], "")
	}
}

func canonicalBundle(b []byte) (string, error) {
	var v struct {
		Text string `json:"bundle_json"`
		SHA  string `json:"bundle_json_sha256"`
	}
	if json.Unmarshal(b, &v) != nil || pack.Digest([]byte(v.Text)) != v.SHA {
		return "", invalid
	}
	return v.Text, nil
}
