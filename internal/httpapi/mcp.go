package httpapi

import (
	"context"
	_ "embed"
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
	{"list_packs", "listWorkflows", "cursor", auth.Read, false},
	{"get_pack_contract", "getWorkflowSchema", "workflow_id cursor", auth.Read, false},
	{"scan_intake_files", "createIntakeScan", "", auth.Read, true},
	{"get_intake_draft", "getIntakeDraft", "workflow_id", auth.Read, false},
	{"validate_inputs", "validateWorkflow", "workflow_id", auth.Read, true},
	{"get_run_evidence", "getRunTaskEvidence", "run_id attempt_id cursor", auth.Read, false},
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
		switch spec.name {
		case "list_packs":
			t.Description = "List one page of workflows with your draft summaries and the default environment. Pass next_cursor as cursor for the next page. Stop at null."
		case "get_pack_contract":
			t.Description = "Get workflow details, schema and compatible references. Pass listCompatibleReferenceProfiles.next_cursor for the next page of this workflow's references."
		case "get_run_evidence":
			t.Description = "Get run details and one page of task evidence. For each next page, reuse run_id, set attempt_id to the first page's getRunTaskEvidence.attempt_id and pass getRunTaskEvidence.next_cursor as cursor. Stop at null and check the evidence's complete and issues fields."
		case "scan_intake_files":
			t.Description = "Pass an empty body to list roots. For grouped directory scans pass root_id and the active workflow_id in body, with optional prefix. Reuse the same body with next_cursor as cursor until null. To pin an editor revision, replace workflow_id with draft_id, base_revision and contract_sha256."
		case "get_intake_draft":
			t.Description = "Read this workflow's draft, settings and input rows. Revision 0 means there is no saved draft to reuse."
		case "propose_intake_draft":
			t.Description = "Preview an intake-patch-v1 body against the same workflow's get_intake_draft result. Return the proposal JSON for human review in Import proposal. This does not save the draft or start a run."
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
			switch spec.name {
			case "list_packs":
				return c.boundedToolPage(ctx, spec.op, params, nil)
			case "get_pack_contract":
				return c.pagedTool(ctx, params, "workflow_id", "listCompatibleReferenceProfiles", spec.op, "getWorkflow")
			case "get_run_evidence":
				return c.pagedTool(ctx, params, "run_id", spec.op, "getRun")
			}
			body := child(m, "body")
			if spec.body && body == nil {
				return nil, invalid
			}
			if spec.name == "scan_intake_files" && str(body["root_id"]) != "" {
				if _, given := body["view"]; !given {
					body["view"] = "groups"
				}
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
			if spec.name == "inspect_bundle_handoff" {
				result := map[string]json.RawMessage{spec.op: data}
				for _, op := range []string{"listRunGenerations", "listRunQcMetrics"} {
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

//go:embed skills/helixweave-author/SKILL.md
var authorSkill string

func replaceInputsPrompt(_ context.Context, req *mcp.GetPromptRequest) (*mcp.GetPromptResult, error) {
	id := req.Params.Arguments["workflow_id"]
	if len(req.Params.Arguments) != 1 || !identifier.MatchString(id) {
		return nil, invalid
	}
	// Only the Markdown body belongs in the prompt. Keep the workflow ID separate.
	_, body, _ := strings.Cut(authorSkill, "\n---")
	return bounded(&mcp.GetPromptResult{Messages: []*mcp.PromptMessage{
		{Role: "user", Content: &mcp.TextContent{Text: strings.TrimSpace(body)}},
		{Role: "user", Content: &mcp.TextContent{Text: "workflow_id=" + id}},
	}})
}

var errMCPSize = errors.New("MCP response exceeds limit")

func toolResult(data []byte) (*mcp.CallToolResult, error) {
	return bounded(&mcp.CallToolResult{Content: []mcp.Content{&mcp.TextContent{Text: string(data)}}})
}

func (c *Client) pagedTool(ctx context.Context, params map[string]string, idKey, pageOp string, details ...string) (*mcp.CallToolResult, error) {
	detailParams := map[string]string{idKey: params[idKey]}
	result := map[string]json.RawMessage{}
	for _, op := range details {
		data, err := c.Call(ctx, op, detailParams, nil, 60<<10)
		if err != nil {
			return nil, err
		}
		result[op] = data
	}
	return c.boundedToolPage(ctx, pageOp, params, result)
}

// Only retry the paged part. The service owns the cursor, including when
// a smaller page is needed to fit the JSON-escaped MCP envelope.
func (c *Client) boundedToolPage(ctx context.Context, pageOp string, params map[string]string, details map[string]json.RawMessage) (*mcp.CallToolResult, error) {
	for limit := defaultPageSize; limit > 0; limit /= 2 {
		params["limit"] = strconv.Itoa(limit)
		page, err := c.Call(ctx, pageOp, params, nil, 60<<10)
		if err == (problem{413, "RESPONSE_LIMIT"}) {
			continue
		}
		if err != nil {
			return nil, err
		}
		if details != nil {
			details[pageOp] = page
			page, err = json.Marshal(details)
			if err != nil {
				return nil, err
			}
		}
		res, err := toolResult(page)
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
