package main

import (
	"encoding/json"
	"os"
	"os/exec"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/modelcontextprotocol/go-sdk/mcp"
)

func TestManualAndAgentParameterDraft(t *testing.T) {
	dir, _, _ := observationPack(t, "zero")
	section := "sections: [{id: settings, title: Settings, expose: [style, enabled, offset, label, copies], defaults: {style: compact, enabled: true, offset: 3, copies: 2}}]"
	writeFixture(t, dir, "workflow.yaml", strings.Replace(readFixture(t, dir, "workflow.yaml"), "sections: []", section, 1))
	writeFixture(t, dir, "upstream/params.json", `{"$schema":"https://json-schema.org/draft/2020-12/schema","type":"object","properties":{
		"style":{"type":"string","enum":["compact","full"]},"enabled":{"type":"boolean"},"offset":{"type":"integer"},
		"label":{"type":"string"},"copies":{"type":"integer"},"unit":{"const":"fragments"}}}`)
	wf := lockInputPack(t, dir)
	ctx, bin := t.Context(), buildService(t)
	s := startService(t, ctx, bin, dir, 0, func(d *deployment) { d.ReadOnlyPacks = []localPack{extraPack(t)} })
	defer s.stop()
	s.request("POST", "auth/login", record{"username": "tester", "password": "fixture-password"}, true, 200)
	cmd := exec.CommandContext(ctx, bin, "mcp", "--mode", "draft")
	cmd.Env = append(os.Environ(), "HELIXWEAVE_URL="+s.origin, "HELIXWEAVE_TOKEN="+s.token)
	session, err := mcp.NewClient(&mcp.Implementation{Name: "test", Version: "1"}, nil).Connect(ctx, &mcp.CommandTransport{Command: cmd}, nil)
	requireOK(t, err)
	defer func() { _ = session.Close() }()
	tools, err := session.ListTools(ctx, nil)
	requireOK(t, err)
	for _, tool := range tools.Tools {
		if tool.Name == "submit_validated_run" {
			t.Fatal("draft mode exposed run submission")
		}
	}
	tool := func(id, name string, body record) record {
		t.Helper()
		args := record{"workflow_id": id}
		if body != nil {
			args["body"] = body
		}
		result, err := session.CallTool(ctx, &mcp.CallToolParams{Name: name, Arguments: args})
		requireOK(t, err)
		if result.IsError {
			t.Fatal(name, result.Content)
		}
		var out record
		requireOK(t, json.Unmarshal([]byte(result.Content[0].(*mcp.TextContent).Text), &out))
		return out
	}
	if !pack.EqualJSON(tool(wf.ID(), "get_pack_contract", nil)["getWorkflowSchema"], s.request("GET", countAPI+"schema", nil, true, 200)) {
		t.Fatal("MCP and browser received different contracts")
	}
	extra := tool("extra-count", "get_pack_contract", nil)
	if !pack.EqualJSON(extra["getWorkflowSchema"], s.request("GET", "workflows/extra-count/schema", nil, true, 200)) ||
		len(extra["listCompatibleReferenceProfiles"].(record)["profiles"].([]any)) != 0 {
		t.Fatal("read-only Pack must advertise its own schema with no bound references")
	}
	const path = countAPI + "intake-draft"
	get := func() record { return s.request("GET", path, nil, true, 200) }
	put := func(d, config record) record {
		body := editing(d)
		body["config"] = config
		body["sample_rows"] = []record{{"row_id": "r1", "cells": record{"sample": "A", "fragments": "17"}}}
		return s.request("PUT", path, body, true, 200)
	}
	want := record{"label": "manual", "style": "compact", "enabled": false, "offset": 0}
	// Start the Agent from only the user's label, with all choices unset.
	manual := put(get(), want)
	base := put(manual, record{"label": "manual"})
	propose := func(id string) record {
		t.Helper()
		d := tool(wf.ID(), "get_intake_draft", nil)
		res := tool(wf.ID(), "propose_intake_draft", record{
			"schema_version": "intake-patch-v1", "agent_id": "test", "proposal_id": id,
			"draft_id": d["draft_id"], "base_revision": d["revision"], "contract_sha256": d["contract_sha256"],
			"commands": []record{
				{"type": "set_config", "path": []string{"style"}, "value": "compact"},
				{"type": "set_config", "path": []string{"enabled"}, "value": false},
				{"type": "set_config", "path": []string{"offset"}, "value": 0},
			},
		})
		if res["requires_human_approval"] != true || !pack.EqualJSON(res["preview"].(record)["config"], want) || !pack.EqualJSON(get(), d) {
			t.Fatal("MCP preview changed the draft or lost explicit choices")
		}
		return res["proposal"].(record)
	}
	stale := propose("first")
	edited := put(base, record{"label": "manual", "offset": 7})
	if s.request("PUT", path, stale, true, 409)["code"] != "REVISION_CONFLICT" || !pack.EqualJSON(get(), edited) {
		t.Fatal("stale approval overwrote a manual edit")
	}
	approved := s.request("PUT", path, propose("revised"), true, 200)
	if !pack.EqualJSON(get(), approved) || approved["revision"] != edited["revision"].(float64)+1 {
		t.Fatal("approval did not save exactly one revision")
	}
	for _, draft := range []record{manual, approved} {
		raw, err := json.Marshal(draft["sample_rows"])
		requireOK(t, err)
		var rows []pack.WorkbenchRow
		requireOK(t, json.Unmarshal(raw, &rows))
		inputs, err := wf.WorkbenchInputs(draft["config"].(record), draft["options"].(record), rows)
		requireOK(t, err)
		params, err := wf.Parameters(inputs, nil, nil)
		requireOK(t, err)
		sheet, err := wf.SampleSheet(inputs)
		requireOK(t, err)
		effective := record{"label": "manual", "style": "compact", "enabled": false, "offset": 0, "copies": 2, "unit": "fragments"}
		if !pack.EqualJSON(draft["config"], want) || !pack.EqualJSON(params, effective) || string(sheet) != "sample\tfragments\nA\t17\n" {
			t.Fatal("unexpected explicit or effective inputs", draft["revision"], draft["config"], params, string(sheet))
		}
	}
	db := controlSQL{serviceDB(t, s.volumes[safefs.Database]), t}
	defer func() { _ = db.Close() }()
	if db.count("SELECT count(*) FROM input_snapshots WHERE kind='snapshot'") != 0 ||
		db.count("SELECT count(*) FROM runs") != 0 || db.count("SELECT count(*) FROM run_attempts") != 0 {
		t.Fatal("draft approval issued a snapshot or started a run")
	}
}
