package httpapi

import (
	"context"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

type Environment struct {
	Isolation, Cleanup    string
	Containers, Available int
	Offline, Reference    bool
}

func (s *server) workflowView(ctx context.Context, p run.Principal, op string) (object, error) {
	wf := s.Workflow
	d, e := s.draft(ctx, p, run.Read)
	if e != nil {
		return nil, e
	}
	var draft any
	if d.Revision > 0 {
		draft = object{"sample_count": len(d.Rows), "updated_at": d.Updated}
	}
	site := s.Environment
	reasons := []string{}
	if !site.Offline {
		reasons = append(reasons, "RUNTIME_UNAVAILABLE")
	}
	if !site.Reference {
		reasons = append(reasons, "REFERENCE_UNAVAILABLE")
	}
	if site.Isolation == "" {
		site.Isolation = "unavailable"
	}
	if site.Isolation == "unavailable" {
		reasons = append(reasons, "ISOLATION_UNAVAILABLE")
	}
	issues := []object{}
	for _, code := range reasons {
		issues = append(issues, issue(code, "environment"))
	}
	env := object{"container_ready": site.Available, "container_total": site.Containers, "isolation_level": site.Isolation, "cleanup_scope": site.Cleanup, "reference_ready": site.Reference, "intake_root_count": len(s.Scanner.RootsView()), "issues": issues}
	hooks := []string{}
	for _, h := range []string{"validate", "plan", "extract", "qc"} {
		if _, _, ok := wf.Hook(h); ok {
			hooks = append(hooks, h)
		}
	}
	tier := 1
	if wf.Tier() == "qualified" {
		tier = 2
	}
	item := object{"workflow_id": wf.ID(), "pack_id": wf.ID(), "name": wf.Name(), "version": wf.Version(), "upstream": wf.Upstream(), "engine": wf.Driver(), "qualification_tier": wf.Tier(), "tier": tier, "ready": len(reasons) == 0, "offline_ready": site.Offline, "reference_ready": site.Reference, "hooks": hooks, "draft": draft, "readiness_reasons": reasons, "contract_sha256": s.contract}
	if op == "listWorkflows" {
		return object{"workflows": []object{item}, "environment": env}, nil
	}
	return object{"workflow": item, "environment": env}, nil
}

func (s *server) workflowSchema() (object, error) {
	root, e := parseObject(s.Workflow.Projection())
	if e != nil {
		return nil, e
	}
	props := child(root, "properties")
	out := object{"schema_version": "1.0.0", "schema_dialect": root["$schema"], "contract_sha256": s.contract,
		"coverage":        object{"config": "projected", "options": "projected", "samples": "projected"},
		"authoring_modes": object{"config": []string{"schema_form", "yaml"}, "options": []string{"schema_form"}, "samples": []string{"tsv_upload", "inline_table"}},
		"input_modes":     object{"config": []string{"object"}, "options": []string{"object"}, "samples": []string{"inline_rows"}},
		"limits":          object{"max_request_bytes": 2 << 20, "max_sample_rows": 2000, "max_sample_columns": 64, "max_sample_column_name_length": 128, "max_sample_cell_length": 4096}}
	for k, target := range map[string]string{"config": "config_schema", "options": "option_schema", "samples": "sample_schema"} {
		schema := child(props, k)
		if schema == nil {
			return nil, invalid
		}
		schema["$schema"] = root["$schema"]
		if k == "config" {
			schema["x-helixweave-parameters"] = s.Workflow.ParameterCatalog()
		}
		if defs := root["$defs"]; defs != nil {
			schema["$defs"] = defs
		}
		if k == "samples" && child(schema, "items")["additionalProperties"] != false {
			return nil, invalid
		}
		out[target] = schema
	}
	return out, nil
}
