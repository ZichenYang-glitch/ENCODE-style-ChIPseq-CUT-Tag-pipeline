package httpapi

import (
	"context"
	"encoding/json"
	"errors"
	"io/fs"
	"net/http"
	"strconv"

	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

type Environment struct {
	Isolation, Cleanup    string
	Containers, Available int
	Offline, Reference    bool
	HasParameterFile      bool
}

// Only public projections survive registration. A catalog entry has no
// runtime, input roots, draft store or executable Hook code.
type catalogEntry struct {
	id                        string
	item, environment, schema object
}

func workflowContract(wf *pack.AST) (string, error) {
	var lock struct {
		Contract string `json:"contract_sha256"`
	}
	if wf == nil || wf.ID() == "" || json.Unmarshal(wf.Lock(), &lock) != nil || len(lock.Contract) != 64 {
		return "", invalid
	}
	return lock.Contract, nil
}

func (c *Config) newContract(wf *pack.AST) (string, error) {
	contract, err := workflowContract(wf)
	if err != nil {
		return "", err
	}
	if c.Workflow == nil {
		return "", errors.New("missing default workflow")
	}
	if id := wf.ID(); c.Workflow.ID() == id || c.activePack(id) != nil || c.readOnlyPack(id) != nil {
		return "", errors.New("duplicate workflow ID")
	}
	return contract, nil
}

type activePack struct {
	workflow    *pack.AST
	contract    string
	environment Environment
	inputs      pack.InputSources
	hooks       hook.Site
}

// RegisterActive adds one current version in deployment order. Only the
// workflow-specific fields are selected. The handler owns all shared state.
func (c *Config) RegisterActive(next Config) error {
	contract, err := c.newContract(next.Workflow)
	if err != nil {
		return err
	}
	c.active = append(c.active, activePack{next.Workflow, contract, next.Environment,
		next.InputSources, next.Hooks})
	return nil
}

func (c *Config) activePack(id string) *activePack {
	for i := range c.active {
		if c.active[i].workflow.ID() == id {
			return &c.active[i]
		}
	}
	return nil
}

// Bind on a value copy so simultaneous requests never change each other's Pack.
func (a *activePack) bind(s server) *server {
	s.Workflow, s.contract, s.Environment = a.workflow, a.contract, a.environment
	s.InputSources, s.Hooks = a.inputs, a.hooks
	return &s
}

func (s *server) forWorkflow(id string) *server {
	if id == s.Workflow.ID() {
		return s
	}
	if a := s.activePack(id); a != nil {
		return a.bind(*s)
	}
	return nil
}

// RegisterReadOnly adds a locked Pack to an unpublished catalog in deployment order.
func (c *Config) RegisterReadOnly(wf *pack.AST) error {
	contract, err := c.newContract(wf)
	if err != nil {
		return err
	}
	schema, err := workflowSchema(wf, contract)
	if err != nil {
		return err
	}
	item, env := workflowInfo(wf, contract, Environment{Isolation: "unavailable"}, 0, []string{"PACK_READ_ONLY"})
	c.readOnly = append(c.readOnly, catalogEntry{wf.ID(), item, env, schema})
	return nil
}

func (c *Config) readOnlyPack(id string) *catalogEntry {
	for i := range c.readOnly {
		if c.readOnly[i].id == id {
			return &c.readOnly[i]
		}
	}
	return nil
}

func (c *Config) readOnlyView(r *http.Request, op string) (object, error) {
	if entry := c.readOnlyPack(r.PathValue("workflow_id")); entry != nil {
		switch op {
		case "getWorkflow":
			return object{"workflow": entry.item, "environment": entry.environment}, nil
		case "getWorkflowSchema":
			return entry.schema, nil
		case "listCompatibleReferenceProfiles":
			// Catalog entries have no site bindings, even if the active Pack has references.
			if _, _, err := pageArgs(r); err != nil {
				return nil, err
			}
			return object{"profiles": []object{}, "complete": true, "next_cursor": nil}, nil
		}
	}
	return nil, fs.ErrNotExist
}

func (s *server) workflowView(r *http.Request, p run.Principal, op string) (object, error) {
	// Every page reports the default environment, even when its draft is off-page.
	item, env := s.workflowItem()
	if op == "getWorkflow" {
		summaries, err := s.draftSummaries(r.Context(), p, []string{s.Workflow.ID()})
		if err != nil {
			return nil, err
		}
		if summary := summaries[s.Workflow.ID()]; summary != nil {
			item["draft"] = summary
		}
		return object{"workflow": item, "environment": env}, nil
	}

	out := object{"environment": env}
	// The default is first, followed by active and then read-only entries.
	activeCount := 1 + len(s.active)
	start, end := 0, activeCount+len(s.readOnly)
	if q := r.URL.Query(); q.Has("cursor") || q.Has("limit") {
		cursor, limit, err := pageArgs(r)
		if err != nil {
			return nil, err
		}
		start = int(min(cursor, int64(end)))
		out["next_cursor"] = nil
		if start+limit < end {
			end = start + limit
			out["next_cursor"] = strconv.Itoa(end)
		}
	}
	items := make([]object, 0, end-start)
	activeIDs := make([]string, 0, max(0, min(end, activeCount)-start))
	for i := start; i < end; i++ {
		if i >= activeCount {
			items = append(items, s.readOnly[i-activeCount].item)
			continue
		}
		entry, id := item, s.Workflow.ID()
		if i > 0 {
			current := s.active[i-1].bind(*s)
			entry, _ = current.workflowItem()
			id = current.Workflow.ID()
		}
		activeIDs = append(activeIDs, id)
		items = append(items, entry)
	}
	summaries, err := s.draftSummaries(r.Context(), p, activeIDs)
	if err != nil {
		return nil, err
	}
	for i, id := range activeIDs {
		if summary := summaries[id]; summary != nil {
			items[i]["draft"] = summary
		}
	}
	out["workflows"] = items
	return out, nil
}

func (s *server) draftSummaries(ctx context.Context, p run.Principal, ids []string) (map[string]object, error) {
	if len(ids) == 0 {
		return nil, nil
	}
	summaries, err := s.Store.DraftSummaries(ctx, p, ids)
	if errors.Is(err, run.ErrInvalidDraft) {
		return nil, invalid
	}
	return summaries, err
}

func (s *server) workflowItem() (object, object) {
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
	return workflowInfo(s.Workflow, s.contract, site, len(s.Scanner.RootsView()), reasons)
}

func workflowInfo(wf *pack.AST, contract string, site Environment, roots int, reasons []string) (object, object) {
	issues := []object{}
	for _, code := range reasons {
		issues = append(issues, issue(code, "environment"))
	}
	env := object{"container_ready": site.Available, "container_total": site.Containers, "isolation_level": site.Isolation, "cleanup_scope": site.Cleanup, "reference_ready": site.Reference, "intake_root_count": roots, "issues": issues}
	hooks := []string{}
	for _, h := range []string{"validate", "plan", "extract", "qc"} {
		if _, ok := wf.Hook(h); ok {
			hooks = append(hooks, h)
		}
	}
	tier := 1
	if wf.Tier() == "qualified" {
		tier = 2
	}
	item := object{"workflow_id": wf.ID(), "pack_id": wf.ID(), "name": wf.Name(), "version": wf.Version(), "upstream": wf.Upstream(), "engine": wf.Driver(), "qualification_tier": wf.Tier(), "tier": tier, "ready": len(reasons) == 0, "offline_ready": site.Offline, "reference_ready": site.Reference, "hooks": hooks, "draft": nil, "readiness_reasons": reasons, "contract_sha256": contract}
	item["review_only"] = wf.ReviewOnly()
	item["declared_roles"], item["qc_metric_count"] = wf.DeclaredResults()
	return item, env
}

func workflowSchema(wf *pack.AST, contract string) (object, error) {
	root, e := parseObject(wf.Projection())
	if e != nil {
		return nil, e
	}
	props := child(root, "properties")
	out := object{"schema_version": "1.0.0", "schema_dialect": root["$schema"], "contract_sha256": contract,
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
			schema["x-helixweave-parameters"] = wf.ParameterCatalog()
		}
		if k == "samples" {
			if paths := wf.PathColumns(); len(paths) > 0 {
				schema["x-helixweave-path-columns"] = paths
			}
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

// ProjectDraft uses the same active versions as the workbench, including
// when the draft is read through a route without a workflow path.
func (c *Config) ProjectDraft(id, contract string, raw []byte) (inputs, annotations []byte, err error) {
	a := c.Workflow
	if id != a.ID() {
		p := c.activePack(id)
		if p == nil {
			return nil, nil, fs.ErrInvalid
		}
		a = p.workflow
	}
	return a.ProjectStoredDraft(id, contract, raw)
}
