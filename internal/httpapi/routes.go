package httpapi

import "github.com/ZichenYang-glitch/helixweave/internal/auth"

type operation struct {
	method, path, id string
	scope            auth.Scope
}

var operations = []operation{
	{"POST", "/api/v1/agent-slots/{slot_id}/runs", "runAgentSlot", auth.Draft},
	{"GET", "/api/v1/auth/accounts", "list_accounts", auth.Read},
	{"POST", "/api/v1/auth/accounts", "create_member_account", auth.Draft},
	{"POST", "/api/v1/auth/accounts/{user_id}/password", "reset_account_password", auth.Draft},
	{"POST", "/api/v1/auth/accounts/{user_id}/sessions/revoke", "revoke_account_sessions", auth.Draft},
	{"POST", "/api/v1/auth/accounts/{user_id}/status", "set_account_status", auth.Draft},
	{"POST", "/api/v1/auth/login", "login", auth.Read},
	{"POST", "/api/v1/auth/logout", "logout", auth.Read},
	{"GET", "/api/v1/auth/preferences/terminal-email", "get_terminal_email_preference", auth.Read},
	{"PATCH", "/api/v1/auth/preferences/terminal-email", "set_terminal_email_preference", auth.Draft},
	{"GET", "/api/v1/auth/session", "session_state", auth.Read},
	{"GET", "/api/v1/intake-scans", "listIntakeScanRoots", auth.Read},
	{"POST", "/api/v1/intake-scans", "createIntakeScan", auth.Read},
	{"GET", "/api/v1/runs", "listRuns", auth.Read},
	{"GET", "/api/v1/runs/{run_id}", "getRun", auth.Read},
	{"GET", "/api/v1/runs/{run_id}/artifacts", "listRunArtifacts", auth.Read},
	{"GET", "/api/v1/runs/{run_id}/artifacts/{artifact_id}", "getRunArtifact", auth.Read},
	{"GET", "/api/v1/runs/{run_id}/artifacts/{artifact_id}/download", "downloadRunArtifact", auth.Read},
	{"GET", "/api/v1/runs/{run_id}/browser-session", "getRunBrowserSession", auth.Read},
	{"GET", "/api/v1/runs/{run_id}/browser-tracks/{artifact_id}/bytes/{generation}/{file_token}", "readRunBrowserTrackBytes", auth.Read},
	{"HEAD", "/api/v1/runs/{run_id}/browser-tracks/{artifact_id}/bytes/{generation}/{file_token}", "headRunBrowserTrackBytes", auth.Read},
	{"POST", "/api/v1/runs/{run_id}/browser-tracks/{artifact_id}/derivative", "prepareRunBrowserTrack", auth.Read},
	{"GET", "/api/v1/runs/{run_id}/browser-tracks/{artifact_id}/region-summary/{generation}/{revision}", "summarizeRunBrowserTrackRegion", auth.Read},
	{"POST", "/api/v1/runs/{run_id}/cancel", "cancelRun", auth.Execute},
	{"GET", "/api/v1/runs/{run_id}/events", "listRunEvents", auth.Read},
	{"GET", "/api/v1/runs/{run_id}/generations", "listRunGenerations", auth.Read},
	{"GET", "/api/v1/runs/{run_id}/generations/{generation_id}/handoff", "getRunGenerationHandoff", auth.Read},
	{"GET", "/api/v1/runs/{run_id}/logs", "listRunLogs", auth.Read},
	{"POST", "/api/v1/runs/{run_id}/preflight", "triggerPreflight", auth.Execute},
	{"GET", "/api/v1/runs/{run_id}/qc-metrics", "listRunQcMetrics", auth.Read},
	{"POST", "/api/v1/runs/{run_id}/start", "startRun", auth.Execute},
	{"GET", "/api/v1/runs/{run_id}/task-evidence", "getRunTaskEvidence", auth.Read},
	{"GET", "/api/v1/viewer-config", "getViewerConfig", auth.Read},
	{"GET", "/api/v1/workflows/", "listWorkflows", auth.Read},
	{"GET", "/api/v1/workflows/{workflow_id}", "getWorkflow", auth.Read},
	{"GET", "/api/v1/workflows/{workflow_id}/intake-draft", "getIntakeDraft", auth.Read},
	{"PUT", "/api/v1/workflows/{workflow_id}/intake-draft", "putIntakeDraft", auth.Draft},
	{"GET", "/api/v1/workflows/{workflow_id}/reference-profiles", "listCompatibleReferenceProfiles", auth.Read},
	{"POST", "/api/v1/workflows/{workflow_id}/runs", "createRun", auth.Execute},
	{"GET", "/api/v1/workflows/{workflow_id}/schema", "getWorkflowSchema", auth.Read},
	{"POST", "/api/v1/workflows/{workflow_id}/validate", "validateWorkflow", auth.Read},
}

var operatorOperations = []operation{
	{"DELETE", "/api/v1/runs/{run_id}", "deleteRun", auth.Execute},
	{"DELETE", "/api/v1/runs/{run_id}/generations/{generation_id}", "deleteGeneration", auth.Execute},
}
