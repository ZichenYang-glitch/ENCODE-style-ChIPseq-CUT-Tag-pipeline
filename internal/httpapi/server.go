// Package httpapi serves the same authenticated control-plane operations to the
// workbench and scoped HTTP clients.
package httpapi

import (
	"context"
	"database/sql"
	"encoding/json"
	"errors"
	"io"
	"io/fs"
	"mime"
	"net/http"
	"net/url"
	"regexp"
	"slices"
	"strings"
	"sync/atomic"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/track"
)

type Store interface {
	Identity(context.Context, run.Principal) (map[string]any, error)
	SetupRequired(context.Context) (bool, error)
	auth.Store
	Login(context.Context, string, string) (auth.Credentials, error)
	Logout(context.Context, run.Principal) error
	Accounts(context.Context, run.Principal, string, string, string, string, bool) (map[string]any, error)
	TerminalEmail(context.Context, run.Principal, *bool) (bool, error)
	run.Store
	run.Inputs
	run.DraftStore
	DraftSummaries(context.Context, run.Principal, []string) (map[string]map[string]any, error)
	Page(context.Context, run.Principal, string, string, int64, int) (map[string]any, error)
	Attempt(context.Context, run.Principal, string, string) (run.Attempt, error)
	PinGeneration(context.Context, run.Principal, run.Pin) error
	Pruned(context.Context, run.Principal, string, string, string, ...run.Artifact) (map[string]string, error)
	ReaderHolder() string
	ReleasePin(context.Context, string, string) error
}
type Config struct {
	Environment Environment
	pack.InputSources
	Executor   *run.Executor
	Cleanup    func(context.Context, *run.Principal, run.Cleanup) error
	Origin     string
	Static     fs.FS
	Store      Store
	Workflow   *pack.AST
	active     []activePack
	readOnly   []catalogEntry
	Hooks      hook.Site
	Runs       run.Service
	Bundle     func(string) (*bundle.Store, error)
	TrackCache *track.Cache
	Slot       *Relay

	// DraftWorkflow resolves saved IDs that predate the current Pack lock.
	DraftWorkflow func(ctx context.Context, owner, draftID string) (string, error)
}
type object = map[string]any
type problem struct {
	status int
	code   string
}

func (p problem) Error() string { return p.code }

var invalid = problem{422, "INVALID_REQUEST"}
var unavailable = problem{503, "SERVICE_UNAVAILABLE"}
var identifier = regexp.MustCompile(`^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$`)

type server struct {
	Config
	auth     auth.Validator
	contract string
	logins   chan struct{}
}

// Handler pins a single immutable view for each request. Refreshing the
// catalog leaves routing, login limits, the store and the executor intact.
type Handler struct {
	http.Handler
	current atomic.Pointer[server]
}

func (h *Handler) ReplaceReadOnly(c Config) error {
	next := *h.current.Load()
	if c.Workflow != next.Workflow {
		return invalid
	}
	for _, entry := range c.readOnly {
		if next.activePack(entry.id) != nil {
			return invalid
		}
	}
	next.readOnly = c.readOnly
	h.current.Store(&next)
	return nil
}

func New(c Config) (*Handler, error) {
	u, e := url.Parse(c.Origin)
	if e != nil || u.Host == "" || u.User != nil || c.Origin != u.Scheme+"://"+u.Host || (u.Scheme != "https" && u.Scheme != "http") || c.Store == nil ||
		c.Workflow == nil || c.activePack(c.Workflow.ID()) != nil || c.readOnlyPack(c.Workflow.ID()) != nil {
		return nil, errors.New("invalid control configuration")
	}
	contract, e := workflowContract(c.Workflow)
	if e != nil {
		return nil, e
	}
	h := &Handler{}
	h.current.Store(&server{c, auth.Validator{Store: c.Store, SecureCookies: u.Scheme == "https"}, contract, make(chan struct{}, 4)})
	mux := http.NewServeMux()
	for _, op := range slices.Concat(operations, operatorOperations) {
		if op.id == "runAgentSlot" && c.Slot == nil {
			continue
		}
		pattern := op.method + " " + op.path
		if strings.HasSuffix(pattern, "/") {
			pattern += "{$}"
		}
		mux.HandleFunc(pattern, func(w http.ResponseWriter, r *http.Request) { h.current.Load().handle(w, r, op) })
	}
	mux.HandleFunc("/api/", http.NotFound)
	static := c.Static
	mux.HandleFunc("/", func(w http.ResponseWriter, r *http.Request) {
		name := strings.TrimPrefix(r.URL.Path, "/")
		if (r.Method != "GET" && r.Method != "HEAD") || static == nil || (name != "" && !fs.ValidPath(name)) {
			http.NotFound(w, r)
			return
		}
		info, e := fs.Stat(static, name)
		if e != nil || info.IsDir() {
			if name != "" && !strings.Contains(r.Header.Get("Accept"), "text/html") {
				http.NotFound(w, r)
				return
			}
			name = "index.html"
		}
		http.ServeFileFS(w, r, static, name)
	})
	h.Handler = sameOriginHandler(u.Host, mux)
	return h, nil
}

func sameOriginHandler(host string, mux http.Handler) http.Handler {
	return http.HandlerFunc(func(w http.ResponseWriter, r *http.Request) {
		w.Header().Set("X-Content-Type-Options", "nosniff")
		w.Header().Set("Content-Security-Policy", "default-src 'self'; script-src 'self'; style-src 'self' 'unsafe-inline'; connect-src 'self'; object-src 'none'; frame-ancestors 'none'; base-uri 'none'")
		if r.Host != host {
			reject(w, auth.ErrForbidden)
			return
		}
		mux.ServeHTTP(&apiResponse{ResponseWriter: w}, r)
	})
}
func incoming(w http.ResponseWriter, r *http.Request, max int64) (object, error) {
	mt, _, _ := mime.ParseMediaType(r.Header.Get("Content-Type"))
	if mt != "application/json" {
		return nil, problem{415, "JSON_REQUIRED"}
	}
	raw, e := io.ReadAll(http.MaxBytesReader(w, r.Body, max))
	if e != nil {
		return nil, problem{413, "BODY_TOO_LARGE"}
	}
	return parseObject(raw)
}
func parseObject(raw []byte) (object, error) {
	v, e := pack.JSON(raw)
	m, ok := v.(object)
	if e != nil || !ok {
		return nil, invalid
	}
	return m, nil
}
func (s *server) handle(w http.ResponseWriter, r *http.Request, op operation) {
	w.Header().Set("Cache-Control", "no-store")
	// ServeMux automatically matches GET for HEAD. Only the contracted HEAD is public.
	if r.Method != op.method {
		w.WriteHeader(405)
		return
	}
	for _, name := range []string{"run_id", "workflow_id", "generation", "generation_id", "artifact_id", "slot_id", "user_id", "file_token", "revision"} {
		if id := r.PathValue(name); id != "" && !identifier.MatchString(id) {
			reject(w, invalid)
			return
		}
	}
	var body object
	var e error
	write := op.method != "GET" && op.method != "HEAD"
	if write && r.ContentLength != 0 {
		max := int64(2 << 20)
		if op.id == "login" {
			max = 4096
		}
		if op.id == "runAgentSlot" {
			max = 256 << 10
		}
		body, e = incoming(w, r, max)
		if e != nil {
			reject(w, e)
			return
		}
	}
	if op.id == "validateWorkflow" {
		switch body["mode"] {
		case "shadow":
		case "issue_snapshot":
			op.scope = auth.Draft
		default:
			reject(w, problem{422, "INVALID_VALIDATION_MODE"})
			return
		}
	}
	browser := len(r.Header.Values("Authorization")) == 0
	if write && browser && (len(r.Header.Values("Origin")) != 1 || r.Header.Get("Origin") != s.Origin) {
		reject(w, auth.ErrForbidden)
		return
	}
	if op.id == "login" {
		if !browser {
			reject(w, auth.ErrForbidden)
			return
		}
		if !exact(body, "username", "password") || str(body["username"]) == "" || str(body["password"]) == "" {
			reject(w, invalid)
			return
		}
		select {
		case s.logins <- struct{}{}:
			defer func() { <-s.logins }()
		default:
			reject(w, problem{429, "LOGIN_BUSY"})
			return
		}
		c, e := s.Store.Login(r.Context(), str(body["username"]), str(body["password"]))
		if e != nil {
			reject(w, e)
			return
		}
		who, e := s.Store.Identity(r.Context(), run.Principal{User: c.Record.UserID, Session: c.Record.SessionID})
		if e != nil {
			reject(w, e)
			return
		}
		for _, cookie := range s.auth.Cookies(c) {
			http.SetCookie(w, cookie)
		}
		send(w, 200, object{"ok": true, "principal": who, "issues": []any{}})
		return
	}
	id := r.PathValue("run_id")
	var p auth.Principal
	if id == "" || op.method == "DELETE" {
		p, e = s.auth.Authenticate(r, op.scope, time.Now())
	} else {
		p, e = s.auth.Authorize(r, id, op.scope, time.Now())
	}
	if op.id == "session_state" && browser && errors.Is(e, auth.ErrUnauthorized) {
		empty, e := s.Store.SetupRequired(r.Context())
		if e != nil {
			reject(w, e)
			return
		}
		send(w, 200, object{"ok": true, "setup_required": empty, "authenticated": false, "peri_enabled": false, "principal": nil, "issues": []any{}})
		return
	}
	if e != nil {
		reject(w, e)
		return
	}
	if op.id == "runAgentSlot" && p.Bearer {
		reject(w, auth.ErrForbidden)
		return
	}
	data, e := s.dispatch(w, r, op.id, p, body)
	if e != nil {
		reject(w, e)
		return
	}
	if data != nil {
		send(w, 200, data)
	}
}

// Normalize errors emitted by ServeMux, ServeContent and the track reader.
type apiResponse struct {
	http.ResponseWriter
	rejected bool
}

func (w *apiResponse) Unwrap() http.ResponseWriter { return w.ResponseWriter }
func (w *apiResponse) WriteHeader(status int) {
	if status >= 400 && w.Header().Get("Content-Type") != "application/json" {
		w.rejected = true
		w.Header().Del("Content-Length")
		reject(w.ResponseWriter, problem{status, strings.ToUpper(strings.ReplaceAll(http.StatusText(status), " ", "_"))})
		return
	}
	w.ResponseWriter.WriteHeader(status)
}
func (w *apiResponse) Write(b []byte) (int, error) {
	if w.rejected {
		return len(b), nil
	}
	return w.ResponseWriter.Write(b)
}

func send(w http.ResponseWriter, status int, v any) {
	w.Header().Set("Content-Type", "application/json")
	w.WriteHeader(status)
	_ = json.NewEncoder(w).Encode(v)
}
func reject(w http.ResponseWriter, e error) {
	p := problem{500, "INTERNAL_ERROR"}
	var gone *bundle.ErrArtifactGone
	switch {
	case errors.As(e, &p):
	case errors.Is(e, auth.ErrPassword):
		p = problem{422, "INVALID_PASSWORD"}
	case errors.Is(e, auth.ErrUnauthorized):
		p = problem{401, "UNAUTHORIZED"}
	case errors.Is(e, auth.ErrForbidden), errors.Is(e, run.ErrDenied), errors.Is(e, fs.ErrPermission):
		p = problem{403, "SCOPE_INSUFFICIENT"}
	case errors.Is(e, auth.ErrGone):
		p = problem{410, "RUN_DELETED"}
	case errors.Is(e, run.ErrSelection):
		p = problem{422, "ARTIFACT_SELECTION_UNSUPPORTED"}
	case errors.As(e, &gone):
		p = problem{410, gone.Code}
	case errors.Is(e, run.ErrGone):
		p = problem{410, run.ErrGone.Error()}
	case errors.Is(e, run.ErrPruned):
		p = problem{410, run.ErrPruned.Error()}
	case errors.Is(e, sql.ErrNoRows), errors.Is(e, fs.ErrNotExist):
		p = problem{404, "NOT_FOUND"}
	}
	for _, kind := range []error{run.ErrPublish, run.ErrKey, run.ErrStale, run.ErrConflict, run.ErrPinned, run.ErrPruning} {
		if errors.Is(e, kind) {
			p = problem{409, kind.Error()}
			break
		}
	}
	// Keep the original public conflict and first issue for older clients.
	var detail object
	for _, d := range runBindingIssues {
		if errors.Is(e, d.cause) {
			p = problem{409, run.ErrStale.Error()}
			detail = d.public()
			break
		}
	}
	issues := []object{{"code": p.code, "message": p.code, "severity": "error"}}
	if detail != nil {
		issues = append(issues, detail)
	}
	send(w, p.status, object{"ok": false, "code": p.code, "issues": issues})
}

type runBindingIssue struct {
	cause   error
	message string
}

// The CLI uses the same allowlist and never echoes remote diagnostic text.
var runBindingIssues = []runBindingIssue{
	{run.ErrPackUnavailable, "Ask the site administrator to restore the original workflow version, then retry."},
	{run.ErrReferenceUnavailable, "Ask the site administrator to restore this run's original reference binding, then retry."},
}

func (d runBindingIssue) public() object {
	return object{"code": d.cause.Error(), "message": d.message, "severity": "error"}
}

func principal(p auth.Principal) run.Principal {
	return run.Principal{User: p.UserID, Session: p.SessionID, Scopes: uint8(p.Scopes)}
}
func str(v any) string { s, _ := v.(string); return s }
func revision(v any) int64 {
	n, _ := v.(json.Number)
	i, e := n.Int64()
	if e != nil {
		return -1
	}
	return i
}
func exact(m object, keys ...string) bool {
	if len(m) != len(keys) {
		return false
	}
	for _, k := range keys {
		if _, ok := m[k]; !ok {
			return false
		}
	}
	return true
}
