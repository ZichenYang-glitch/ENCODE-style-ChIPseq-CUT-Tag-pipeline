package httpapi

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"mime"
	"net"
	"net/http"
	"net/url"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
)

// Relay is operator-configured. Only the slot's same-origin path is public.
type Relay struct {
	id       string
	upstream string
	client   *http.Client
}

func NewRelay(id, endpoint string) (*Relay, error) {
	u, e := url.Parse(endpoint)
	if e != nil || !identifier.MatchString(id) || u.Scheme != "http" || (u.Hostname() != "127.0.0.1" && u.Hostname() != "::1") || u.Port() == "" || u.User != nil || u.Fragment != "" || u.RawQuery != "" {
		return nil, errors.New("invalid loopback sidecar")
	}
	transport := &http.Transport{DialContext: (&net.Dialer{Timeout: 3 * time.Second}).DialContext, ResponseHeaderTimeout: 10 * time.Second, DisableKeepAlives: true}
	return &Relay{id, endpoint, &http.Client{Transport: transport, CheckRedirect: func(*http.Request, []*http.Request) error { return http.ErrUseLastResponse }}}, nil
}
func (a Relay) descriptor() object {
	return object{"slot_id": a.id, "display_name": a.id, "protocol": "ag-ui-v1", "transport": "same_origin_relay", "endpoint_url": "/api/v1/agent-slots/" + a.id + "/runs", "capabilities": object{"intake_patch": true, "evidence_explain": true, "handoff_guide": true}}
}
func (s *server) relay(w http.ResponseWriter, r *http.Request, p auth.Principal, input object) error {
	a := s.Slot
	if a == nil || a.id != r.PathValue("slot_id") {
		return problem{404, "NOT_FOUND"}
	}
	// Every context grant names the protected resource. Do not let a client
	// turn the sidecar into an ambient cross-run reader.
	grants, ok := input["context"].([]any)
	if !ok || len(grants) > 16 {
		return invalid
	}
	for _, v := range grants {
		grant, _ := v.(object)
		resource, e := parseObject([]byte(str(grant["value"])))
		if e != nil {
			return invalid
		}
		switch str(grant["description"]) {
		case "evidence", "bundle":
			id := str(resource["run_id"])
			if !identifier.MatchString(id) {
				return invalid
			}
			allowed, e := s.Store.Allowed(r.Context(), p.UserID, id, auth.Read)
			if e != nil || !allowed {
				return auth.ErrForbidden
			}
		case "draft":
			target, e := s.forDraft(r.Context(), p.UserID, str(resource["draft_id"]))
			if e != nil {
				return e
			}
			if target == nil {
				return auth.ErrForbidden
			}
			d, e := target.draft(r.Context(), principal(p), uint8(auth.Read))
			if e != nil {
				return e
			}
			if d.RequiresPackConfirmation || str(resource["draft_id"]) != d.ID || revision(resource["revision"]) != d.Revision || str(resource["contract_sha256"]) != d.Contract {
				return auth.ErrForbidden
			}
		default:
			return invalid
		}
	}
	raw, e := json.Marshal(input)
	if e != nil {
		return invalid
	}
	ctx, cancel := context.WithTimeout(r.Context(), 5*time.Minute)
	defer cancel()
	req, e := http.NewRequestWithContext(ctx, "POST", a.upstream, bytes.NewReader(raw))
	if e != nil {
		return e
	}
	req.Header.Set("Content-Type", "application/json")
	req.Header.Set("Accept", "text/event-stream")
	res, e := a.client.Do(req)
	if e != nil {
		return problem{502, "SIDECAR_UNAVAILABLE"}
	}
	defer func() { _ = res.Body.Close() }()
	mt, _, _ := mime.ParseMediaType(res.Header.Get("Content-Type"))
	if res.StatusCode != 200 || mt != "text/event-stream" {
		return problem{502, "INVALID_SIDECAR_RESPONSE"}
	}
	w.Header().Set("Content-Type", "text/event-stream")
	w.Header().Set("Cache-Control", "no-store")
	rc := http.NewResponseController(w)
	w.WriteHeader(200)
	if rc.Flush() != nil {
		return nil
	}
	timer := time.AfterFunc(30*time.Second, cancel)
	defer timer.Stop()
	buf := make([]byte, 16<<10)
	for {
		n, e := res.Body.Read(buf)
		if n > 0 {
			timer.Reset(30 * time.Second)
			_ = rc.SetWriteDeadline(time.Now().Add(30 * time.Second))
			if _, err := w.Write(buf[:n]); err != nil {
				return nil
			}
			if rc.Flush() != nil {
				return nil
			}
		}
		if e != nil {
			return nil
		}
	}
}
