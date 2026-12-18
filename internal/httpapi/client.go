package httpapi

import (
	"bytes"
	"context"
	"encoding/json"
	jsonv2 "encoding/json/v2"
	"errors"
	"io"
	"net/http"
	"net/url"
	"slices"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

type Client struct {
	origin, token string
	transport     *http.Client
}

// Preserve the public error code and exit status for all callers.
type missingRunBinding struct {
	problem
	issue runBindingIssue
}

func (e missingRunBinding) Unwrap() error { return e.problem }

func NewClient(origin, token string) (*Client, error) {
	u, e := url.Parse(origin)
	if e != nil || u.Host == "" || u.User != nil || origin != u.Scheme+"://"+u.Host || (u.Scheme != "https" && (u.Scheme != "http" || u.Hostname() != "127.0.0.1" && u.Hostname() != "::1")) {
		return nil, errors.New("invalid control origin")
	}
	if !strings.HasPrefix(token, "hw_pat_v1_") {
		return nil, problem{401, "BEARER_REQUIRED"}
	}
	return &Client{origin, token, &http.Client{Timeout: time.Minute, CheckRedirect: func(*http.Request, []*http.Request) error { return http.ErrUseLastResponse }}}, nil
}

// Call expands only registered route templates. IDs and query arguments can
// never change the origin, verb or resource selected by a tool.
func (c *Client) Call(ctx context.Context, id string, params map[string]string, body object, limit int64) (json.RawMessage, error) {
	var route operation
	for _, op := range slices.Concat(operations, operatorOperations) {
		if op.id == id {
			route = op
			break
		}
	}
	if route.path == "" {
		return nil, invalid
	}
	query := url.Values{}
	for k, v := range params {
		key := "{" + k + "}"
		if strings.Contains(route.path, key) {
			if !identifier.MatchString(v) {
				return nil, invalid
			}
			route.path = strings.ReplaceAll(route.path, key, v)
		} else {
			query.Set(k, v)
		}
	}
	if strings.Contains(route.path, "{") {
		return nil, invalid
	}
	var reader io.Reader
	if body != nil {
		raw, e := json.Marshal(body)
		if e != nil || len(raw) > 2<<20 {
			return nil, invalid
		}
		reader = bytes.NewReader(raw)
	}
	target := c.origin + route.path
	if len(query) > 0 {
		target += "?" + query.Encode()
	}
	req, e := http.NewRequestWithContext(ctx, route.method, target, reader)
	if e != nil {
		return nil, invalid
	}
	req.Header.Set("Authorization", "Bearer "+c.token)
	if body != nil {
		req.Header.Set("Content-Type", "application/json")
	}
	res, e := c.transport.Do(req)
	if e != nil {
		return nil, unavailable
	}
	defer func() { _ = res.Body.Close() }()
	raw, e := io.ReadAll(io.LimitReader(res.Body, limit+1))
	oversized := int64(len(raw)) > limit
	if res.StatusCode/100 != 2 {
		// Match public keys exactly so extensions such as "Code" cannot override them.
		type diagnostic struct {
			Code string `json:"code"`
		}
		var errView diagnostic
		if e != nil || oversized || jsonv2.Unmarshal(raw, &errView) != nil || !identifier.MatchString(errView.Code) {
			errView.Code = "REQUEST_REJECTED"
		}
		p := problem{res.StatusCode, errView.Code}
		if (id == "triggerPreflight" || id == "startRun") && p.status == http.StatusConflict && p.code == run.ErrStale.Error() {
			var details struct {
				Issues []diagnostic `json:"issues"`
			}
			if jsonv2.Unmarshal(raw, &details) == nil {
				for _, d := range runBindingIssues {
					if slices.Contains(details.Issues, diagnostic{d.cause.Error()}) {
						return nil, missingRunBinding{p, d}
					}
				}
			}
		}
		return nil, p
	}
	// Paginated tools retry RESPONSE_LIMIT. A failed read is not a size signal.
	if e != nil {
		return nil, unavailable
	}
	if oversized {
		return nil, problem{413, "RESPONSE_LIMIT"}
	}
	if !json.Valid(raw) {
		return nil, unavailable
	}
	return json.RawMessage(raw), nil
}
func ExitCode(e error) int {
	if e == nil {
		return 0
	}
	var p problem
	if !errors.As(e, &p) {
		return 1
	}
	switch p.status {
	case 400, 413, 415, 422:
		return 2
	case 401, 403:
		return 3
	case 409:
		return 4
	case 404, 410, 503:
		return 5
	}
	return 1
}
