// Package auth validates disjoint browser and scoped-token credentials.
// Store implementations must read the current user and session on every request.
package auth

import (
	"context"
	"crypto/hmac"
	"crypto/rand"
	"crypto/sha256"
	"crypto/subtle"
	"encoding/base64"
	"encoding/hex"
	"errors"
	"net/http"
	"strconv"
	"strings"
	"time"
)

type Scope uint8

const (
	Read Scope = 1 << iota
	Draft
	Execute
	all = Read | Draft | Execute
)
const (
	browserPrefix = "hw_sess_v1_"
	tokenPrefix   = "hw_pat_v1_"
	csrfHeader    = "X-CSRF-Token"
)

var ErrUnauthorized = errors.New("invalid or expired credential")
var ErrGone = errors.New("resource deleted")
var ErrForbidden = errors.New("permission denied")

type Record struct {
	SessionID, UserID   string
	TokenHash           [32]byte
	IssuedAt, ExpiresAt time.Time
	Revoked, Disabled   bool
}

// Store joins session and user. ACL checks must bind the authenticated user to
// the requested logical resource. Tokens can only reduce those permissions.
type Store interface {
	Session(context.Context, string) (Record, error)
	Allowed(context.Context, string, string, Scope) (bool, error)
}
type Principal struct {
	UserID, SessionID string
	Bearer            bool
	Scopes            Scope
}
type Credentials struct {
	Value  string
	CSRF   string
	Record Record
}

func random(n int) string {
	data := make([]byte, n)
	_, _ = rand.Read(data)
	return base64.RawURLEncoding.EncodeToString(data)
}
func issue(prefix, user string, scope Scope, now, expiry time.Time) (Credentials, error) {
	if user == "" || !expiry.After(now) || scope == 0 || scope & ^all != 0 {
		return Credentials{}, ErrForbidden
	}
	id := random(16)
	value := prefix + id + "." + strconv.Itoa(int(scope)) + "." + strconv.FormatInt(expiry.Unix(), 10) + "." + random(32)
	c := Credentials{Value: value, Record: Record{SessionID: id, UserID: user, TokenHash: sha256.Sum256([]byte(value)), IssuedAt: now, ExpiresAt: expiry}}
	if prefix == browserPrefix {
		c.CSRF = csrf(value)
	}
	return c, nil
}
func NewSession(user string, now, expiry time.Time) (Credentials, error) {
	return issue(browserPrefix, user, all, now, expiry)
}
func NewToken(user string, scope Scope, now, expiry time.Time) (Credentials, error) {
	return issue(tokenPrefix, user, scope, now, expiry)
}
func csrf(value string) string {
	mac := hmac.New(sha256.New, []byte(value))
	mac.Write([]byte("helixweave/browser-csrf/v1"))
	return hex.EncodeToString(mac.Sum(nil))
}

type Validator struct {
	Store         Store
	SecureCookies bool
}

func (v Validator) cookieName() string {
	if v.SecureCookies {
		return "__Host-helixweave_session"
	}
	return "helixweave_session"
}
func (v Validator) Cookies(c Credentials) []*http.Cookie {
	return []*http.Cookie{
		{Name: v.cookieName(), Value: c.Value, Path: "/", Expires: c.Record.ExpiresAt, Secure: v.SecureCookies, HttpOnly: true, SameSite: http.SameSiteStrictMode},
		{Name: "helixweave_csrf", Value: c.CSRF, Path: "/", Expires: c.Record.ExpiresAt, Secure: v.SecureCookies, SameSite: http.SameSiteStrictMode},
	}
}

func (v Validator) Authenticate(r *http.Request, need Scope, now time.Time) (Principal, error) {
	if need == 0 || need & ^all != 0 || v.Store == nil {
		return Principal{}, ErrForbidden
	}
	fields, hasHeader := r.Header[http.CanonicalHeaderKey("Authorization")]
	prefix := browserPrefix
	var value string
	if hasHeader {
		if len(fields) != 1 {
			return Principal{}, ErrUnauthorized
		}
		scheme, token, ok := strings.Cut(fields[0], " ")
		if !ok || !strings.EqualFold(scheme, "Bearer") {
			return Principal{}, ErrUnauthorized
		}
		prefix = tokenPrefix
		value = token
	} else {
		cookies := r.CookiesNamed(v.cookieName())
		if len(cookies) != 1 {
			return Principal{}, ErrUnauthorized
		}
		value = cookies[0].Value
	}
	payload, ok := strings.CutPrefix(value, prefix)
	if !ok || len(payload) > 200 {
		return Principal{}, ErrUnauthorized
	}
	parts := strings.Split(payload, ".")
	if len(parts) != 4 {
		return Principal{}, ErrUnauthorized
	}
	id, err := base64.RawURLEncoding.Strict().DecodeString(parts[0])
	if err != nil || len(id) != 16 {
		return Principal{}, ErrUnauthorized
	}
	scope, e := strconv.ParseUint(parts[1], 10, 8)
	expiry, err := strconv.ParseInt(parts[2], 10, 64)
	if e != nil || err != nil || scope == 0 || Scope(scope) & ^all != 0 || now.Unix() >= expiry {
		return Principal{}, ErrUnauthorized
	}
	record, err := v.Store.Session(r.Context(), parts[0])
	if err != nil {
		return Principal{}, ErrUnauthorized
	}
	hash := sha256.Sum256([]byte(value))
	if record.UserID == "" || record.SessionID != parts[0] || subtle.ConstantTimeCompare(hash[:], record.TokenHash[:]) != 1 || record.Disabled || record.Revoked || now.Before(record.IssuedAt) || !now.Before(record.ExpiresAt) {
		return Principal{}, ErrUnauthorized
	}
	if !hasHeader && r.Method != http.MethodGet && r.Method != http.MethodHead && r.Method != http.MethodOptions {
		tokens := r.Header.Values(csrfHeader)
		if len(tokens) != 1 || !hmac.Equal([]byte(tokens[0]), []byte(csrf(value))) {
			return Principal{}, ErrForbidden
		}
	}
	if Scope(scope)&need != need {
		return Principal{}, ErrForbidden
	}
	return Principal{record.UserID, record.SessionID, hasHeader, Scope(scope)}, nil
}
func (v Validator) Authorize(r *http.Request, resource string, need Scope, now time.Time) (Principal, error) {
	p, e := v.Authenticate(r, need, now)
	if e != nil {
		return p, e
	}
	if resource == "" {
		return Principal{}, ErrForbidden
	}
	allowed, e := v.Store.Allowed(r.Context(), p.UserID, resource, need)
	if errors.Is(e, ErrGone) {
		return Principal{}, ErrGone
	}
	if e != nil || !allowed {
		return Principal{}, ErrForbidden
	}
	return p, nil
}
