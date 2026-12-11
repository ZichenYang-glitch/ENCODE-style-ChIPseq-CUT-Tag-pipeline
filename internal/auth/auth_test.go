package auth

import (
	"context"
	"errors"
	"net/http"
	"net/http/httptest"
	"strings"
	"testing"
	"time"
)

type memory struct{ sessions map[string]Record }

func (m memory) Session(_ context.Context, id string) (Record, error) {
	r, ok := m.sessions[id]
	if !ok {
		return r, ErrUnauthorized
	}
	return r, nil
}
func (m memory) Allowed(_ context.Context, user, resource string, _ Scope) (bool, error) {
	return resource == "run1" && user == "owner", nil
}
func TestDualTrack(t *testing.T) {
	now := time.Now()
	sess, err := NewSession("owner", now, now.Add(time.Hour))
	if err != nil {
		t.Fatal(err)
	}
	token, err := NewToken("owner", Read, now, now.Add(time.Hour))
	if err != nil {
		t.Fatal(err)
	}
	db := memory{map[string]Record{sess.Record.SessionID: sess.Record, token.Record.SessionID: token.Record}}
	v := Validator{db, true}
	for _, c := range []struct {
		label, method, cookie, bearer, csrf string
		scope                               Scope
		result                              error
	}{
		{"session", "POST", sess.Value, "", sess.CSRF, Draft, nil},
		{"missing CSRF", "POST", sess.Value, "", "", Draft, ErrForbidden},
		{"scope", "POST", sess.Value, token.Value, sess.CSRF, Draft, ErrForbidden},
		{"bearer wins", "GET", "invalid", token.Value, "", Read, nil},
		{"cookie as bearer", "GET", sess.Value, sess.Value, "", Read, ErrUnauthorized},
		{"bearer as cookie", "GET", token.Value, "", "", Read, ErrUnauthorized},
		{"altered bearer", "GET", sess.Value, token.Value + "x", "", Read, ErrUnauthorized},
	} {
		t.Run(c.label, func(t *testing.T) {
			r := httptest.NewRequest(c.method, "/", nil)
			r.AddCookie(&http.Cookie{Name: v.cookieName(), Value: c.cookie})
			if c.bearer != "" {
				r.Header.Set("Authorization", "Bearer "+c.bearer)
			}
			if c.csrf != "" {
				r.Header.Set(csrfHeader, c.csrf)
			}
			p, e := v.Authorize(r, "run1", c.scope, now)
			if !errors.Is(e, c.result) {
				t.Fatal(p, e)
			}
		})
	}
	r := httptest.NewRequest("GET", "/", nil)
	r.Header.Set("Authorization", "Bearer "+token.Value)
	if _, err = v.Authorize(r, "another", Read, now); !errors.Is(err, ErrForbidden) {
		t.Fatal(err)
	}
	if _, err = v.Authorize(r, "run1", Read, now.Add(time.Hour)); !errors.Is(err, ErrUnauthorized) {
		t.Fatal(err)
	}
	rec := token.Record
	rec.Disabled = true
	db.sessions[rec.SessionID] = rec
	if _, err = v.Authorize(r, "run1", Read, now); !errors.Is(err, ErrUnauthorized) {
		t.Fatal(err)
	}
	cookies := v.Cookies(sess)
	if !cookies[0].Secure || !cookies[0].HttpOnly {
		t.Fatal("unsafe session cookie")
	}
}
func TestRedaction(t *testing.T) {
	s := NewRedactor([]string{"/data/root"}, []string{"secret value"}).Text("HOME=/home/user secret value /data/root/sensitive\nAuthorization: Bearer hidden\nTOKEN='unguessable value'\nhw_sess_v1_example")
	for _, leak := range []string{"/home", "secret value", "/data/root", "hidden", "unguessable", "hw_sess"} {
		if strings.Contains(s, leak) {
			t.Fatal("sensitive value survived")
		}
	}
}
