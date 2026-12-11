package sqlite

import (
	"context"
	"crypto/rand"
	"database/sql"
	"encoding/hex"
	"errors"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

func audit(ctx context.Context, q *Queries, actor, kind, detail string, payload any) error {
	_, e := q.db.ExecContext(ctx, "INSERT INTO security_audit_events(event_key,actor_id,kind,detail_code,lifecycle_payload,occurred_at) VALUES(?,?,?,?,?,?)", rand.Text(), actor, kind, detail, payload, stamp(time.Now()))
	return e
}
func (s *Store) Login(ctx context.Context, name, password string) (c auth.Credentials, err error) {
	var id, hash string
	e := s.reader.QueryRowContext(ctx, "SELECT user_id,password_hash FROM users WHERE login_name=?", name).Scan(&id, &hash)
	if e != nil && !errors.Is(e, sql.ErrNoRows) {
		return c, e
	}
	if !auth.VerifyPassword(hash, password) {
		return c, auth.ErrUnauthorized
	}
	err = s.write(ctx, func(q *Queries) error {
		var live bool
		if e := q.db.QueryRowContext(ctx, "SELECT EXISTS(SELECT 1 FROM users WHERE user_id=? AND password_hash=? AND disabled_at IS NULL)", id, hash).Scan(&live); e != nil {
			return e
		}
		if !live {
			return auth.ErrUnauthorized
		}
		now := time.Now()
		c, e = auth.NewSession(id, now, now.Add(12*time.Hour))
		if e != nil {
			return e
		}
		r := c.Record
		if _, e = q.db.ExecContext(ctx, "INSERT INTO auth_sessions(session_id,user_id,token_hash,issued_at,expires_at) VALUES(?,?,?,?,?)", r.SessionID, id, hex.EncodeToString(r.TokenHash[:]), stamp(now), stamp(r.ExpiresAt)); e != nil {
			return e
		}
		return audit(ctx, q, id, "authentication", "login", nil)
	})
	return
}
func (s *Store) Logout(ctx context.Context, p run.Principal) error {
	return s.write(ctx, func(q *Queries) error {
		if e := authorize(ctx, q, p, "", run.Read); e != nil {
			return e
		}
		if _, e := q.db.ExecContext(ctx, "UPDATE auth_sessions SET revoked_at=? WHERE session_id=?", stamp(time.Now()), p.Session); e != nil {
			return e
		}
		return audit(ctx, q, p.User, "authentication", "logout", nil)
	})
}

// projection reads only the columns explicitly selected by the caller.
func projection(ctx context.Context, q *Queries, query string, args ...any) ([]map[string]any, error) {
	rows, e := q.db.QueryContext(ctx, query, args...)
	if e != nil {
		return nil, e
	}
	defer func() { _ = rows.Close() }()
	cols, e := rows.Columns()
	if e != nil {
		return nil, e
	}
	out := []map[string]any{}
	for rows.Next() {
		vals := make([]any, len(cols))
		ptr := make([]any, len(cols))
		for i := range vals {
			ptr[i] = &vals[i]
		}
		if e := rows.Scan(ptr...); e != nil {
			return nil, e
		}
		item := map[string]any{}
		for i, col := range cols {
			item[col] = vals[i]
		}
		out = append(out, item)
	}
	return out, rows.Err()
}

const accountView = "SELECT user_id,login_name AS username,role,CASE WHEN disabled_at IS NULL THEN 'enabled' ELSE 'disabled' END AS status FROM users"

func (s *Store) Accounts(ctx context.Context, p run.Principal, op, target, name, password string, enabled bool) (out map[string]any, err error) {
	scope := run.Draft
	if op == "list_accounts" {
		scope = run.Read
	}
	// Check privilege before doing an expensive password derivation; check again at commit.
	admin := func(q *Queries) error {
		if e := authorize(ctx, q, p, "", scope); e != nil {
			return e
		}
		var role string
		if e := q.db.QueryRowContext(ctx, "SELECT role FROM users WHERE user_id=?", p.User).Scan(&role); e != nil {
			return e
		}
		if role != "admin" {
			return run.ErrDenied
		}
		return nil
	}
	var hash string
	if op == "create_member_account" || op == "reset_account_password" {
		if err = admin(New(s.reader)); err != nil {
			return
		}
		hash, err = auth.HashPassword(password)
		if err != nil {
			return
		}
	}
	err = s.write(ctx, func(q *Queries) error {
		if e := admin(q); e != nil {
			return e
		}
		out = map[string]any{"ok": true, "issues": []any{}}
		now := stamp(time.Now())
		switch op {
		case "list_accounts":
			items, e := projection(ctx, q, accountView+" ORDER BY login_name")
			out["accounts"] = items
			return e
		case "create_member_account":
			target = rand.Text()
			res, e := q.db.ExecContext(ctx, "INSERT INTO users(user_id,login_name,password_hash,role) VALUES(?,?,?,'member') ON CONFLICT(login_name) DO NOTHING", target, name, hash)
			if e != nil {
				return e
			}
			if e = one(res.RowsAffected()); e != nil {
				return e
			}
		case "reset_account_password":
			if _, e := q.db.ExecContext(ctx, "UPDATE users SET password_hash=? WHERE user_id=?", hash, target); e != nil {
				return e
			}
		case "set_account_status":
			var at any
			if !enabled {
				at = now
			}
			if _, e := q.db.ExecContext(ctx, "UPDATE users SET disabled_at=? WHERE user_id=?", at, target); e != nil {
				return e
			}
		case "revoke_account_sessions":
		default:
			return run.ErrDenied
		}
		accounts, e := projection(ctx, q, accountView+" WHERE user_id=?", target)
		if e != nil {
			return e
		}
		if len(accounts) != 1 {
			return sql.ErrNoRows
		}
		out["account"] = accounts[0]
		if op == "reset_account_password" || op == "set_account_status" && !enabled || op == "revoke_account_sessions" {
			res, e := q.db.ExecContext(ctx, "UPDATE auth_sessions SET revoked_at=? WHERE user_id=? AND revoked_at IS NULL AND expires_at>?", now, target, now)
			if e != nil {
				return e
			}
			out["revoked_count"], e = res.RowsAffected()
			if e != nil {
				return e
			}
		}
		return audit(ctx, q, p.User, "account", op, target)
	})
	return
}
func (s *Store) TerminalEmail(ctx context.Context, p run.Principal, set *bool) (enabled bool, err error) {
	err = s.write(ctx, func(q *Queries) error {
		scope := run.Read
		if set != nil {
			scope = run.Draft
		}
		if e := authorize(ctx, q, p, "", scope); e != nil {
			return e
		}
		if set != nil {
			enabled = *set
			return audit(ctx, q, p.User, "user_preference", "terminal_email", enabled)
		}
		e := q.db.QueryRowContext(ctx, "SELECT lifecycle_payload FROM security_audit_events WHERE actor_id=? AND kind='user_preference' AND detail_code='terminal_email' ORDER BY seq DESC LIMIT 1", p.User).Scan(&enabled)
		if errors.Is(e, sql.ErrNoRows) {
			return nil
		}
		return e
	})
	return
}

// Bootstrap is an offline operator operation, serialized with every other user mutation.
func (s *Store) Bootstrap(ctx context.Context, name, password string) error {
	hash, e := auth.HashPassword(password)
	if e != nil {
		return e
	}
	return s.write(ctx, func(q *Queries) error {
		id := rand.Text()
		r, e := q.db.ExecContext(ctx, "INSERT INTO users(user_id,login_name,password_hash,role) SELECT ?,?,?,'admin' WHERE NOT EXISTS(SELECT 1 FROM users)", id, name, hash)
		if e != nil {
			return e
		}
		if e = one(r.RowsAffected()); e != nil {
			return e
		}
		return audit(ctx, q, id, "account", "bootstrap", nil)
	})
}
func (s *Store) IssueToken(ctx context.Context, name string, scope auth.Scope) (string, error) {
	var id string
	if e := s.reader.QueryRowContext(ctx, "SELECT user_id FROM users WHERE login_name=? AND disabled_at IS NULL", name).Scan(&id); e != nil {
		return "", e
	}
	now := time.Now()
	c, e := auth.NewToken(id, scope, now, now.Add(24*time.Hour))
	if e != nil {
		return "", e
	}
	if e = s.PutSession(ctx, c.Record); e != nil {
		return "", e
	}
	return c.Value, nil
}

func (s *Store) Identity(ctx context.Context, p run.Principal) (out map[string]any, err error) {
	err = s.write(ctx, func(q *Queries) error {
		if e := authorize(ctx, q, p, "", 0); e != nil {
			return e
		}
		rows, e := projection(ctx, q, accountView+" WHERE user_id=?", p.User)
		if e != nil {
			return e
		}
		if len(rows) != 1 {
			return auth.ErrUnauthorized
		}
		out = rows[0]
		return nil
	})
	return
}
func (s *Store) SetupRequired(ctx context.Context) (empty bool, err error) {
	err = s.reader.QueryRowContext(ctx, "SELECT NOT EXISTS(SELECT 1 FROM users)").Scan(&empty)
	return
}
