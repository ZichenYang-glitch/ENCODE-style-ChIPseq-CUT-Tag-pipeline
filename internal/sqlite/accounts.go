package sqlite

import (
	"context"
	"crypto/rand"
	"database/sql"
	"encoding/json"
	"errors"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

func audit(ctx context.Context, q *Queries, actor, kind, detail string, payload any) error {
	_, e := q.db.ExecContext(ctx, "INSERT INTO security_audit_events(event_key,actor_id,kind,detail_code,lifecycle_payload,occurred_at) VALUES(?,?,?,?,?,?)", rand.Text(), str(actor), kind, detail, payload, stamp(time.Now()))
	return e
}
func (s *Store) Login(ctx context.Context, name, password string) (c auth.Credentials, err error) {
	var id, hash, role string
	e := s.reader.QueryRowContext(ctx, "SELECT user_id,password_hash,role FROM users WHERE login_name=?", name).Scan(&id, &hash, &role)
	if e != nil && !errors.Is(e, sql.ErrNoRows) {
		return c, e
	}
	if !auth.VerifyPassword(hash, password) {
		return c, auth.ErrUnauthorized
	}
	err = s.write(ctx, func(q *Queries) error {
		var live bool
		if e := q.db.QueryRowContext(ctx, "SELECT EXISTS(SELECT 1 FROM users WHERE user_id=? AND password_hash=? AND role=? AND disabled_at IS NULL)", id, hash, role).Scan(&live); e != nil {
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
		if e = putSession(ctx, q, c.Record); e != nil {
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
			if col == "disabled" {
				item[col] = vals[i] == int64(1)
			} else {
				item[col] = vals[i]
			}
		}
		out = append(out, item)
	}
	return out, rows.Err()
}

const accountView = "SELECT user_id,login_name AS username,role,disabled_at IS NOT NULL AS disabled,CASE WHEN disabled_at IS NULL THEN 'enabled' ELSE 'disabled' END AS status FROM users"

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
		if e := requireAdmin(ctx, q, p.User); e != nil {
			return e
		}
		if op == "list_accounts" || op == "create_member_account" {
			return nil
		}
		var role string
		if e := q.db.QueryRowContext(ctx, "SELECT role FROM users WHERE user_id=?", target).Scan(&role); e != nil {
			return e
		}
		if role != "member" {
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
		if op == "create_member_account" {
			out["accounts"], e = projection(ctx, q, accountView+" ORDER BY login_name")
			if e != nil {
				return e
			}
		}
		if op == "reset_account_password" || op == "set_account_status" && !enabled || op == "revoke_account_sessions" {
			out["revoked_count"], e = revokeSessions(ctx, q, target, now)
			if e != nil {
				return e
			}
		}
		return audit(ctx, q, p.User, "account", op, target)
	})
	return
}

func revokeSessions(ctx context.Context, q *Queries, target, now string) (int64, error) {
	res, err := q.db.ExecContext(ctx, "UPDATE auth_sessions SET revoked_at=? WHERE user_id=? AND revoked_at IS NULL AND expires_at>?", now, target, now)
	if err != nil {
		return 0, err
	}
	return res.RowsAffected()
}

// A host maintainer has no Web actor_id. Keep the UID and target together in
// the audit payload, independent of subsequent changes to the account.
func finishRoleChange(ctx context.Context, q *Queries, uid int, target, action string) error {
	if _, err := revokeSessions(ctx, q, target, stamp(time.Now())); err != nil {
		return err
	}
	body, err := json.Marshal(map[string]any{"uid": uid, "user_id": target})
	if err != nil {
		return err
	}
	return audit(ctx, q, "", "account", action, string(body))
}

// AppointAdmin is only wired to the offline host operator. A member password
// may have been set by any Web admin, so never promote that credential.
func (s *Store) AppointAdmin(ctx context.Context, uid int, name, password string, create bool) error {
	hash, err := auth.HashPassword(password)
	if err != nil {
		return err
	}
	return s.write(ctx, func(q *Queries) error {
		var id string
		if create {
			err := q.db.QueryRowContext(ctx, `INSERT INTO users(user_id, login_name, password_hash, role)
				SELECT ?, ?, ?, 'admin' WHERE EXISTS (SELECT 1 FROM users)
				ON CONFLICT(login_name) DO NOTHING RETURNING user_id`, rand.Text(), name, hash).Scan(&id)
			if errors.Is(err, sql.ErrNoRows) {
				return errors.New("仅可在已有账号的站点新建管理员，请检查用户名是否已存在")
			}
			if err != nil {
				return err
			}
		} else {
			var old string
			err := q.db.QueryRowContext(ctx, "SELECT user_id,password_hash FROM users WHERE login_name=? AND role='member' AND disabled_at IS NULL", name).Scan(&id, &old)
			if errors.Is(err, sql.ErrNoRows) {
				return errors.New("请选择已启用的普通成员，新建接手账号请加 --create")
			}
			if err != nil {
				return err
			}
			if auth.VerifyPassword(old, password) {
				return errors.New("请使用不同于原成员密码的新密码")
			}
			if _, err := q.db.ExecContext(ctx, "UPDATE users SET role='admin', password_hash=? WHERE user_id=?", hash, id); err != nil {
				return err
			}
		}
		return finishRoleChange(ctx, q, uid, id, "appoint_admin")
	})
}

func (s *Store) DismissAdmin(ctx context.Context, uid int, name string) error {
	return s.write(ctx, func(q *Queries) error {
		// Compare audit sequence numbers, not timestamps. A token or a login
		// before the latest appointment cannot confirm the handover.
		var ready bool
		err := q.db.QueryRowContext(ctx, `SELECT EXISTS (
			SELECT 1 FROM users u WHERE u.role='admin' AND u.disabled_at IS NULL AND u.login_name<>?
			AND EXISTS (SELECT 1 FROM security_audit_events l
				WHERE l.actor_id=u.user_id AND l.kind='authentication' AND l.detail_code='login'
				AND l.seq > (SELECT COALESCE(MAX(seq),0) FROM security_audit_events
					WHERE kind='account' AND detail_code='appoint_admin'
					AND json_extract(lifecycle_payload,'$.user_id')=u.user_id)))`, name).Scan(&ready)
		if err != nil {
			return err
		}
		if !ready {
			return errors.New("须保留至少一名有效管理员，请先让另一名在任管理员独立登录确认")
		}
		var id string
		err = q.db.QueryRowContext(ctx, "UPDATE users SET role='member' WHERE login_name=? AND role='admin' RETURNING user_id", name).Scan(&id)
		if errors.Is(err, sql.ErrNoRows) {
			return errors.New("撤任目标须为现有管理员")
		}
		if err != nil {
			return err
		}
		return finishRoleChange(ctx, q, uid, id, "dismiss_admin")
	})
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
