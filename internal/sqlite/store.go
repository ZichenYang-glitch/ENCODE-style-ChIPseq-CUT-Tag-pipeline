// Package sqlite implements the single-host control database on an admitted private volume.
package sqlite

import (
	"context"
	"database/sql"
	_ "embed"
	"errors"
	"fmt"
	"io/fs"
	"os"
	"slices"
	"strings"
	"sync"
	"time"

	"golang.org/x/sys/unix"
	_ "modernc.org/sqlite"
)

//go:embed schema.sql
var schema string

const layout = "2006-01-02T15:04:05.000000Z"

func stamp(t time.Time) string { return t.UTC().Truncate(time.Microsecond).Format(layout) }
func parse(s string) (time.Time, error) {
	t, err := time.Parse(layout, s)
	if err != nil || len(s) != 27 || stamp(t) != s {
		return time.Time{}, errors.New("invalid control timestamp")
	}
	return t, nil
}

type Store struct {
	// CacheAbsent checks the admitted work and control volumes under the GC caller's work.lock.
	CacheAbsent     func(run, operation string) (bool, error)
	ProjectDraft    func(workflow, contract string, payload []byte) (inputs, annotations []byte, err error)
	readerHolder    string
	closedReaders   sync.Map // per-response pin IDs whose release needs a retry
	reader          *sql.DB
	db              *sql.DB
	writer          *sql.Conn
	directory, lock *os.File
	mu              sync.Mutex
}

// Open borrows an admitted db_root directory FD. Its private child files and the
// exclusive controller lock share that directory identity throughout the session.
func Open(ctx context.Context, dir *os.File) (*Store, error) {
	return openStore(ctx, dir, false)
}

// OpenMaintenance takes the same exclusive lock, without creating a site or
// reaping reader pins during an offline account change.
func OpenMaintenance(ctx context.Context, dir *os.File) (*Store, error) {
	return openStore(ctx, dir, true)
}

func openStore(ctx context.Context, dir *os.File, maintenance bool) (_ *Store, err error) {
	if dir == nil {
		return nil, fs.ErrInvalid
	}
	fd, e := unix.Openat(int(dir.Fd()), ".", unix.O_RDONLY|unix.O_DIRECTORY|unix.O_CLOEXEC, 0)
	if e != nil {
		return nil, e
	}
	s := &Store{directory: os.NewFile(uintptr(fd), "database")}
	defer func() {
		if err != nil {
			_ = s.Close()
		}
	}()
	open := func(name string, flags int) (*os.File, error) {
		fd, e := unix.Openat(int(s.directory.Fd()), name, flags|unix.O_CLOEXEC|unix.O_NOFOLLOW|unix.O_NONBLOCK, 0600)
		if e != nil {
			return nil, e
		}
		f := os.NewFile(uintptr(fd), name)
		var st unix.Stat_t
		if e = unix.Fstat(fd, &st); e != nil || st.Mode&unix.S_IFMT != unix.S_IFREG || st.Nlink != 1 || st.Mode&0077 != 0 {
			_ = f.Close()
			return nil, errors.New("unsafe database file")
		}
		return f, nil
	}
	create := unix.O_CREAT
	if maintenance {
		create = 0
	}
	s.lock, err = open("control.lock", unix.O_RDWR|create)
	if err != nil {
		return nil, err
	}
	if err = unix.Flock(int(s.lock.Fd()), unix.LOCK_EX|unix.LOCK_NB); err != nil {
		return nil, err
	}
	for _, name := range []string{"control.sqlite", "control.sqlite-wal", "control.sqlite-shm", "control.sqlite-journal"} {
		flags := unix.O_RDWR
		if name == "control.sqlite" {
			flags |= create
		}
		f, e := open(name, flags)
		if name != "control.sqlite" && errors.Is(e, fs.ErrNotExist) {
			continue
		}
		if e != nil {
			return nil, e
		}
		if e = f.Close(); e != nil {
			return nil, e
		}
	}
	dsn := fmt.Sprintf("file:/proc/self/fd/%d/control.sqlite?_pragma=busy_timeout(30000)&_pragma=foreign_keys(1)&_pragma=synchronous(FULL)", s.directory.Fd())
	s.db, err = sql.Open("sqlite", dsn+"&mode=rw")
	if err != nil {
		return nil, err
	}
	s.db.SetMaxOpenConns(1)
	s.writer, err = s.db.Conn(ctx)
	if err != nil {
		return nil, err
	}
	if err = s.initialize(ctx, maintenance); err != nil {
		return nil, err
	}
	s.reader, err = sql.Open("sqlite", dsn+"&mode=ro&_pragma=query_only(1)")
	if err != nil {
		return nil, err
	}
	s.reader.SetMaxOpenConns(4)
	for _, p := range []struct{ name, want string }{{"query_only", "1"}, {"synchronous", "2"}, {"foreign_keys", "1"}, {"journal_mode", "wal"}, {"busy_timeout", "30000"}} {
		var got string
		if err = s.reader.QueryRowContext(ctx, "PRAGMA "+p.name).Scan(&got); err != nil {
			return nil, err
		}
		if got != p.want {
			return nil, errors.New("read connection settings mismatch")
		}
	}
	if !maintenance {
		if err = s.startReaders(ctx); err != nil {
			return nil, err
		}
	}
	return s, nil
}
func (s *Store) Close() error {
	var errs []error
	if s.reader != nil {
		errs = append(errs, s.reader.Close())
	}
	if s.writer != nil {
		errs = append(errs, s.writer.Close())
	}
	if s.db != nil {
		errs = append(errs, s.db.Close())
	}
	if s.lock != nil {
		errs = append(errs, s.lock.Close())
	}
	if s.directory != nil {
		errs = append(errs, s.directory.Close())
	}
	return errors.Join(errs...)
}
func (s *Store) write(ctx context.Context, fn func(*Queries) error) (err error) {
	s.mu.Lock()
	defer s.mu.Unlock()
	if _, err = s.writer.ExecContext(ctx, "BEGIN IMMEDIATE"); err != nil {
		return err
	}
	defer func() { _, _ = s.writer.ExecContext(context.Background(), "ROLLBACK") }()
	if err = fn(New(s.writer)); err != nil {
		return err
	}
	_, err = s.writer.ExecContext(ctx, "COMMIT")
	return err
}
func schemaRows(ctx context.Context, db DBTX) ([]string, error) {
	rows, err := db.QueryContext(ctx, "SELECT sql FROM sqlite_schema WHERE name NOT LIKE 'sqlite_%' ORDER BY type,name")
	if err != nil {
		return nil, err
	}
	defer func() { _ = rows.Close() }()
	var result []string
	for rows.Next() {
		var v string
		if err = rows.Scan(&v); err != nil {
			return nil, err
		}
		result = append(result, v)
	}
	return result, rows.Err()
}
func (s *Store) initialize(ctx context.Context, maintenance bool) error {

	var version int
	if err := s.writer.QueryRowContext(ctx, "PRAGMA user_version").Scan(&version); err != nil {
		return err
	}
	actual, err := schemaRows(ctx, s.writer)
	if err != nil {
		return err
	}
	empty := version == 0 && len(actual) == 0
	if empty && maintenance {
		return errors.New("uninitialized control database")
	}
	if !empty {
		if version != 1 {
			return errors.New("unsupported control database version")
		}
		ref, e := sql.Open("sqlite", ":memory:")
		if e != nil {
			return e
		}
		defer func() { _ = ref.Close() }()
		if _, e = ref.ExecContext(ctx, schema); e != nil {
			return e
		}
		want, e := schemaRows(ctx, ref)
		if e != nil {
			return e
		}
		if !slices.Equal(actual, want) {
			return errors.New("control schema mismatch")
		}
	}
	for _, p := range []struct{ query, want string }{{"journal_mode=WAL", "wal"}, {"synchronous", "2"}, {"foreign_keys", "1"}, {"busy_timeout", "30000"}} {
		var got string
		if err = s.writer.QueryRowContext(ctx, "PRAGMA "+p.query).Scan(&got); err != nil {
			return err
		}
		if !strings.EqualFold(got, p.want) {
			return fmt.Errorf("unsupported database setting %s", p.query)
		}
	}
	if !empty {
		return nil
	}
	return s.write(ctx, func(q *Queries) error { _, e := q.db.ExecContext(ctx, schema+"\nPRAGMA user_version=1;"); return e })
}
