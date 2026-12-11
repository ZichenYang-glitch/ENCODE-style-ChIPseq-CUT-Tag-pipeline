package proctree

import (
	"context"
	"errors"
	"os"
	"strconv"
	"strings"
	"testing"
	"time"

	"golang.org/x/sys/unix"
)

func TestMain(m *testing.M) {
	if len(os.Args) > 1 && os.Args[1] == "__shim" {
		os.Exit(Shim(os.Args[2:]))
	}
	os.Exit(m.Run())
}
func TestDrain(t *testing.T) {
	cfg := Config{CgroupParent: t.TempDir(), AllowSubreaper: true, Grace: 20 * time.Millisecond}
	testDrain(t, cfg, "subreaper_pgid")
	// A delegated host uses the exact same fixture with mandatory atomic placement.
	if os.Getenv("HELIXWEAVE_TEST_DELEGATED") == "1" {
		testDrain(t, Config{Grace: 20 * time.Millisecond}, "cgroup_v2")
	}
	cfg.AllowSubreaper = false
	report, err := Run(context.Background(), cfg, []string{"/bin/true"}, nil, nil, nil)
	if err == nil || !report.Residual || report.State == "drained" {
		t.Fatal(report, err)
	}
}
func testDrain(t *testing.T, cfg Config, level string) {
	t.Helper()
	file := t.TempDir() + "/child"
	ctx, cancel := context.WithTimeout(context.Background(), 10*time.Second)
	defer cancel()
	done := make(chan struct{})
	var report IsolationReport
	var err error
	go func() {
		report, err = Run(ctx, cfg, []string{"/bin/sh", "-c", `setsid sh -c 'trap "" TERM; echo $$ > "$1"; exec sleep 60' sh "$1" & wait`, "sh", file}, nil, nil, nil)
		close(done)
	}()
	var pid int
	for pid <= 0 {
		select {
		case <-done:
			t.Fatalf("premature exit: %+v %v", report, err)
		case <-ctx.Done():
			t.Fatal(ctx.Err())
		case <-time.After(10 * time.Millisecond):
		}
		b, _ := os.ReadFile(file)
		pid, _ = strconv.Atoi(strings.TrimSpace(string(b)))
	}
	cancel()
	<-done
	if !errors.Is(err, context.Canceled) || report.Level != level || report.Residual || report.State != "drained" {
		t.Fatal(report, err)
	}
	if e := unix.Kill(pid, 0); e != unix.ESRCH {
		t.Fatalf("child still present: %v", e)
	}
}
