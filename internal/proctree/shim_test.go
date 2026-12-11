package proctree

import (
	"bytes"
	"context"
	"errors"
	"io"
	"os"
	"os/exec"
	"strconv"
	"strings"
	"testing"
	"time"

	"golang.org/x/sys/unix"
)

func TestMain(m *testing.M) {
	if len(os.Args) > 1 && os.Args[1] == "__shim" {
		if len(os.Args) == 6 && os.Args[5] == "test-no-receipt" {
			// The test owns the peer socket. Its queued message keeps both
			// pipe writers open independently of this process's lifetime.
			if err := unix.Sendmsg(0, []byte{1}, unix.UnixRights(1, 2), nil, 0); err != nil {
				os.Exit(2)
			}
			os.Exit(0)
		}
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

func TestDrainWithOpenInput(t *testing.T) {
	for _, test := range []struct {
		name, command string
		cancel        bool
	}{{"exit", "/bin/true", false}, {"cancel", "/bin/cat", true}} {
		t.Run(test.name, func(t *testing.T) {
			input, writer := io.Pipe()
			defer func() { _ = writer.Close() }()
			ctx, cancel := context.WithCancel(context.Background())
			defer cancel()
			var report IsolationReport
			var err error
			done := make(chan struct{})
			cfg := Config{CgroupParent: t.TempDir(), AllowSubreaper: true}
			go func() {
				defer close(done)
				report, err = Run(ctx, cfg, []string{test.command}, input, nil, nil)
			}()
			if test.cancel {
				// A successful write proves forwarding has started.
				wrote := make(chan error, 1)
				go func() { _, e := writer.Write([]byte("ready")); wrote <- e }()
				select {
				case e := <-wrote:
					if e != nil {
						t.Fatal(e)
					}
				case <-done:
					t.Fatalf("early exit: %+v %v", report, err)
				case <-time.After(3 * time.Second):
					t.Fatal("stdin forwarding did not start")
				}
				cancel()
			}
			select {
			case <-done:
			case <-time.After(3 * time.Second):
				_ = writer.Close()
				<-done
				t.Fatal("caller had to close the writer to receive the receipt")
			}
			if report.State != "drained" || report.Residual {
				t.Fatal(report, err)
			}
			if test.cancel {
				if !errors.Is(err, context.Canceled) {
					t.Fatal(err)
				}
			} else if err != nil || report.ExitCode != 0 {
				t.Fatal(report, err)
			}
		})
	}
}

func TestExitedShimWithOpenOutput(t *testing.T) {
	sockets, err := unix.Socketpair(unix.AF_UNIX, unix.SOCK_DGRAM|unix.SOCK_CLOEXEC, 0)
	if err != nil {
		t.Fatal(err)
	}
	holder := os.NewFile(uintptr(sockets[0]), "test-held pipe writers")
	input := os.NewFile(uintptr(sockets[1]), "fixture socket")
	defer func() { _ = input.Close() }()
	defer func() { _ = holder.Close() }()

	// Release the descriptors even if the regression causes Wait to hang.
	// Allow scheduling overhead and the race runtime's process-exit delay.
	release := time.AfterFunc(4*time.Second, func() { _ = holder.Close() })
	defer release.Stop()
	var stdout, stderr bytes.Buffer
	report, err := Run(context.Background(), Config{}, []string{"test-no-receipt"}, input, &stdout, &stderr)
	if !release.Stop() {
		t.Fatal("Wait needed the test to release the output descriptors")
	}
	if !errors.Is(err, io.EOF) || !errors.Is(err, exec.ErrWaitDelay) {
		t.Fatalf("expected missing receipt and output timeout, got %v", err)
	}
	if report.State != "reconciling" || !report.Residual || report.ExitCode != -1 {
		t.Fatalf("unexpected cleanup receipt: %+v", report)
	}
}

func TestDrainedShimDeliversBothOutputs(t *testing.T) {
	modes := map[string]Config{"subreaper_pgid": {CgroupParent: t.TempDir(), AllowSubreaper: true}}
	if os.Getenv("HELIXWEAVE_TEST_DELEGATED") == "1" {
		modes["cgroup_v2"] = Config{}
	}
	payload := strings.Repeat("output data\n", 16384)
	args := []string{"/bin/sh", "-c", `printf 'stdout\n'; printf 'stderr\n' >&2; exec tee /dev/stderr`}
	for level, cfg := range modes {
		t.Run(level, func(t *testing.T) {
			var stdout, stderr bytes.Buffer
			report, err := Run(context.Background(), cfg, args, strings.NewReader(payload), &stdout, &stderr)
			if err != nil || report.Level != level || report.State != "drained" || report.Residual || report.ExitCode != 0 {
				t.Fatal(report, err)
			}
			if stdout.String() != "stdout\n"+payload || stderr.String() != "stderr\n"+payload {
				t.Fatalf("incomplete stdout/stderr: got %d/%d bytes", stdout.Len(), stderr.Len())
			}
		})
	}
}
