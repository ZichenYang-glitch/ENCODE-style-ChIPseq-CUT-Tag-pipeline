// Package proctree runs each local workload under a dedicated child subreaper.
// The shim alone owns wait(2), so an adopted child cannot belong to another run.
package proctree

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"os"
	"os/exec"
	"path/filepath"
	"runtime"
	"strconv"
	"strings"
	"sync"
	"sync/atomic"
	"syscall"
	"time"

	"golang.org/x/sys/unix"
)

type Config struct {
	CgroupParent   string
	AllowSubreaper bool
	Grace          time.Duration
}
type IsolationReport struct {
	Level    string `json:"isolation_level"`
	Scope    string `json:"cleanup_scope"`
	Reason   string `json:"degradation_reason,omitempty"`
	State    string `json:"cleanup_state"`
	Residual bool   `json:"residual_or_unknown"`
	ExitCode int    `json:"exit_code"`
}

// streamInput turns interruption by the controller into EOF for os/exec's
// copying goroutine, while preserving errors from the producer during execution.
type streamInput struct {
	source  io.ReadCloser
	stopped atomic.Bool
}

func (in *streamInput) Read(p []byte) (int, error) {
	n, err := in.source.Read(p)
	if in.stopped.Load() {
		return n, io.EOF
	}
	return n, err
}
func commandInput(src io.Reader) (io.Reader, func(), error) {
	switch in := src.(type) {
	case nil, *os.File, *bytes.Reader, *bytes.Buffer, *strings.Reader:
		// Files pass directly to the child. In-memory reads never await a producer.
		return src, func() {}, nil
	case io.ReadCloser:
		stream := &streamInput{source: in}
		stop := sync.OnceFunc(func() {
			stream.stopped.Store(true)
			_ = in.Close()
		})
		return stream, stop, nil
	default:
		return nil, nil, errors.New("streaming stdin requires a closer that interrupts Read")
	}
}

// Run re-execs the calling binary, whose main must dispatch __shim to Shim.
// EOF on the control pipe (including controller death) requests drain.
// Files are borrowed. After a successful start, Run owns streaming stdin:
// its Close must promptly interrupt Read. In-memory byte/string readers can
// be passed directly. A finite custom reader can be wrapped in io.NopCloser.
func Run(ctx context.Context, cfg Config, argv []string, stdin io.Reader, stdout, stderr io.Writer) (IsolationReport, error) {
	unknown := IsolationReport{Scope: "local_controller", State: "reconciling", Residual: true, ExitCode: -1}
	exe, err := os.Executable()
	if err != nil {
		return unknown, err
	}
	if len(argv) == 0 || cfg.Grace < 0 {
		return unknown, errors.New("invalid process specification")
	}
	if err := ctx.Err(); err != nil {
		return unknown, err
	}
	cancel, notify, err := os.Pipe()
	if err != nil {
		return unknown, err
	}
	defer func() { _ = cancel.Close() }()
	defer func() { _ = notify.Close() }()
	reports, result, err := os.Pipe()
	if err != nil {
		return unknown, err
	}
	defer func() { _ = reports.Close() }()
	defer func() { _ = result.Close() }()
	args := []string{"__shim", cfg.CgroupParent, strconv.FormatBool(cfg.AllowSubreaper), cfg.Grace.String()}
	cmd := exec.Command(exe, append(args, argv...)...)
	// Once the shim exits, an open output pipe must not hold Wait indefinitely.
	cmd.WaitDelay = time.Second
	cmd.ExtraFiles = []*os.File{cancel, result}
	input, stopInput, err := commandInput(stdin)
	if err != nil {
		return unknown, err
	}
	cmd.Stdin, cmd.Stdout, cmd.Stderr = input, stdout, stderr
	if err = cmd.Start(); err != nil {
		return unknown, err
	}
	_ = cancel.Close()
	_ = result.Close()
	stop := context.AfterFunc(ctx, func() {
		_ = notify.Close()
		stopInput()
	})
	defer stop()
	report := unknown
	decode := json.NewDecoder(reports).Decode(&report)
	if decode != nil {
		report = unknown
	}
	// The receipt (or EOF if the shim failed) ends our input lifetime.
	// Stop the producer before Wait joins the stdin copy goroutine.
	stopInput()
	err = errors.Join(decode, cmd.Wait(), ctx.Err())
	if report.State != "drained" || report.Residual {
		err = errors.Join(err, errors.New("drain unconfirmed"))
	}
	if report.ExitCode != 0 {
		err = errors.Join(err, fmt.Errorf("workload exit %d", report.ExitCode))
	}
	return report, err
}

func defaultParent() (string, error) {
	b, err := os.ReadFile("/proc/self/cgroup")
	if err != nil {
		return "", err
	}
	for _, line := range strings.Split(string(b), "\n") {
		if p, ok := strings.CutPrefix(line, "0::"); ok && filepath.IsAbs(p) {
			return filepath.Join("/sys/fs/cgroup", p), nil
		}
	}
	return "", errors.New("unified hierarchy unavailable")
}

func group(parent string) (string, *os.File, error) {
	var err error
	if parent == "" {
		parent, err = defaultParent()
		if err != nil {
			return "", nil, err
		}
	}
	var st unix.Statfs_t
	if err = unix.Statfs(parent, &st); err != nil {
		return "", nil, err
	}
	if st.Type != unix.CGROUP2_SUPER_MAGIC {
		return "", nil, errors.New("cgroup2 required")
	}
	dir, err := os.MkdirTemp(parent, "helixweave-")
	if err != nil {
		return "", nil, err
	}
	f, err := os.Open(dir)
	if err == nil {
		// Require the recursive kill primitive before spawning anything.
		var k *os.File
		k, err = os.OpenFile(filepath.Join(dir, "cgroup.kill"), os.O_WRONLY, 0)
		if err == nil {
			err = k.Close()
		}
	}
	if err != nil {
		if f != nil {
			_ = f.Close()
		}
		_ = os.Remove(dir)
		return "", nil, err
	}
	return dir, f, nil
}

// Shim is the private child entry point. FDs 3 and 4 are private pipes.
func Shim(args []string) int {
	if len(args) < 4 {
		return 2
	}
	allow, err := strconv.ParseBool(args[1])
	if err != nil {
		return 2
	}
	grace, err := time.ParseDuration(args[2])
	if err != nil || grace < 0 {
		return 2
	}
	runtime.LockOSThread()
	defer runtime.UnlockOSThread()
	cancel := os.NewFile(3, "controller")
	out := os.NewFile(4, "receipt")
	unix.CloseOnExec(3)
	unix.CloseOnExec(4)
	defer func() { _ = cancel.Close() }()
	defer func() { _ = out.Close() }()
	report := IsolationReport{Scope: "local_controller", State: "reconciling", Residual: true, ExitCode: -1}
	defer func() { _ = json.NewEncoder(out).Encode(report) }()
	if err = unix.Prctl(unix.PR_SET_CHILD_SUBREAPER, 1, 0, 0, 0); err != nil {
		return 1
	}
	dir, f, err := group(args[0])
	attr := &syscall.SysProcAttr{Setsid: true, Pdeathsig: syscall.SIGKILL}
	if err == nil {
		defer func() { _ = f.Close() }()
		defer func(created string) { _ = os.Remove(created) }(dir)
		attr.UseCgroupFD = true
		attr.CgroupFD = int(f.Fd())
	}
	launch := func() (*os.Process, error) {
		exe, e := exec.LookPath(args[3])
		if e != nil {
			return nil, e
		}
		return os.StartProcess(exe, args[3:], &os.ProcAttr{Files: []*os.File{os.Stdin, os.Stdout, os.Stderr}, Env: os.Environ(), Sys: attr})
	}
	var proc *os.Process
	if err == nil {
		report.Level = "cgroup_v2"
		proc, err = launch()
	}
	if err != nil {
		if !allow {
			report.Reason = "required cgroup delegation or atomic placement unavailable"
			return 1
		}
		report.Level = "subreaper_pgid"
		report.Reason = "cgroup delegation or atomic placement unavailable"
		attr.UseCgroupFD = false
		attr.CgroupFD = 0
		dir = ""
		proc, err = launch()
		if err != nil {
			return 1
		}
	}
	defer func() { _ = proc.Release() }()
	stopped := make(chan struct{})
	go func() { var b [1]byte; _, _ = cancel.Read(b[:]); close(stopped) }()
	// Keep the unreaped leader's PID reserved until after signalling its group.
	for {
		var info unix.Siginfo
		err = unix.Waitid(unix.P_PID, proc.Pid, &info, unix.WEXITED|unix.WNOWAIT|unix.WNOHANG, nil)
		if err != nil && err != unix.EINTR {
			break
		}
		if info.Signo != 0 {
			break
		}
		select {
		case <-stopped:
		case <-time.After(10 * time.Millisecond):
			continue
		}
		break
	}
	_ = unix.Kill(-proc.Pid, unix.SIGTERM)
	deadline := time.Now().Add(grace)
	killDeadline := deadline.Add(5 * time.Second)
	for {
		forced := !time.Now().Before(deadline)
		if forced && dir != "" {
			if err = os.WriteFile(filepath.Join(dir, "cgroup.kill"), []byte("1"), 0); err != nil {
				return 1
			}
		}
		// New direct children may appear as intermediate descendants exit.
		if forced {
			if err = killChildren(); err != nil {
				return 1
			}
		}
		var status unix.WaitStatus
		pid, e := unix.Wait4(-1, &status, unix.WNOHANG, nil)
		if pid == proc.Pid {
			report.ExitCode = status.ExitStatus()
			if status.Signaled() {
				report.ExitCode = 128 + int(status.Signal())
			}
		}
		if e == unix.ECHILD {
			if dir != "" {
				data, e := os.ReadFile(filepath.Join(dir, "cgroup.events"))
				if e != nil {
					return 1
				}
				if !strings.Contains("\n"+string(data), "\npopulated 0\n") {
					if time.Now().After(killDeadline) {
						return 1
					}
					time.Sleep(10 * time.Millisecond)
					continue
				}
			}
			report.Residual = false
			report.State = "drained"
			return 0
		}
		if e != nil && e != unix.EINTR || time.Now().After(killDeadline) {
			return 1
		}
		if pid == 0 {
			time.Sleep(10 * time.Millisecond)
		}
	}
}

// All waits happen in the calling thread; these PIDs cannot be recycled
// between enumeration and signalling because this sole reaper has not waited.
func killChildren() error {
	files, err := filepath.Glob("/proc/self/task/*/children")
	if err != nil {
		return err
	}
	for _, file := range files {
		data, err := os.ReadFile(file)
		if errors.Is(err, os.ErrNotExist) {
			continue
		}
		if err != nil {
			return err
		}
		for _, word := range strings.Fields(string(data)) {
			pid, err := strconv.Atoi(word)
			if err != nil || pid <= 0 {
				return errors.New("invalid child identity")
			}
			if err = unix.Kill(pid, unix.SIGKILL); err != nil && err != unix.ESRCH {
				return err
			}
		}
	}
	return nil
}
