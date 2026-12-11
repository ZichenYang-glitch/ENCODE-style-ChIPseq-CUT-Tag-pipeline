package runner

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"golang.org/x/sys/unix"
)

type invocation struct {
	Handle      Handle
	Config      proctree.Config
	Runtime     string
	Args        []string
	WorkingRoot string
	Intent      LaunchIntent
}
type identity struct {
	Boot, Ticks string
	PID         int
}

func process(pid int) (identity, error) {
	var id identity
	boot, e := os.ReadFile("/proc/sys/kernel/random/boot_id")
	if e != nil {
		return id, e
	}
	stat, e := os.ReadFile("/proc/" + strconv.Itoa(pid) + "/stat")
	if e != nil {
		return id, e
	}
	n := bytes.LastIndexByte(stat, ')')
	if n < 0 {
		return id, ErrUnknown
	}
	fields := strings.Fields(string(stat[n+1:]))
	if len(fields) < 20 {
		return id, ErrUnknown
	}
	return identity{strings.TrimSpace(string(boot)), fields[19], pid}, nil
}
func (id identity) live() bool { got, e := process(id.PID); return e == nil && got == id }

// Supervise holds the inherited work.lock independently of the controller.
// EOF requests drain even on controller death. Only this process can publish
// exit evidence. The workload and its children inherit none of the control FDs.
func Supervise() int {
	for fd := 3; fd <= 6; fd++ {
		unix.CloseOnExec(fd)
	}
	var job invocation
	if e := json.NewDecoder(io.LimitReader(os.Stdin, 1<<20)).Decode(&job); e != nil || job.Handle != handle(job.Intent) || !job.Intent.Valid() {
		return 2
	}
	control := os.NewFile(3, "execution receipts")
	input := os.NewFile(5, "engine input")
	controller := os.NewFile(6, "controller")
	root, e := os.OpenRoot(fmt.Sprintf("/proc/self/fd/%d", control.Fd()))
	if e != nil {
		return 2
	}
	defer func() { _ = root.Close() }()
	record := func(name string, v any) error {
		f, e := root.OpenFile(name+".pending", os.O_EXCL|os.O_CREATE|os.O_WRONLY, 0600)
		if e != nil {
			return e
		}
		e = json.NewEncoder(f).Encode(v)
		e = errors.Join(e, f.Sync(), f.Close())
		if e != nil {
			return e
		}
		if e = root.Rename(name+".pending", name); e != nil {
			return e
		}
		return control.Sync()
	}
	id, e := process(os.Getpid())
	if e != nil || record("supervisor", id) != nil {
		return 2
	}
	ctx, cancel := context.WithCancel(context.Background())
	defer cancel()
	go func() { var b [1]byte; _, _ = controller.Read(b[:]); cancel() }()
	go func() {
		tick := time.NewTicker(50 * time.Millisecond)
		defer tick.Stop()
		for {
			select {
			case <-ctx.Done():
				return
			case <-tick.C:
				if _, e := root.Stat("cancel"); !errors.Is(e, os.ErrNotExist) {
					cancel()
					return
				}
			}
		}
	}()
	report, _ := proctree.Run(ctx, job.Config, job.Args, input, os.Stdout, os.Stderr)
	flushed := errors.Join(os.Stdout.Sync(), os.Stderr.Sync()) == nil
	drained := report.State == "drained" && !report.Residual
	d := Local{}
	r := Reconciliation{Scope: job.Handle.Scope, ObservedAt: time.Now().UTC(), Observation: Observation{Status: "unknown", Isolation: report.Level}, InventoryComplete: drained, Drained: drained}
	if drained && flushed && report.ExitCode >= 0 {
		r.Status = "exited"
		r.Exit = &report.ExitCode
		if job.Intent.Engine == "nextflow" {
			d.Work, e = safefs.Open(safefs.Reference, filepath.Dir(filepath.Dir(job.WorkingRoot)), safefs.Options{})
			if e == nil {
				r.Session = d.nextflowSession(job.Intent)
				_ = d.Work.Close()
			}
		}
	}
	var container string
	if job.Runtime == "docker" && drained {
		// Keep local accounting across a daemon outage or a supervisor restart.
		// Only a fresh terminal observation can complete the container inventory.
		r.InventoryComplete, r.Drained = false, false
		if record("docker-local-exit", r) != nil {
			return 1
		}
	}
	if job.Runtime == "docker" && (drained || ctx.Err() != nil) {
		timeout, stop := context.WithTimeout(context.Background(), 20*time.Second)
		defer stop()
		if id, err := d.containerID(timeout, job.Handle); err == nil {
			if record("docker-id", id) != nil {
				return 1
			}
			if ctx.Err() != nil {
				_ = stopContainer(timeout, id)
			}
			if drained && confirmDocker(timeout, id, &r) {
				container = id
			}
		}
		if container == "" {
			r.Status, r.Exit = "unknown", nil
		}
	}
	if unix.Flock(4, unix.LOCK_UN) != nil || record("exit", r) != nil {
		return 1
	}
	if container != "" {
		removeContainer(container)
	}
	return 0
}
