//go:build faultinject

package fault_test

import (
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"io/fs"
	"os"
	"os/exec"
	"path/filepath"
	"strconv"
	"strings"
	"testing"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"golang.org/x/sys/unix"
)

// This site-only test explicitly targets a disposable container and its own
// supervisor. The six PR groups never require Docker or select this test.
func TestSiteDockerSupervisorLoss(t *testing.T) {
	image := os.Getenv("HELIXWEAVE_TEST_DOCKER_IMAGE")
	if image == "" {
		t.Skip("site Docker image required")
	}
	f := newFixture(t)
	entry := filepath.Join(t.TempDir(), "pause.py")
	must(t, os.WriteFile(entry, []byte("import time\nprint('entered', flush=True)\ntime.sleep(8)\n"), 0644))
	site := &f.local.Site
	site.Runtime, site.Program, site.Entry, site.Image = "docker", "/usr/local/bin/python3", entry, image
	f.planned(t)
	i := f.reserve(t)
	ctx, cancel := context.WithTimeout(t.Context(), 30*time.Second)
	defer cancel()
	must(t, f.local.Materialize(i, map[string][]byte{"samples.tsv": []byte("sample\tfragments\nA\t1\n")}))
	must(t, f.svc.ClaimAttempt(ctx, i, "site", time.Now().Add(time.Minute)))
	must(t, f.svc.Launch(ctx, i, "site"))
	name := "hw-" + pack.Digest([]byte(fmt.Sprintf("%s/%s/%s/%d", i.Run, i.Attempt, i.Endpoint, i.Epoch)))[:32]
	docker := func(ctx context.Context, args ...string) (string, error) {
		out, err := exec.CommandContext(ctx, "/usr/bin/docker", append([]string{"--host", "unix:///var/run/docker.sock"}, args...)...).CombinedOutput()
		return strings.TrimSpace(string(out)), err
	}
	var container string
	for {
		out, err := docker(ctx, "inspect", "--type", "container", "--format", `{{.Id}} {{.State.Status}} {{index .Config.Labels "helixweave.scope"}}`, name)
		fields := strings.Fields(out)
		if err == nil && len(fields) == 3 && runner.SHA.MatchString(fields[0]) && fields[1] == "running" && fields[2] == name {
			container = fields[0]
			break
		}
		select {
		case <-ctx.Done():
			t.Fatal("expected running test container", out)
		case <-time.After(20 * time.Millisecond):
		}
	}
	defer func() {
		// Only the full ID of this run's label-checked container is accepted.
		cleanup, stop := context.WithTimeout(context.Background(), 15*time.Second)
		defer stop()
		if out, err := docker(cleanup, "rm", "--force", container); err != nil {
			t.Errorf("remove test container: %v %s", err, out)
		}
	}()
	receipts := "locks/" + i.Run + "/executions/" + i.Attempt + "/"
	raw, err := pack.Read(f.local.DB, receipts+"supervisor", 4096)
	must(t, err)
	var supervisor struct {
		PID   int
		Ticks string
	}
	must(t, json.Unmarshal(raw, &supervisor))
	// Bind the signal to a pidfd, then match the executable, the start ticks
	// and parent against this test process before signalling.
	fd, err := unix.PidfdOpen(supervisor.PID, 0)
	must(t, err)
	defer unix.Close(fd)
	proc := "/proc/" + strconv.Itoa(supervisor.PID)
	binary, err := os.Stat(proc + "/exe")
	must(t, err)
	own, err := os.Stat("/proc/self/exe")
	must(t, err)
	stat, err := os.ReadFile(proc + "/stat")
	must(t, err)
	fields := strings.Fields(string(stat[strings.LastIndexByte(string(stat), ')')+1:]))
	if !os.SameFile(binary, own) || len(fields) < 20 || fields[1] != strconv.Itoa(os.Getpid()) || fields[19] != supervisor.Ticks {
		t.Fatal("supervisor process identity differs")
	}
	must(t, unix.PidfdSendSignal(fd, unix.SIGKILL, nil, 0))
	polls := []unix.PollFd{{Fd: int32(fd), Events: unix.POLLIN}}
	n, err := unix.Poll(polls, 5000)
	must(t, err)
	if n != 1 {
		t.Fatal("supervisor did not exit")
	}
	must(t, f.db.Close())
	f.openDB(t)
	must(t, f.svc.Cancel(ctx, f.user, i.Run, f.state(t).Revision, "site-stop"))
	check := func() {
		t.Helper()
		must(t, f.svc.Reconcile(ctx, i.Run))
		for _, name := range []string{"docker-id", "docker-local-exit", "exit"} {
			_, err := pack.Read(f.local.DB, receipts+name, 8192)
			if !errors.Is(err, fs.ErrNotExist) {
				t.Fatal("unexpected receipt", name, err)
			}
		}
		st := f.state(t)
		if st.Active != i.Attempt || st.Cache != "held" || st.Attempt.Drained || st.Attempt.Exit != nil || !st.Attempt.Ack.IsZero() {
			t.Fatal("released without local proof", st)
		}
		due, err := f.db.Due(ctx)
		must(t, err)
		if len(due) != 0 {
			t.Fatal("unexpected cleanup candidate", due)
		}
	}
	check()
	if _, err = docker(ctx, "wait", container); err != nil {
		t.Fatal(err)
	}
	check()
}
