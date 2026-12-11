// Command helixweave is the local Linux control-plane composition root.
package main

import (
	"context"
	"encoding/json"
	"errors"
	"flag"
	"fmt"
	"io"
	"os"
	"path/filepath"
	"runtime"
	"runtime/debug"
	"slices"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/sqlite"
	"golang.org/x/sys/unix"
)

func main() {
	if len(os.Args) > 1 {
		switch os.Args[1] {
		case "__hook_collect":
			os.Exit(hook.Collect(os.Args[2:]))
		case "__hook_filter":
			os.Exit(hook.FilterExec(os.Args[2:]))
		case "__engine":
			os.Exit(runner.Supervise())
		case "__shim":
			os.Exit(proctree.Shim(os.Args[2:]))
		case "__probe":
			return
		}
	}
	os.Exit(run(os.Args[1:], os.Stdout))
}

type response struct {
	OK    bool   `json:"ok"`
	Error string `json:"error"`
}

func run(args []string, out io.Writer) int {
	machine := slices.Contains(args, "--json")
	args = slices.DeleteFunc(slices.Clone(args), func(s string) bool { return s == "--json" })
	data, err := command(args)
	if data == nil && err != nil {
		data = response{false, auth.NewRedactor(nil, nil).Text(err.Error())}
	}
	enc := json.NewEncoder(out)
	if !machine {
		enc.SetIndent("", "  ")
	}
	if e := enc.Encode(data); e != nil {
		return 1
	}
	if err != nil {
		return 1
	}
	return 0
}
func command(args []string) (any, error) {
	switch {
	case slices.Equal(args, []string{"version"}):
		version := "devel"
		revision := ""
		if info, ok := debug.ReadBuildInfo(); ok {
			version = info.Main.Version
			for _, s := range info.Settings {
				if s.Key == "vcs.revision" {
					revision = s.Value
				}
			}
		}
		return map[string]string{"version": version, "revision": revision, "go": runtime.Version()}, nil
	case len(args) > 0 && args[0] == "pack":
		return packCommand(args[1:])
	case len(args) > 0 && args[0] == "doctor":
		return doctor(args[1:])
	case len(args) == 3 && args[0] == "bundle" && args[1] == "verify":
		dir, err := filepath.Abs(args[2])
		if err != nil {
			return nil, err
		}
		root, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
		if err != nil {
			return bundle.Verification{Issues: []string{"generation directory unavailable"}}, err
		}
		defer func() { _ = root.Close() }()
		result := bundle.Verify(root)
		if !result.OK {
			return result, errors.New("verification failed")
		}
		return result, nil
	default:
		return nil, errors.New("usage: helixweave version | doctor | pack compile/conformance <dir> | bundle verify <generation-dir> [--json]")
	}
}

type volumeReport struct {
	Mount *safefs.Mount `json:"mount,omitempty"`
	Error string        `json:"error,omitempty"`
}
type diagnostics struct {
	OK          bool                         `json:"ok"`
	Kernel      string                       `json:"kernel"`
	Openat2     bool                         `json:"openat2"`
	TemporaryCI bool                         `json:"temporary_ci"`
	Volumes     map[safefs.Role]volumeReport `json:"volumes"`
	Isolation   proctree.IsolationReport     `json:"isolation"`
}

func doctor(args []string) (any, error) {
	flags := flag.NewFlagSet("doctor", flag.ContinueOnError)
	flags.SetOutput(io.Discard)
	roots := make(map[safefs.Role]*string)
	for _, role := range []safefs.Role{safefs.Database, safefs.Work, safefs.Bundle, safefs.Reference} {
		roots[role] = flags.String(strings.ReplaceAll(string(role), "_", "-"), "", "absolute volume root")
	}
	profile := flags.String("recover-profile", "", "reconcile durable intents with this admitted site profile")
	control := flags.Bool("control-db", false, "initialize or verify the admitted control database")
	temp := flags.Bool("temporary-ci", false, "allow temporary CI volumes")
	parent := flags.String("cgroup-parent", "", "delegated cgroup parent")
	strict := flags.Bool("require-cgroup-v2", false, "require atomic cgroup placement")
	if err := flags.Parse(args); err != nil || flags.NArg() != 0 {
		return nil, errors.New("invalid doctor arguments")
	}
	d := diagnostics{OK: true, TemporaryCI: *temp, Volumes: map[safefs.Role]volumeReport{}}
	var u unix.Utsname
	if err := unix.Uname(&u); err != nil {
		return nil, err
	}
	d.Kernel = unix.ByteSliceToString(u.Release[:])
	probe, err := unix.Openat2(unix.AT_FDCWD, ".", &unix.OpenHow{Flags: unix.O_PATH | unix.O_DIRECTORY | unix.O_CLOEXEC, Resolve: unix.RESOLVE_BENEATH | unix.RESOLVE_NO_SYMLINKS | unix.RESOLVE_NO_MAGICLINKS | unix.RESOLVE_NO_XDEV})
	if err == nil {
		_ = unix.Close(probe)
		d.Openat2 = true
	} else {
		d.OK = false
	}
	bound := map[safefs.Role]*safefs.Root{}
	for role, root := range roots {
		if *root == "" {
			continue
		}

		f, e := safefs.Open(role, *root, safefs.Options{TemporaryCI: *temp})
		if e != nil {
			d.OK = false
			d.Volumes[role] = volumeReport{Error: auth.NewRedactor([]string{*root}, nil).Text(e.Error())}
			continue
		}
		mount := f.Mount()
		d.Volumes[role] = volumeReport{Mount: &mount}
		for other, prior := range bound {
			if f.Overlaps(prior) {
				d.OK = false
				for _, v := range []safefs.Role{other, role} {
					entry := d.Volumes[v]
					entry.Error = "overlapping volume roots"
					d.Volumes[v] = entry
				}
			}
		}
		bound[role] = f
		defer func() { _ = f.Close() }()
	}
	if (*control || *profile != "") && d.OK {
		root := bound[safefs.Database]
		if root == nil {
			return d, errors.New("control database requires db-root")
		}
		dir, e := root.Directory(".")
		if e != nil {
			return d, e
		}
		defer func() { _ = dir.Close() }()
		store, e := sqlite.Open(context.Background(), dir)
		if e != nil {
			d.OK = false
			return d, e
		}
		if *profile != "" {
			e = recoverControl(context.Background(), store, bound, *profile)
		}
		if e = errors.Join(e, store.Close()); e != nil {
			d.OK = false
			return d, e
		}
	}
	exe, err := os.Executable()
	if err != nil {
		return nil, err
	}
	ctx, cancel := context.WithTimeout(context.Background(), 5*time.Second)
	defer cancel()
	d.Isolation, err = proctree.Run(ctx, proctree.Config{CgroupParent: *parent, AllowSubreaper: !*strict}, []string{exe, "__probe"}, nil, io.Discard, io.Discard)
	if err != nil {
		d.OK = false
	}
	if !d.OK {
		return d, fmt.Errorf("admission failed")
	}
	return d, nil
}
