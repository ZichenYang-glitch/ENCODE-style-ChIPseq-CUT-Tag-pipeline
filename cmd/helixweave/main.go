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
	"runtime"
	"runtime/debug"
	"slices"
	"strings"
	"time"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	"github.com/ZichenYang-glitch/helixweave/internal/hook"
	"github.com/ZichenYang-glitch/helixweave/internal/httpapi"
	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/proctree"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/track"
	"github.com/modelcontextprotocol/go-sdk/mcp"
	"golang.org/x/sys/unix"
)

func main() {
	if len(os.Args) > 1 {
		switch os.Args[1] {
		case "mcp":
			flags := flag.NewFlagSet("mcp", flag.ExitOnError)
			mode := flags.String("mode", "draft", "read-only, draft or execute")
			_ = flags.Parse(os.Args[2:])
			c, e := client()
			if flags.NArg() != 0 {
				flags.Usage()
				os.Exit(2)
			}
			if e == nil {
				e = c.MCP(context.Background(), *mode, &mcp.StdioTransport{})
			}
			if e != nil {
				fmt.Fprintln(os.Stderr, e)
				os.Exit(httpapi.ExitCode(e))
			}
			return
		case "__start_site":
			if err := startSite(os.Args[2:]); err != nil {
				fmt.Fprintln(os.Stderr, auth.NewRedactor(nil, nil).Text(err.Error()))
				os.Exit(1)
			}
			return
		case "__hook_collect":
			os.Exit(hook.Collect(os.Args[2:]))
		case "__hook_filter":
			os.Exit(hook.FilterExec(os.Args[2:]))
		case "__engine":
			os.Exit(runner.Supervise())
		case "__shim":
			os.Exit(proctree.Shim(os.Args[2:]))
		case "__probe":
			if len(os.Args) == 3 && os.Args[2] == "plan" && runner.ProbePlan() != nil {
				os.Exit(1)
			}
			return
		}
	}
	os.Exit(run(os.Args[1:], os.Stdout))
}

func run(args []string, out io.Writer) int {
	machine := slices.Contains(args, "--json")
	args = slices.DeleteFunc(slices.Clone(args), func(s string) bool { return s == "--json" })
	data, err := command(args, machine)
	if preview, ok := data.(siteDraft); ok && !machine && len(args) > 0 && (args[0] == "pack" || preview.Platform != "" || preview.ProfileSource != nil || preview.interactive) {
		if _, e := io.WriteString(out, preview.installText()); e != nil {
			return 1
		}
		return httpapi.ExitCode(err)
	}
	if view, ok := data.(textRenderer); ok && !machine {
		if _, e := io.WriteString(out, view.renderText()); e != nil {
			return 1
		}
		return httpapi.ExitCode(err)
	}
	if data == nil && err != nil {
		data = map[string]any{"ok": false, "error": auth.NewRedactor(nil, nil).Text(err.Error())}
	}
	if raw, ok := data.(string); ok && err == nil {
		_, e := io.WriteString(out, raw)
		return httpapi.ExitCode(e)
	}
	enc := json.NewEncoder(out)
	if !machine {
		enc.SetIndent("", "  ")
	}
	if e := enc.Encode(data); e != nil {
		return 1
	}
	return httpapi.ExitCode(err)
}

func helpOutput(usage string, machine bool) (any, error) {
	usage = strings.TrimSuffix(usage, "\n") + "\n"
	if machine {
		return map[string]string{"help": usage}, nil
	}
	return usage, nil
}

func command(args []string, machine bool) (any, error) {
	// Local onboarding must work before any control endpoint exists.
	if n := len(args); n > 0 && (args[n-1] == "--help" || args[n-1] == "-h") {
		path := args[:n-1]
		switch {
		case len(path) == 0, slices.Equal(path, []string{"pack"}), slices.Equal(path, []string{"pack", "scaffold"}):
			return helpOutput(workflowHelp, machine)
		case slices.Equal(path, []string{"pack", "search"}):
			return helpOutput(searchUsage, machine)
		case slices.Equal(path, []string{"pack", "refresh"}):
			return helpOutput(refreshUsage, machine)
		case slices.Equal(path, []string{"pack", "install"}):
			return helpOutput(installUsage, machine)
		}
		if usage := httpapi.CommandHelp(path); usage != "" {
			return helpOutput(usage, machine)
		}
	}
	switch {
	case len(args) > 0 && args[0] == "init":
		return initSite(args[1:], machine)
	case len(args) >= 2 && args[0] == "admin" && args[1] == "reindex":
		return reindex(args[2:])
	case len(args) > 1 && args[0] == "auth":
		return operatorAuth(args[1:])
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
	case len(args) > 0 && args[0] == "serve":
		return nil, serve(args[1:])
	case len(args) > 1 && args[0] == "pack" && args[1] == "scaffold":
		return scaffoldCommand(args[2:])
	case len(args) > 1 && args[0] == "pack" && args[1] == "search":
		return packSearchCommand(args[2:])
	case len(args) > 1 && args[0] == "pack" && args[1] == "refresh":
		return packRefreshCommand(args[2:])
	case len(args) > 1 && args[0] == "pack" && args[1] == "install":
		return preparePack(args[2:], machine, true)
	case len(args) > 1 && args[0] == "pack" && slices.Contains([]string{"import", "disable", "add-execution", "switch-execution"}, args[1]):
		return catalogCommand(args[1:])
	case len(args) > 1 && args[0] == "pack" && (args[1] == "compile" || args[1] == "conformance" || args[1] == "reference"):
		return packCommand(args[1:])
	case len(args) > 0 && args[0] == "doctor":
		return doctor(args[1:], machine)
	case len(args) >= 2 && args[0] == "bundle" && (args[1] == "verify" || args[1] == "inspect"):
		verifier := generationVerifier
		if len(args) == 5 && args[3] == "--manifest-sha256" && args[4] != "" {
			verifier.ExpectedManifest = args[4]
		} else if len(args) != 3 {
			return nil, errors.New("expected generation directory and optional --manifest-sha256 <digest>")
		}
		root, err := openReference(args[2])
		if err != nil {
			return bundle.Verification{Issues: []string{"generation directory unavailable"}}, err
		}
		defer func() { _ = root.Close() }()
		result := verifier.Verify(root)
		if !result.OK {
			return result, errors.New("verification failed")
		}
		if args[1] == "inspect" {
			out := map[string]any{"ok": true, "generation_id": result.Generation}
			if result.ManifestSHA256 != "" {
				out["run_id"], out["attempt_id"], out["manifest_sha256"] = result.Run, result.Attempt, result.ManifestSHA256
			}
			for _, name := range []string{"bundle", "artifacts", "samples", "result-contract", "qc"} {
				out[name] = json.RawMessage(result.Documents[name+".json"])
			}
			if raw := result.Documents["track-inventory.json"]; raw != nil {
				var sidecar struct {
					Tracks json.RawMessage `json:"tracks"`
				}
				_ = json.Unmarshal(raw, &sidecar)
				out["tracks"] = sidecar.Tracks
			} else {
				out["tracks"] = result.Manifest.Tracks
			}
			return out, nil
		}
		return result, nil
	default:
		c, e := client()
		if e != nil {
			return nil, e
		}
		return c.Command(context.Background(), args)
	}
}

var generationVerifier = bundle.Verifier{Replay: track.Replay, Check: checkHandoff}

// Older publication intents only committed the internal generation
// inventory. In particular G1 could omit the portable Pack header. Keep
// their original recovery checks, including all retained byte digests.
// Standalone readers always require the complete handoff.
var controlVerifier = bundle.Verifier{Replay: track.Replay, Check: func(v bundle.Verification) error {
	var d struct {
		Version string `json:"schema_version"`
	}
	if err := json.Unmarshal(v.Documents["result-contract.json"], &d); err != nil {
		return err
	}
	switch d.Version {
	case "1.6", "1.7", "1.8", "1.9", "1.10", "1.11":
		return checkHandoff(v)
	}
	return nil
}}

func checkHandoff(result bundle.Verification) error {
	var cat struct{ Artifacts []bundle.PruneTarget }
	if json.Unmarshal(result.Documents["artifacts.json"], &cat) != nil {
		return errors.New("invalid catalog")
	}
	ids := map[string]bool{}
	for _, a := range cat.Artifacts {
		file, ok := result.Manifest.Files[a.Path]
		if !ok || !pack.ValidArtifactID(a.ID) || ids[a.ID] || a.File != file {
			return errors.New("invalid handoff artifact")
		}
		ids[a.ID] = true
	}
	if _, err := pack.ParseHandoff(result.Documents["bundle.json"], ids); err != nil {
		return errors.New("invalid handoff")
	}
	raw := result.Documents["track-inventory.json"]
	if raw != nil || len(result.Manifest.Tracks) > 0 {
		if _, err := track.CheckInventory(result.Manifest, result.Generation, raw); err != nil {
			return errors.New("invalid track inventory")
		}
	}
	return nil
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

func doctor(args []string, machine bool) (any, error) {
	flags := flag.NewFlagSet("doctor", flag.ContinueOnError)
	flags.SetOutput(io.Discard)
	roots := make(map[safefs.Role]*string)
	for _, role := range []safefs.Role{safefs.Database, safefs.Work, safefs.Bundle, safefs.Reference} {
		roots[role] = flags.String(strings.ReplaceAll(string(role), "_", "-"), "", "absolute volume root")
	}
	profile := flags.String("recover-profile", "", "reconcile durable intents with this admitted site profile")
	controlDB := flags.Bool("control-db", false, "initialize or verify the admitted control database")
	temp := flags.Bool("temporary-ci", false, "allow temporary CI volumes")
	parent := flags.String("cgroup-parent", "", "delegated cgroup parent")
	strict := flags.Bool("require-cgroup-v2", false, "require atomic cgroup placement")
	if err := flags.Parse(args); err == flag.ErrHelp && len(args) == 1 && (args[0] == "-h" || args[0] == "--help") {
		var usage strings.Builder
		usage.WriteString("helixweave doctor [options] [--json]\n")
		flags.SetOutput(&usage)
		flags.PrintDefaults()
		return helpOutput(usage.String(), machine)
	} else if err != nil || flags.NArg() != 0 {
		return nil, errors.New("invalid doctor arguments")
	}
	d := diagnostics{OK: true, TemporaryCI: *temp, Volumes: map[safefs.Role]volumeReport{}}
	var u unix.Utsname
	if err := unix.Uname(&u); err != nil {
		return nil, err
	}
	d.Kernel = unix.ByteSliceToString(u.Release[:])
	probe, err := unix.Openat2(unix.AT_FDCWD, ".", &unix.OpenHow{Flags: unix.O_PATH | unix.O_DIRECTORY | unix.O_CLOEXEC, Resolve: unix.RESOLVE_BENEATH | unix.RESOLVE_NO_SYMLINKS | unix.RESOLVE_NO_MAGICLINKS | unix.RESOLVE_NO_XDEV})
	d.Openat2 = err == nil
	d.OK = d.Openat2
	if d.Openat2 {
		_ = unix.Close(probe)
	} else if errors.Is(err, unix.ENOSYS) && safefs.LegacyKernel() {
		// Report native support separately from a working legacy walk.
		root, probeErr := safefs.Open(safefs.Reference, "/", safefs.Options{})
		if probeErr == nil {
			d.OK = root.Close() == nil
		}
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
	if (*controlDB || *profile != "") && d.OK {
		root := bound[safefs.Database]
		if root == nil {
			return d, errors.New("control database requires db-root")
		}
		store, e := openStore(context.Background(), root)
		if e != nil {
			d.OK = false
			return d, e
		}
		if *profile != "" {
			driver, svc, err := control(store, bound, *profile)
			e = err
			if e == nil {
				disk := lifecycle.Disk{Work: driver.Work, Control: driver.DB, Results: bound[safefs.Bundle], Verify: verifyAt}
				e = reconcile(context.Background(), store, driver, svc, disk, bound[safefs.Bundle], nil)
			}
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

func client() (*httpapi.Client, error) {
	return httpapi.NewClient(os.Getenv("HELIXWEAVE_URL"), os.Getenv("HELIXWEAVE_TOKEN"))
}
