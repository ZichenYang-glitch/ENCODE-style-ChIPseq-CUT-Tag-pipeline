package hook

import (
	"context"
	"encoding/json"
	"io/fs"
	"os"
	"os/exec"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
)

type snapshot struct {
	Response []byte
	Files    map[string][]byte
}

// Collect runs as the OCI init process. Only the interpreter receives the
// request. After it exits, its private tmpfs views have no remaining writer.
func Collect(args []string) int {
	if len(args) < 2 {
		return 2
	}
	ctx, cancel := context.WithCancel(context.Background())
	defer cancel()
	out := &capped{max: 1 << 20, cancel: cancel}
	cmd := exec.CommandContext(ctx, "/launch", append([]string{"__hook_filter"}, args[1:]...)...)
	cmd.Stdin, cmd.Stdout, cmd.Stderr = os.Stdin, out, os.Stderr
	err := cmd.Run()
	if out.exceeded {
		return 4
	}
	if err != nil {
		if cmd.ProcessState != nil && cmd.ProcessState.ExitCode() > 0 {
			return cmd.ProcessState.ExitCode()
		}
		return 3
	}
	export := snapshot{Response: out.buf.Bytes()}
	views := strings.Split(args[0], ",")
	if slices.Contains(views, "response") {
		if len(export.Response) != 0 {
			return 3
		}
		export.Response, err = regularBytes("response/result.json", 16<<20)
		if err != nil {
			return 3
		}
	}
	for _, area := range []string{"plan", "results"} {
		if !slices.Contains(views, area) {
			continue
		}
		limit := int64(2 << 20)
		if area == "results" {
			limit = 16 << 20
		}
		export.Files = map[string][]byte{}
		remaining := int64(16 << 20)
		err = fs.WalkDir(os.DirFS("."), area, func(name string, d fs.DirEntry, err error) error {
			if err != nil || d.IsDir() {
				return err
			}
			if len(export.Files) >= 256 || !pack.ReferencePath(name) {
				return fs.ErrInvalid
			}
			b, err := regularBytes(name, min(remaining, limit))
			if err == nil {
				export.Files[name] = b
				remaining -= int64(len(b))
			}
			return err
		})
		if err != nil {
			return 4
		}
	}
	if json.NewEncoder(os.Stdout).Encode(export) != nil {
		return 3
	}
	return 0
}

func regularBytes(name string, limit int64) ([]byte, error) {
	st, err := os.Lstat(name)
	if err != nil || !st.Mode().IsRegular() || st.Size() > limit {
		return nil, fs.ErrInvalid
	}
	return os.ReadFile(name)
}
