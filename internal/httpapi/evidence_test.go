package httpapi

import (
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"testing"

	"github.com/ZichenYang-glitch/helixweave/internal/run"
)

type logVolume struct {
	run.Volume
	dir string
}

func (v logVolume) Read(name string) (*os.File, error) { return os.OpenInRoot(v.dir, name) }

func TestNextflowLogSessionAcrossPages(t *testing.T) {
	root := logVolume{dir: t.TempDir()}
	base := filepath.Join(root.dir, "runs/r/attempts/a")
	if err := os.MkdirAll(base, 0700); err != nil {
		t.Fatal(err)
	}
	const uuid = "10b1aeb9-1a4a-4dec-b9e6-ce1a87d40006"
	prefix := "first " + uuid + "\n"
	// Split the middle UUID across the raw page boundary, without
	// exposing either fragment or losing a neighbouring safe line.
	prefix += strings.Repeat("x", (32<<10)-len(prefix)-15) + "\n"
	log := prefix + uuid + "\nnext line\ntail " + strings.ToUpper(uuid) + "\n"
	s := server{Config: Config{Executor: &run.Executor{Disk: run.Disk{Work: root}}}}
	i := run.Intent{Engine: "nextflow"}
	i.Run, i.Attempt = "r", "a"
	for _, stream := range []string{"engine.log", "stdout", "stderr"} {
		if err := os.WriteFile(filepath.Join(base, stream), []byte(log), 0600); err != nil {
			t.Fatal(err)
		}
		page := func(offset int64, tail string) (object, string) {
			t.Helper()
			v, e := s.logPage(t.Context(), i, stream, offset, tail)
			if e != nil {
				t.Fatal(e)
			}
			result := v["text"].(string)
			chunks := v["chunks"].([]object)
			if len(chunks) != 1 || chunks[0]["text"] != result || strings.Contains(strings.ToLower(result), uuid[:8]) || strings.Contains(strings.ToLower(result), uuid[24:]) {
				t.Fatal("unredacted chunk or text", stream)
			}
			return v, result
		}
		a, first := page(0, "")
		cursor, e := strconv.ParseInt(a["next_cursor"].(string), 10, 64)
		if e != nil || cursor != int64(len(prefix)) || !strings.Contains(first, "first [redacted]") {
			t.Fatal("bad cursor or first page", e)
		}
		b, last := page(cursor, "")
		if b["complete"] != true || last != "[redacted]\nnext line\ntail [redacted]\n" {
			t.Fatal("second page")
		}
		if _, text := page(0, "1"); text != "tail [redacted]\n" {
			t.Fatal("tail")
		}
		if _, text := page(cursor+10, ""); text != "next line\ntail [redacted]\n" {
			t.Fatal("mid-session cursor")
		}
	}
}
