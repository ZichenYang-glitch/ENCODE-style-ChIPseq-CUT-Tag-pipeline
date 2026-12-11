package httpapi

import (
	"bufio"
	"os"
	"reflect"
	"regexp"
	"strings"
	"testing"
)

func TestS4Inventory(t *testing.T) {
	f, e := os.Open("../../docs/architecture/frontend-and-agent-plugin-v1-spec.md")
	if e != nil {
		t.Fatal(e)
	}
	defer func() { _ = f.Close() }()
	want := map[string]string{}
	section := false
	row := regexp.MustCompile("([A-Z、]+) `(/api/[^`]+)` \\| ([^|]+) \\|")
	agent := regexp.MustCompile("`(POST) (/api/[^`]+)`，operationId `([^\x60]+)`")
	scanner := bufio.NewScanner(f)
	for scanner.Scan() {
		line := scanner.Text()
		if strings.HasPrefix(line, "### 4.1 ") {
			section = true
		}
		if strings.HasPrefix(line, "## 5.") {
			break
		}
		if !section {
			continue
		}
		if hit := row.FindStringSubmatch(line); hit != nil {
			methods, names := strings.Split(hit[1], "、"), strings.Split(hit[3], "、")
			if len(methods) != len(names) {
				t.Fatal(line)
			}
			for i, m := range methods {
				want[m+" "+hit[2]] = strings.Trim(names[i], "`")
			}
		}
		if hit := agent.FindStringSubmatch(line); hit != nil {
			want[hit[1]+" "+hit[2]] = hit[3]
		}
	}
	if e := scanner.Err(); e != nil {
		t.Fatal(e)
	}
	got := map[string]string{}
	paths := map[string]bool{}
	for _, op := range operations {
		got[op.method+" "+op.path] = op.id
		paths[op.path] = true
	}
	if len(paths) != 36 || len(operations) != 41 || !reflect.DeepEqual(got, want) {
		t.Fatalf("methods and paths differ from S4\nactual %v\nspec %v", got, want)
	}
}
