// Package bundle seals and checks the byte inventory of an immutable generation.
// Pack-specific scientific checks belong to the Pack compiler and extractors.
package bundle

import (
	"bytes"
	"crypto/sha256"
	"encoding/hex"
	"encoding/json"
	"errors"
	"io"
	"io/fs"
	"path"
	"regexp"
	"slices"
	"strings"
	"unicode/utf8"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type File struct {
	SHA256 string `json:"sha256"`
	Size   int64  `json:"size_bytes"`
}
type Manifest struct {
	Version string          `json:"schema_version"`
	Files   map[string]File `json:"files"`
}
type header struct {
	Kind       string          `json:"kind"`
	Version    string          `json:"schema_version"`
	Run        string          `json:"run_id"`
	Attempt    string          `json:"attempt_id"`
	Generation string          `json:"generation_id"`
	Documents  map[string]File `json:"documents"`
}
type Verification struct {
	OK         bool     `json:"ok"`
	Generation string   `json:"generation_id,omitempty"`
	Issues     []string `json:"issues"`
}

var required = []string{"artifacts.json", "samples.json", "qc.json", "result-contract.json"}
var identifier = regexp.MustCompile(`^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$`)
var windowsPath = regexp.MustCompile(`^[A-Za-z]:[/\\]`)

func validPath(s string) bool { return safefs.Valid(s) && !windowsPath.MatchString(s) }

func read(root *safefs.Root, name string, limit int64) ([]byte, error) {
	f, err := root.Read(name)
	if err != nil {
		return nil, err
	}
	defer func() { _ = f.Close() }()
	b, err := io.ReadAll(io.LimitReader(f, limit+1))
	if int64(len(b)) > limit {
		return nil, errors.New("metadata too large")
	}
	return b, err
}
func digest(r io.Reader) (File, error) {
	h := sha256.New()
	size, err := io.Copy(h, r)
	return File{hex.EncodeToString(h.Sum(nil)), size}, err
}

// Validate keys before unmarshalling: encoding/json otherwise silently accepts duplicates.
func checkJSON(data []byte) error {
	if !utf8.Valid(data) || !json.Valid(data) {
		return errors.New("invalid JSON")
	}
	dec := json.NewDecoder(bytes.NewReader(data))
	dec.UseNumber()
	var visit func(int) error
	visit = func(depth int) error {
		if depth > 128 {
			return errors.New("metadata too deeply nested")
		}
		token, err := dec.Token()
		if err != nil {
			return err
		}
		switch v := token.(type) {
		case string:
			if strings.HasPrefix(v, "/") || strings.HasPrefix(v, "\\") || strings.HasPrefix(strings.ToLower(v), "file:") || windowsPath.MatchString(v) {
				return errors.New("absolute path in metadata")
			}
		case json.Delim:
			seen := map[string]bool{}
			for dec.More() {
				if v == '{' {
					key, err := dec.Token()
					if err != nil {
						return err
					}
					s := key.(string)
					if seen[s] || strings.HasPrefix(s, "/") || strings.Contains(s, "\\") || windowsPath.MatchString(s) {
						return errors.New("invalid or duplicate metadata key")
					}
					seen[s] = true
				}
				if err := visit(depth + 1); err != nil {
					return err
				}
			}
			_, err = dec.Token()
			return err
		}
		return nil
	}
	return visit(0)
}
func checkedDocument(root *safefs.Root, name string) error {
	b, err := read(root, name, 32<<20)
	if err != nil {
		return err
	}
	return checkJSON(b)
}
func metadata(root *safefs.Root, name string, dst any) error {
	b, err := read(root, name, 32<<20)
	if err != nil {
		return err
	}
	if err = checkJSON(b); err != nil {
		return err
	}
	return json.Unmarshal(b, dst)
}

func walk(root *safefs.Root, dir string, visit func(string) error) error {
	f, err := root.Directory(dir)
	if err != nil {
		return err
	}
	entries, err := f.ReadDir(-1)
	_ = f.Close()
	if err != nil {
		return err
	}
	for _, entry := range entries {
		name := path.Join(dir, entry.Name())
		if entry.IsDir() {
			err = walk(root, name, visit)
		} else if entry.Type().IsRegular() {
			err = visit(name)
		} else {
			err = errors.New("non-regular member")
		}
		if err != nil {
			return err
		}
	}
	return nil
}

// Verify checks a standalone generation directory, including unlisted entries.
func Verify(root *safefs.Root) Verification { return verify(root, ".", "", "") }
func verify(root *safefs.Root, dir, run, g string) Verification {
	return verifyInventory(root, dir, run, g, nil)
}
func verifyInventory(root *safefs.Root, dir, run, g string, pruned map[string]bool) Verification {
	result := Verification{Issues: []string{}}
	var h header
	var m Manifest
	if err := metadata(root, path.Join(dir, "manifest.json"), &m); err != nil || m.Version != "1.0" || len(m.Files) == 0 {
		result.Issues = append(result.Issues, "invalid manifest")
		return result
	}
	if err := metadata(root, path.Join(dir, "bundle.json"), &h); err != nil || h.Kind != "BundleHandoff" || h.Version != "1.0" || !identifier.MatchString(h.Run) || !identifier.MatchString(h.Attempt) || !identifier.MatchString(h.Generation) || run != "" && h.Run != run || g != "" && h.Generation != g {
		result.Issues = append(result.Issues, "invalid bundle identity")
	} else {
		result.Generation = h.Generation
	}
	for _, name := range append(slices.Clone(required), "bundle.json", "lock.json") {
		if name != "bundle.json" && checkedDocument(root, path.Join(dir, name)) != nil {
			result.Issues = append(result.Issues, "invalid document "+name)
		}
		if _, ok := m.Files[name]; !ok {
			result.Issues = append(result.Issues, "missing manifest member "+name)
		}
	}
	if len(h.Documents) != len(required) {
		result.Issues = append(result.Issues, "invalid document set")
	}
	for _, name := range required {
		doc, ok := h.Documents[name]
		if !ok || doc != m.Files[name] {
			result.Issues = append(result.Issues, "document digest mismatch "+name)
		}
	}
	for name, expected := range m.Files {
		if !validPath(name) || name == "manifest.json" {
			result.Issues = append(result.Issues, "invalid manifest path")
			continue
		}
		f, err := root.Read(path.Join(dir, name))
		if pruned[name] && missing(err) {
			continue
		}
		if err != nil {
			result.Issues = append(result.Issues, "unreadable member "+name)
			continue
		}
		got, err := digest(f)
		_ = f.Close()
		if err != nil || got != expected || pruned[name] {
			result.Issues = append(result.Issues, "digest mismatch "+name)
		}
	}
	err := walk(root, dir, func(name string) error {
		name = strings.TrimPrefix(name, strings.TrimSuffix(dir, "/")+"/")
		if _, ok := m.Files[name]; !ok && name != "manifest.json" {
			return errors.New("unlisted member")
		}
		return nil
	})
	if err != nil {
		result.Issues = append(result.Issues, "invalid inventory tree")
	}
	slices.Sort(result.Issues)
	result.OK = len(result.Issues) == 0
	return result
}

func writeJSON(root *safefs.Root, name string, obj any) error {
	b, err := json.Marshal(obj)
	if err != nil {
		return err
	}
	return root.Write(name, bytes.NewReader(b), false)
}
func missing(err error) bool { return errors.Is(err, fs.ErrNotExist) }
