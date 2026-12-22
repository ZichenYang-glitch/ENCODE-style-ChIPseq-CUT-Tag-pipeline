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
	"reflect"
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
	Tracks  json.RawMessage `json:"tracks,omitempty"`
}

func (m *Manifest) UnmarshalJSON(b []byte) error {
	type wire Manifest
	if !decodeDocument(b, (*wire)(m)) {
		return errors.New("invalid manifest")
	}
	return nil
}

type header struct {
	Pack struct {
		Lock string `json:"lock_sha256"`
		Tier string `json:"qualification_tier"`
	} `json:"pack"`
	Kind       string          `json:"kind"`
	Version    string          `json:"schema_version"`
	Run        string          `json:"run_id"`
	Attempt    string          `json:"attempt_id"`
	Generation string          `json:"generation_id"`
	Documents  map[string]File `json:"documents"`
	Reference  json.RawMessage `json:"reference"`
	Handoffs   json.RawMessage `json:"handoffs"`
}
type Verification struct {
	Run            string            `json:"run_id,omitempty"`
	Attempt        string            `json:"attempt_id,omitempty"`
	ManifestSHA256 string            `json:"manifest_sha256,omitempty"`
	OK             bool              `json:"ok"`
	Generation     string            `json:"generation_id,omitempty"`
	Issues         []string          `json:"issues"`
	Manifest       Manifest          `json:"-"`
	Documents      map[string][]byte `json:"-"`

	RecoveryRequiresHandoff bool `json:"-"`
}

var required = []string{"artifacts.json", "samples.json", "qc.json", "result-contract.json"}
var identifier = regexp.MustCompile(`^[A-Za-z0-9][A-Za-z0-9_.-]{0,127}$`)
var windowsPath = regexp.MustCompile(`^[A-Za-z]:[/\\]`)
var fieldName = regexp.MustCompile(`^[a-z0-9_.-]+$`)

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
func checkJSON(data []byte) error { return CheckMetadata(data, 128, false) }

// CheckMetadata applies the common metadata restrictions. Track inventories
// also reserve case-insensitive aliases and have a smaller depth budget.
func CheckMetadata(data []byte, limit int, lowerKeys bool) error {
	if !utf8.Valid(data) || !json.Valid(data) {
		return errors.New("invalid JSON")
	}
	dec := json.NewDecoder(bytes.NewReader(data))
	dec.UseNumber()
	var visit func(int) error
	visit = func(depth int) error {
		if depth > limit {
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
					if seen[s] || lowerKeys && !fieldName.MatchString(s) || strings.HasPrefix(s, "/") || strings.Contains(s, "\\") || windowsPath.MatchString(s) {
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

// Verifier is wired by the command. The archive reader never runs a Pack
// or loads a converter from a generation.
type Verifier struct {
	// ExpectedManifest optionally binds an offline copy to a separately
	// retained handoff receipt, even if another copy is internally valid.
	ExpectedManifest string
	Replay           func(Track, []byte, bool) (Track, error)
	Check            func(Verification) error
}

func (v Verifier) Verify(root *safefs.Root) Verification { return v.inventory(root, ".", "", "", nil) }
func (v Verifier) inventory(root *safefs.Root, dir, run, g string, pruned map[string]bool) Verification {
	result := Verification{Issues: []string{}}
	var h header
	var m Manifest
	raw, err := read(root, path.Join(dir, "manifest.json"), 32<<20)
	if err == nil && v.ExpectedManifest != "" {
		sum := sha256.Sum256(raw)
		if hex.EncodeToString(sum[:]) != v.ExpectedManifest {
			result.Issues = append(result.Issues, "digest mismatch manifest.json")
			return result
		}
	}
	if err != nil || checkJSON(raw) != nil || json.Unmarshal(raw, &m) != nil || m.Version != "1.0" || len(m.Files) == 0 {
		result.Issues = append(result.Issues, "invalid manifest")
		return result
	}
	result.Manifest = m
	result.Documents = map[string][]byte{}
	for _, name := range append(slices.Clone(required), "bundle.json", "lock.json", "track-inventory.json") {
		file, ok := m.Files[name]
		if !ok {
			if name != "track-inventory.json" {
				result.Issues = append(result.Issues, "missing manifest member "+name)
			}
			continue
		}
		b, err := read(root, path.Join(dir, name), 32<<20)
		got, e := digest(bytes.NewReader(b))
		if err != nil || e != nil || got != file {
			result.Issues = append(result.Issues, "digest mismatch "+name)
		} else if CheckMetadata(b, 128, name == "lock.json" || name == "bundle.json") != nil {
			result.Issues = append(result.Issues, "invalid document "+name)
		}
		result.Documents[name] = b
	}
	if err := json.Unmarshal(result.Documents["bundle.json"], &h); err != nil || h.Kind != "BundleHandoff" || h.Version != "1.0" || !identifier.MatchString(h.Run) || !identifier.MatchString(h.Attempt) || !identifier.MatchString(h.Generation) || run != "" && h.Run != run || g != "" && h.Generation != g {
		result.Issues = append(result.Issues, "invalid bundle identity")
	} else {
		result.Generation = h.Generation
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
		if _, checked := result.Documents[name]; checked {
			continue
		}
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
	err = walk(root, dir, func(name string) error {
		name = strings.TrimPrefix(name, strings.TrimSuffix(dir, "/")+"/")
		if _, ok := m.Files[name]; !ok && name != "manifest.json" {
			return errors.New("unlisted member")
		}
		return nil
	})
	if err != nil {
		result.Issues = append(result.Issues, "invalid inventory tree")
	}
	if len(result.Issues) == 0 && !v.verifyResults(root, dir, h, &result, pruned) {
		result.Issues = append(result.Issues, "invalid result evidence")
	}
	if len(result.Issues) == 0 && v.Check != nil {
		if err := v.Check(result); err != nil {
			result.Issues = append(result.Issues, err.Error())
		}
	}
	slices.Sort(result.Issues)
	result.OK = len(result.Issues) == 0
	// A matching manifest alone cannot attest to an incomplete copy.
	if result.OK && v.ExpectedManifest != "" {
		result.Run, result.Attempt, result.ManifestSHA256 = h.Run, h.Attempt, v.ExpectedManifest
	}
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

// Dispatch only after the manifest, handoff documents and member bytes agree.
// A control-verified tombstone can stand in for a pruned file during reindex,
// never during standalone verification.
func (v Verifier) verifyResults(root *safefs.Root, dir string, h header, result *Verification, pruned map[string]bool) bool {
	manifest, docs := result.Manifest, result.Documents
	var lock struct {
		Execution struct {
			Engine  json.RawMessage `json:"engine_kind"`
			Source  json.RawMessage `json:"source"`
			Session json.RawMessage `json:"engine_session_sha256"`
			Cache   struct {
				Trace json.RawMessage `json:"parent_trace_sha256"`
				Keys  json.RawMessage `json:"reused_task_sha256"`
			} `json:"cache"`
		} `json:"execution"`
		Trace      json.RawMessage `json:"trace"`
		Validator  json.RawMessage `json:"table_validator_sha256"`
		Delivery   json.RawMessage `json:"delivery_sha256"`
		QCResult   json.RawMessage `json:"qc_hook_result_sha256"`
		Pack       json.RawMessage `json:"pack_lock_sha256"`
		Version    json.RawMessage `json:"schema_version"`
		Run        string          `json:"run_id"`
		Attempt    string          `json:"attempt_id"`
		Generation string          `json:"generation"`
		Evidence   json.RawMessage `json:"evidence"`
		Dictionary json.RawMessage `json:"result_contract_sha256"`
	}
	files := manifest.Files
	_, sidecar := files["track-inventory.json"]
	inline := manifest.Tracks
	if inline != nil && (sidecar || inline[0] != '[') {
		return false
	}
	raw := docs["result-contract.json"]
	var d dictionary
	if !d.decode(raw) || json.Unmarshal(docs["lock.json"], &lock) != nil {
		return false
	}
	// Nextflow contracts require the portable header even without delivery declarations.
	result.RecoveryRequiresHandoff = d.delivery() || d.nextflowContract()
	if d.Source.present != (lock.Execution.Source != nil) || d.Processes.present != (string(lock.Version) == "6") ||
		d.InternalImages.present != (string(lock.Version) == "7") {
		return false
	}
	if (d.Version == "1.7") != (string(lock.Version) == "5") {
		return false
	}
	if d.fileDelivery() && (string(lock.Version) != "1" || string(lock.Execution.Engine) != `"custom"` && string(lock.Execution.Engine) != `"snakemake"`) {
		return false
	}
	if (d.delivery() && d.tables()) != (lock.Delivery != nil) || d.tableDelivery() != (string(lock.Version) == "4") {
		return false
	}
	if d.tables() != (lock.Validator != nil) || !d.tables() && string(lock.Version) == "3" {
		return false
	}
	if !d.traced() && !d.tables() && (lock.Trace != nil || lock.QCResult != nil || lock.Pack != nil || string(lock.Version) == "2" ||
		lock.Execution.Session != nil || lock.Execution.Cache.Trace != nil || lock.Execution.Cache.Keys != nil) {
		return false
	}
	var s samples
	if !decodeDocument(docs["samples.json"], &s) || d.named() != (lock.Evidence != nil) {
		return false
	}
	plan, e := d.plan(s)
	if e != nil {
		return false
	}
	if d.QCFormat() == QCLegacy {
		return lock.Dictionary == nil && d.legacyRecords(docs)
	}
	var sha string
	if inline == nil || json.Unmarshal(lock.Dictionary, &sha) != nil || sha != files["result-contract.json"].SHA256 ||
		lock.Run != h.Run || lock.Attempt != h.Attempt || lock.Generation != h.Generation {
		return false
	}
	var cat struct {
		Artifacts  []Artifact              `json:"artifacts"`
		Membership planField[[]Membership] `json:"matrix_membership,omitempty"`
	}
	var qc struct {
		Kind    string        `json:"kind"`
		Version string        `json:"schema_version"`
		Metrics []Measurement `json:"metrics"`
	}
	if !decodeDocument(docs["artifacts.json"], &cat) || !decodeDocument(docs["qc.json"], &qc) {
		return false
	}
	if (d.traced() || d.tables()) && !d.verifyTrace(docs["lock.json"], h, plan, cat.Artifacts, manifest) {
		return false
	}
	if d.tables() != cat.Membership.present {
		return false
	}
	omitted := map[string]bool{}
	originals := map[string]bool{}
	for _, a := range cat.Artifacts {
		if f, ok := files[a.Path]; !ok || f != a.File {
			return false
		}
		originals[a.Path] = true
		omitted[a.ID] = pruned[a.Path]
		if omitted[a.ID] && d.delivery() && !d.prunable(a.Role) {
			return false
		}
	}
	for name := range files {
		if _, doc := docs[name]; !doc && !originals[name] && (d.fileDelivery() || !strings.HasPrefix(name, "tracks/")) {
			return false
		}
	}
	qc.Metrics = slices.DeleteFunc(qc.Metrics, func(m Measurement) bool {
		return len(m.Sources) == 1 && omitted[m.Sources[0]]
	})
	analysis, err := d.inspect(root, dir, cat.Artifacts, plan, omitted)
	if err != nil || !reflect.DeepEqual(analysis.Membership, cat.Membership.value) || d.named() && !analysis.verifyProofs(lock.Evidence, h, plan, cat.Artifacts) {
		return false
	}
	if d.delivery() {
		for _, name := range []string{"artifacts.json", "samples.json", "qc.json", "bundle.json"} {
			if len(docs[name]) > 16<<20 {
				return false
			}
		}
		expected, _ := json.Marshal(analysis.Handoffs)
		if !bytes.Equal(expected, h.Handoffs) || !plan.selection.matchesReference(h.Reference) || !v.tracks(root, dir, h.Generation, manifest, analysis.Tracks, omitted) {
			return false
		}
	}
	measured := analysis.Metrics
	if qc.Kind != "QC" || qc.Version != "1.0" || len(qc.Metrics) != len(measured) {
		return false
	}
	// Only a qualified QC Hook can replace an unclassified observation.
	// For 1.5 verifyTrace has checked its declaration and the entire result.
	if h.Pack.Tier == "qualified" && (!d.tables() || d.Validation.value.QCHook.present) {
		for i, m := range qc.Metrics {
			if m.Status == "measured" && slices.Contains([]string{"pass", "warning", "fail"}, m.Flag) {
				qc.Metrics[i].Flag = "unclassified"
			}
		}
	}
	return reflect.DeepEqual(measured, qc.Metrics)
}
