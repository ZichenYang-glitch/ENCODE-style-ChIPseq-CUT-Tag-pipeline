package bundle

import (
	"crypto/sha256"
	"encoding/json"
	"maps"
	"math/big"
	"slices"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type Exclusion struct {
	Sample   string   `json:"sample_id"`
	Evidence []string `json:"evidence_ids"`
}

type Membership struct {
	Role      string      `json:"role"`
	ID        *string     `json:"artifact_id"`
	Published []string    `json:"published"`
	Trim      []Exclusion `json:"excluded_trim"`
	Mapping   []Exclusion `json:"excluded_mapping"`
	Unknown   []string    `json:"unknown"`
}

type sampleColumn struct {
	Column string `json:"column"`
	ID     string `json:"sample_id"`
}

type features map[string]bool

func (ids features) add(id string) error {
	if len(ids) >= 1<<20 || len(id) == 0 || len(id) > 256 || strings.TrimSpace(id) != id || ids[id] {
		return errEvidence
	}
	ids[strings.Clone(id)] = true
	return nil
}

// A fixed-size multiset fingerprint permits different row orders without
// retaining the matrix. IDs are unique independently in each input. Include
// the ID in every term so swapping values between features changes the sum.
type fingerprint struct {
	sum   [32]byte
	count int
}

func (h *fingerprint) add(id, value string) {
	term := sha256.Sum256([]byte(id + "\x00" + value))
	carry := 0
	for i, b := range term {
		carry += int(b) + int(h.sum[i])
		h.sum[i] = byte(carry)
		carry >>= 8
	}
	h.count++
}

// The optional third column binds both kinds of matrix annotations.
// Retain the lookup only while checking this mapping's sample files.
type annotations struct {
	geneByTranscript, nameByGene map[string]string
	transcript, gene             fingerprint
}

func (a *annotations) add(tx, gene, name string) error {
	if prior, ok := a.nameByGene[gene]; ok {
		if prior != name {
			return errEvidence
		}
	} else {
		if name == "" || len(name) > 256 || strings.TrimSpace(name) != name {
			return errEvidence
		}
		a.nameByGene[gene] = name
		a.gene.add(gene, name)
	}
	a.geneByTranscript[tx] = gene
	a.transcript.add(tx, gene)
	return nil
}

type geneSum struct{ tpm, counts big.Rat }

type quantification struct {
	transcriptIDs, geneIDs fingerprint
	genes                  map[string]*fingerprint
	columns                map[string]*fingerprint
	totals                 map[string]string
}

type tables struct {
	root  *safefs.Root
	dir   string
	plan  OutputPlan
	dict  dictionary
	rows  map[source]observation
	files map[source]Artifact
	quant map[source]quantification
	*Analysis
}

func (t *tables) scan(a Artifact, visit func([]string, bool) error) error {
	result, err := t.dict.Formats[a.Profile].scan(t.root, t.dir, a, visit)
	if err == nil {
		t.checks[a.ID] = result
	}
	return err
}

// Release each mapping after its linked quantifications. Only one feature
// set per table and fixed-size fingerprints per owner survive the scan.
func (t *tables) readQuant(link Artifact, artifacts []Artifact) error {
	transcripts, genes := features{}, features{}
	annotated := len(t.dict.Formats[link.Profile].Columns) == 3
	labels := annotations{geneByTranscript: map[string]string{}, nameByGene: map[string]string{}}
	if err := t.scan(link, func(row []string, header bool) error {
		if header {
			return nil
		}
		if err := transcripts.add(row[0]); err != nil {
			return err
		}
		if !genes[row[1]] && genes.add(row[1]) != nil {
			return errEvidence
		}
		if annotated {
			return labels.add(row[0], row[1], row[2])
		}
		return nil
	}); err != nil {
		return err
	}
	for _, a := range artifacts {
		if t.dict.Roles[a.Role].Mapping.value != link.Role {
			continue
		}
		f := t.dict.Formats[a.Profile]
		allowed := transcripts
		if f.Entity == "gene" {
			allowed = genes
		}
		seen := features{}
		total := new(big.Rat)
		sums := map[string]*geneSum{}
		q := quantification{columns: map[string]*fingerprint{"bp": {}, "tpm": {}, "estimated_count": {}}}
		err := t.scan(a, func(row []string, header bool) error {
			if header {
				return nil
			}
			if !allowed[row[0]] || seen.add(row[0]) != nil {
				return errEvidence
			}
			var sum *geneSum
			if annotated {
				gene := labels.geneByTranscript[row[0]]
				sum = sums[gene]
				if sum == nil {
					sum = &geneSum{}
					sums[gene] = sum
				}
			}
			for i := 1; i < 5; i++ {
				value, ok := number(row[i], false, i == 1)
				if !ok {
					return errEvidence
				}
				if i > 1 {
					q.columns[f.Columns[i].Unit].add(row[0], value)
				}
				if i == 4 {
					n, _ := new(big.Rat).SetString(value)
					total.Add(total, n)
					if annotated {
						sum.counts.Add(&sum.counts, n)
					}
				} else if annotated && i == 3 {
					n, _ := new(big.Rat).SetString(value)
					sum.tpm.Add(&sum.tpm, n)
				}
			}
			return nil
		})
		if err != nil {
			return err
		}
		if annotated {
			if len(seen) != len(transcripts) {
				return errEvidence
			}
			q.transcriptIDs, q.geneIDs = labels.transcript, labels.gene
			q.genes = map[string]*fingerprint{"tpm": {}, "estimated_count": {}}
			// Each summand has at most twelve decimal places. Addition is exact.
			for gene, sum := range sums {
				q.genes["estimated_count"].add(gene, decimalText(&sum.counts))
				q.genes["tpm"].add(gene, decimalText(&sum.tpm))
			}
		}
		q.totals = map[string]string{"estimated_count": decimalText(total)}
		t.quant[source{a.Role, a.Scope.ID}] = q
		columns := []map[string]string{}
		for _, c := range f.Columns {
			columns = append(columns, map[string]string{"name": c.Name, "type": c.Type, "unit": c.Unit})
		}
		t.details[a.ID], _ = json.Marshal(map[string]any{"columns": columns, "tx2gene_artifact_id": link.ID})
	}
	return nil
}

func (t *tables) readMatrix(a Artifact, m *Membership, rule *matrixRule) error {
	f := t.dict.Formats[a.Profile]
	n := len(f.Columns)
	cols := []sampleColumn{}
	ids := features{}
	var observed []fingerprint
	var labels fingerprint
	annotated := t.dict.annotated
	err := t.scan(a, func(row []string, header bool) error {
		if header {
			if len(row) == n {
				return errEvidence
			}
			annotations := slices.Clone(row[:n])
			for _, name := range annotations {
				if t.plan.byScope["sample"][name] != "" {
					return errEvidence
				}
			}
			for _, name := range row[n:] {
				owner, ok := t.plan.byScope["sample"][name]
				if !ok {
					return errEvidence
				}
				cols = append(cols, sampleColumn{name, owner})
				m.Published = append(m.Published, owner)
			}
			t.details[a.ID], _ = json.Marshal(map[string]any{"id_column": row[0], "annotation_columns": annotations, "feature_id_policy": "preserve", "sample_columns": cols})
			observed = make([]fingerprint, len(cols))
			return nil
		}
		if ids.add(row[0]) != nil {
			return errEvidence
		}
		if annotated {
			labels.add(row[0], row[1])
		}
		for i, cell := range row[n:] {
			value, ok := number(cell, false, f.Unit == "integer_count")
			if !ok {
				return errEvidence
			}
			if rule.Quant != "" {
				observed[i].add(row[0], value)
			}
		}
		return nil
	})
	if err != nil {
		return err
	}
	if rule.Quant != "" {
		for i, col := range cols {
			q := t.quant[source{rule.Quant, col.ID}]
			want, annotations := q.columns[f.Unit], q.transcriptIDs
			if rule.SumByGene.value {
				want, annotations = q.genes[f.Unit], q.geneIDs
			}
			if want == nil || *want != observed[i] || annotated && labels != annotations {
				return errEvidence
			}
		}
	}
	return nil
}

func (f filter) limit(p OutputPlan, mapping bool) (*big.Rat, bool) {
	raw := p.selection.Config[f.Threshold]
	if raw.Kind() != '0' {
		return nil, false
	}
	value, ok := number(string(raw), false, !mapping)
	if !ok {
		return nil, false
	}
	n, _ := new(big.Rat).SetString(value)
	if mapping {
		n.Quo(n, big.NewRat(100, 1))
		if n.Cmp(big.NewRat(1, 1)) > 0 {
			return nil, false
		}
	}
	return n, true
}

func (t *tables) observed(f *filter, id string) string {
	if f == nil {
		return ""
	}
	metric := t.dict.Metrics[f.Metric]
	return t.rows[source{metric.Role, id}].values[metric.Column]
}

// Check an entire stage against its own source and frozen threshold.
// A required notice is still evidence when its matrix is switched off.
func (t *tables) classify(f *filter, mapping bool) (map[string]Exclusion, error) {
	if f == nil {
		return nil, nil
	}
	metric := t.dict.Metrics[f.Metric]
	r := t.dict.Roles[metric.Role]
	cols := t.dict.Formats[r.Profile].Columns
	i := slices.IndexFunc(cols, func(c column) bool { return c.Name == metric.Column })
	limit, ok := f.limit(t.plan, mapping)
	if !ok || i < 0 {
		return nil, errEvidence
	}
	notice := t.files[source{f.Notice, ""}]
	if f.Notice != "" && notice.ID == "" {
		return nil, errEvidence
	}
	low := map[string]Exclusion{}
	for _, o := range t.plan.Owners {
		id := o.ID
		observed := t.observed(f, id)
		witness := source{r.Witness.value, id}
		below, warn := false, false
		if observed != "" {
			var got *big.Rat
			if mapping {
				got, _ = quotient(t.rows[witness].values, cols[i])
			} else {
				got, _ = new(big.Rat).SetString(observed)
			}
			if got == nil || got.Sign() < 0 {
				return nil, errEvidence
			}
			cmp := got.Cmp(limit)
			below, warn = cmp < 0, cmp < 0 || !mapping && cmp == 0
		}
		if f.Notice != "" {
			row := t.rows[source{f.Notice, id}].values
			if (row != nil) != warn || warn && row[t.dict.Formats[notice.Profile].Columns[1].Name] != observed {
				return nil, errEvidence
			}
		}
		if below {
			ids := []string{t.files[source{metric.Role, ""}].ID, t.files[witness].ID}
			if f.Notice != "" {
				ids = append(ids, notice.ID)
			}
			low[id] = Exclusion{id, ids}
		}
	}
	return low, nil
}

func (t *tables) reconcile(role string, rule *matrixRule, trim, mapping map[string]Exclusion) error {
	m := Membership{Role: role, Published: []string{}, Trim: []Exclusion{}, Mapping: []Exclusion{}, Unknown: []string{}}
	if a, ok := t.files[source{role, ""}]; ok {
		m.ID = &a.ID
		if err := t.readMatrix(a, &m, rule); err != nil {
			return err
		}
	}
	for _, o := range t.plan.Owners {
		x, trimmed := trim[o.ID]
		y, unmapped := mapping[o.ID]
		present := slices.Contains(m.Published, o.ID)
		switch {
		case trimmed:
			if present || unmapped || t.observed(rule.Mapping, o.ID) != "" || rule.Quant != "" && t.files[source{rule.Quant, o.ID}].ID != "" {
				return errEvidence
			}
			m.Trim = append(m.Trim, x)
		case present:
			// Low mapping can be a warning on a route that retains this column.
		case unmapped && (rule.Trim == nil || t.observed(rule.Trim, o.ID) != ""):
			m.Mapping = append(m.Mapping, y)
		default:
			m.Unknown = append(m.Unknown, o.ID)
		}
	}
	t.Membership = append(t.Membership, m)
	if len(m.Unknown) > 0 || m.ID == nil && len(m.Trim) != len(t.plan.Owners) {
		return errEvidence
	}
	return nil
}

func (a *Analysis) readTables(d dictionary, root *safefs.Root, dir string, artifacts []Artifact, plan OutputPlan, rows map[source]observation, bindings map[string]binding) error {
	a.Membership = []Membership{}
	a.details = map[string]json.RawMessage{}
	t := tables{root, dir, plan, d, rows, map[source]Artifact{}, map[source]quantification{}, a}
	for _, item := range artifacts {
		t.files[source{item.Role, item.Scope.ID}] = item
		switch d.Formats[item.Profile].Reader {
		case "bedpe":
			if err := t.countBEDPE(item); err != nil {
				return err
			}
		case "tx2gene":
			if err := t.readQuant(item, artifacts); err != nil {
				return err
			}
		}
	}
	for _, item := range artifacts {
		if d.Formats[item.Profile].Reader == "multiqc" {
			if err := t.summary(item, bindings[item.Role]); err != nil {
				return err
			}
		}
	}
	for _, role := range slices.Sorted(maps.Keys(d.Roles)) {
		r := d.Roles[role]
		rule := r.Matrix.value
		if rule == nil {
			continue
		}
		trim, err := t.classify(rule.Trim, false)
		if err != nil {
			return err
		}
		mapping, err := t.classify(rule.Mapping, true)
		if err != nil {
			return err
		}
		// Only active matrices contribute membership, even if optional
		// and absent. Their required notices were checked independently.
		if member, active := plan.fixed[r.Glob.value]; active && member.Role == role {
			if (len(a.Membership)+1)*len(plan.Owners) > 65536 {
				return errEvidence
			}
			if err := t.reconcile(role, rule, trim, mapping); err != nil {
				return err
			}
		}
	}
	return nil
}
