package runner

import (
	json "encoding/json/v2"
	"errors"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

type fileCapture struct {
	Version int                        `json:"schema_version"`
	Driver  string                     `json:"driver"`
	Attempt string                     `json:"attempt_id"`
	Inputs  string                     `json:"inputs_sha256"`
	Exit    *int                       `json:"exit"`
	Drained bool                       `json:"drained"`
	Files   map[string]fileObservation `json:"files"`
}

type fileObservation struct {
	capturedFile
	Completion *struct {
		MetadataSHA string      `json:"metadata_sha256"`
		Events      snakeEvents `json:"events"`
	} `json:"snakemake,omitempty"`
}

// ReplayFiles consumes only the portable observations of a completed test
// run. The supervisor's native metadata and host file stamps stay private.
func (f FixtureRecording) ReplayFiles(root *safefs.Root, inputs, driver string) (map[string][]byte, error) {
	invalid := errors.New("invalid file fixture receipt")
	if !ID.MatchString(f.Attempt) || !SHA.MatchString(f.Receipt) || (driver != "custom" && driver != "snakemake") {
		return nil, invalid
	}
	base := "recording/" + f.Attempt + "/"
	raw, err := pack.Read(root, base+"receipt.json", 2<<20)
	var c fileCapture
	if err != nil || pack.Digest(raw) != f.Receipt || json.Unmarshal(raw, &c, json.RejectUnknownMembers(true)) != nil ||
		c.Version != 1 || c.Driver != driver || c.Attempt != f.Attempt || c.Exit == nil || *c.Exit != 0 || !c.Drained {
		return nil, invalid
	}
	if inputs != c.Inputs || !SHA.MatchString(inputs) {
		return nil, errors.New("recorded file inputs differ")
	}
	names, err := outputNames(root, base+"files/")
	if err != nil || len(names) == 0 || len(names) > 256 || len(names) != len(c.Files) {
		return nil, errors.New("incomplete recorded file inventory")
	}
	files := map[string][]byte{}
	budget := int64(16 << 20)
	for _, name := range names {
		want := c.Files[name]
		done := want.Completion
		if (driver == "snakemake") != (done != nil) || done != nil && (!SHA.MatchString(done.MetadataSHA) || !done.Events.complete()) {
			return nil, errors.New("invalid recorded completion")
		}
		b, err := readCaptured(root, base+"files/"+name, want.capturedFile, budget)
		if err != nil {
			return nil, err
		}
		budget -= int64(len(b))
		files["results/"+name] = b
	}
	return files, nil
}
