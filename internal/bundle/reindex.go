package bundle

import (
	"bytes"
	"errors"
)

// VerifyRetained checks the publication seal and every retained member under
// a generation pin. A missing artifact needs matching SQL and on-disk tombstones.
func (p *Pin) VerifyRetained(previous, expected string, claims map[string]string) error {
	s, g := p.store, p.generation
	if _, err := p.guard.Stat(); err != nil {
		return err
	}
	dir := s.base + "/generations/" + g
	m, seal, err := s.PublishedManifest(g)
	if err != nil {
		return err
	}
	if seal.Previous != previous || seal.Manifest != expected {
		return ErrManifestChanged
	}
	absent, err := p.CheckClaims(m, expected, claims, false)
	if err != nil {
		return err
	}
	if check := s.Verifier.inventory(s.volume, dir, s.run, g, absent); !check.OK {
		return errors.New("retained generation verification failed")
	}
	return nil
}

// CheckClaims never treats an unrecorded absence as an authorized prune.
// Reindex performs the full file scan immediately after the control check.
func (p *Pin) CheckClaims(m Manifest, expected string, claims map[string]string, checkFiles bool) (map[string]bool, error) {
	s, g := p.store, p.generation
	if _, err := p.guard.Stat(); err != nil {
		return nil, err
	}
	dir := s.base + "/generations/" + g
	cat, raw, err := s.sealedCatalog(g, m)
	if err != nil {
		return nil, err
	}
	// HTTP already checked bundle.json against the publication receipt.
	// Also bind the selected references, metrics and their interpretation
	// to that manifest before a profile can be reported as ready.
	var checks map[string]*Track
	if checkFiles {
		for _, name := range []string{"samples.json", "qc.json", "lock.json"} {
			if !p.matches(name, m.Files[name], nil) {
				return nil, ErrInventory
			}
		}
		contract, err := read(s.volume, dir+"/result-contract.json", 32<<20)
		got, e := digest(bytes.NewReader(contract))
		if err != nil || e != nil || got != m.Files["result-contract.json"] {
			return nil, ErrInventory
		}
		if len(m.Tracks) != 0 && !bytes.Equal(m.Tracks, []byte("[]")) {
			checks, err = sourceChecks(contract, raw, claims)
			if err != nil {
				return nil, err
			}
		}
	}
	absent := map[string]bool{}
	for _, a := range cat.Artifacts {
		pruned, err := p.checkClaim(m, expected, claims, a)
		if err != nil {
			return nil, err
		}
		if pruned {
			absent[a.Path] = true
		} else if checkFiles && !p.matches(a.Path, a.File, checks[a.ID]) {
			return nil, ErrInventory
		}
	}
	if len(absent) != len(claims) {
		return nil, errors.New("pruned artifact missing from catalog")
	}
	return absent, nil
}

func (p *Pin) matches(name string, want File, source *Track) bool {
	s := p.store
	f, err := p.openRetained(name)
	if err != nil {
		return false
	}
	defer func() { _ = f.Close() }()
	if source == nil {
		return s.Verified.Verify(f, want) == nil
	}
	if s.Verifier.Replay == nil || want.Size > 32<<20 {
		return false
	}
	return s.Verified.verify(f, want, source.Format, func(raw []byte) error {
		_, err := s.Verifier.Replay(*source, raw, true)
		return err
	}) == nil
}
