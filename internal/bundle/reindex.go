package bundle

import (
	"crypto/sha256"
	"encoding/hex"
	"errors"
	"slices"
)

// VerifyRetained checks the publication seal and every retained member under
// a generation pin. A missing artifact needs matching SQL and on-disk tombstones.
func (p *Pin) VerifyRetained(previous, expected string, claims map[string]string) error {
	s, g := p.store, p.generation
	if _, err := p.guard.Stat(); err != nil {
		return err
	}
	dir := s.base + "/generations/" + g
	var seal publishIntent
	if err := metadata(s.db, s.control+"/publish-"+g, &seal); err != nil {
		return err
	}
	raw, err := read(s.volume, dir+"/manifest.json", 32<<20)
	if err != nil {
		return err
	}
	hash := sha256.Sum256(raw)
	if seal.Previous != previous || seal.Manifest != expected || hex.EncodeToString(hash[:]) != expected {
		return ErrManifestChanged
	}
	var cat catalog
	if err := metadata(s.volume, dir+"/artifacts.json", &cat); err != nil {
		return err
	}
	absent := map[string]bool{}
	for _, a := range cat.Artifacts {
		var record pruneRecord
		err := metadata(s.db, s.control+"/"+pruneKey(g, a.Path), &record)
		_, claimed := claims[a.ID]
		if missing(err) && !claimed {
			continue
		}
		if err != nil {
			return err
		}
		if !claimed || record != (pruneRecord{g, a.ID, a.Path, a.Role, expected}) ||
			!validPath(a.Path) || slices.Contains(required, a.Path) || a.Path == "bundle.json" || a.Path == "lock.json" || a.Path == "manifest.json" {
			return errors.New("inconsistent prune evidence")
		}
		absent[a.Path] = true
	}
	if len(absent) != len(claims) {
		return errors.New("pruned artifact missing from catalog")
	}
	if check := verifyInventory(s.volume, dir, s.run, g, absent); !check.OK {
		return errors.New("retained generation verification failed")
	}
	return nil
}
