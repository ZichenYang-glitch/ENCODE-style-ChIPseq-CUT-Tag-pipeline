package safefs

import (
	"errors"
	"strings"
)

func contains(a, b string) bool {
	return strings.HasPrefix(strings.TrimRight(b, "/")+"/", strings.TrimRight(a, "/")+"/")
}

// Contains includes the root itself and nested aliases on bind mounts.
func (r *Root) Contains(other *Root) bool {
	a, b := r.mount, other.mount
	return contains(r.absolute, other.absolute) ||
		a.Device == b.Device && (a.Inode == b.Inode || contains(a.backing, b.backing))
}

func (r *Root) Overlaps(other *Root) bool {
	return r.Contains(other) || other.Contains(r)
}

// OpenVolumes acquires a complete set or releases every descriptor on failure.
func OpenVolumes(paths map[Role]string, opts Options) (map[Role]*Root, error) {
	opened := make(map[Role]*Root, 4)
	for _, role := range []Role{Database, Work, Bundle, Reference} {
		r, err := Open(role, paths[role], opts)
		if err == nil {
			for _, other := range opened {
				if other.Overlaps(r) {
					err = errors.New("overlapping volume roots")
					break
				}
			}
			opened[role] = r
		}
		if err != nil {
			for _, item := range opened {
				_ = item.Close()
			}
			return nil, err
		}
	}
	return opened, nil
}
