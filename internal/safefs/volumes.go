package safefs

import (
	"errors"
	"strings"
)

func contains(a, b string) bool {
	return strings.HasPrefix(strings.TrimRight(b, "/")+"/", strings.TrimRight(a, "/")+"/")
}

// Overlaps also recognizes nested aliases on separate bind mounts by comparing
// the mountinfo filesystem-root offsets on the same device.
func (r *Root) Overlaps(other *Root) bool {
	a, b := r.mount, other.mount
	return contains(r.absolute, other.absolute) || contains(other.absolute, r.absolute) ||
		a.Device == b.Device && (a.Inode == b.Inode || contains(a.backing, b.backing) || contains(b.backing, a.backing))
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
