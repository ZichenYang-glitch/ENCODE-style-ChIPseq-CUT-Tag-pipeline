package runner

import (
	"crypto/sha256"
	"encoding/json"
	"errors"
	"fmt"
	"io"
	"io/fs"
	"os"
	"path"
	"slices"
	"strings"
	"syscall"

	"github.com/ZichenYang-glitch/helixweave/internal/pack"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// Selection is ephemeral. Source roots, aliases and stamps stay in the
// controller. Plan, output and engine-owned paths cannot double as inputs.
type Selection struct {
	files  map[string]pack.LaunchFile
	digest string
	mounts []string // top-level names for an Attempt-private view
}

func SelectFiles(engine string, files []pack.LaunchFile) (*Selection, error) {
	if len(files) == 0 {
		return nil, nil
	}
	selected := make(map[string]pack.LaunchFile, len(files))
	var mounts []string
	reserved := map[pack.ReferenceSlot]struct{}{}
	h := sha256.New()
	for _, f := range files {
		top, _, _ := strings.Cut(f.Path, "/")
		if f.Root == nil || f.Root.Role() != safefs.Reference || !pack.ReferencePath(f.Path) ||
			top == "plan" || top == "results" || top == "envelope" ||
			top == "nextflow.config" || strings.HasPrefix(top, "."+engine) {
			return nil, fs.ErrInvalid
		}
		if engine == "snakemake" || engine == "custom" {
			mounts = append(mounts, top)
		}
		// Only the very same member shared between reference revisions
		// can be projected twice. Read bindings always have a root ID.
		if old, ok := selected[f.Path]; ok && (f.RootID != "" || old.AdmittedFile != f.AdmittedFile || old.Stamp != f.Stamp) {
			return nil, fs.ErrInvalid
		}
		if f.Slot.Kind == "directory" || f.Slot.Kind == "prefix" {
			reserved[f.Slot] = struct{}{}
		}
		selected[f.Path] = f
		// Confirmation order is stable across replays. Bind the actual
		// root as well as its logical ID, without retaining a host path.
		root := f.Root.Mount()
		_, _ = fmt.Fprintf(h, "%q %q %d:%d %s %d %s\n", f.Path, f.RootID, root.Device, root.Inode, f.Stamp, f.Size, f.SHA256)
	}
	for name, f := range selected {
		// A read from another root must not add an undeclared member
		// to a reference directory or occupy a logical index prefix.
		if f.RootID != "" {
			for slot := range reserved {
				if slot.Reserves(name) {
					return nil, fs.ErrInvalid
				}
			}
		}
		for dir := path.Dir(name); dir != "."; dir = path.Dir(dir) {
			if _, exists := selected[dir]; exists {
				return nil, fs.ErrInvalid
			}
		}
	}
	slices.Sort(mounts)
	return &Selection{files: selected, digest: fmt.Sprintf("%x", h.Sum(nil)), mounts: slices.Compact(mounts)}, nil
}

func (d Local) WithFiles(files *Selection) *Local {
	d.selected = files
	return &d
}

func (d *Local) permitsView(i LaunchIntent) bool {
	return i.Engine == "nextflow" && !d.FileOutputs ||
		(i.Engine == "snakemake" || i.Engine == "custom") && d.FileOutputs && i.Parent == ""
}

func (d *Local) openSource(f pack.LaunchFile) (*os.File, error) {
	if f.Root.Overlaps(d.Work) || f.Root.Overlaps(d.DB) {
		return nil, fs.ErrPermission
	}
	fd, err := f.Root.Read(f.Path)
	if err != nil {
		return nil, fs.ErrInvalid
	}
	st, err := fd.Stat()
	if err != nil || st.Size() != f.Size || pack.FileStamp(st) != f.Stamp {
		_ = fd.Close()
		return nil, fs.ErrInvalid
	}
	return fd, nil
}

func (d *Local) checkSources() error {
	for _, f := range d.selected.files {
		fd, err := d.openSource(f)
		if err != nil {
			return err
		}
		_ = fd.Close()
	}
	return nil
}

// One bounded pass over the admitted FD, independent bytes in Work. Never
// give the engine a link to a source or hash a second copy of a large file.
func (d *Local) copySource(dest string, f pack.LaunchFile) (string, error) {
	src, err := d.openSource(f)
	if err != nil {
		return "", err
	}
	defer func() { _ = src.Close() }()
	if err = d.Work.EnsureDir(path.Dir(dest)); err != nil {
		return "", err
	}
	h := sha256.New()
	r := &io.LimitedReader{R: src, N: f.Size + 1}
	st, err := d.Work.StageReadOnly(dest, io.TeeReader(r, h))
	if err != nil {
		return "", err
	}
	after, err := src.Stat()
	if err != nil || r.N != 1 || st.Size() != f.Size || fmt.Sprintf("%x", h.Sum(nil)) != f.SHA256 || pack.FileStamp(after) != f.Stamp {
		return "", fs.ErrInvalid
	}
	return pack.FileStamp(st), nil
}

// A replay of a fully materialized reservation is read-only too. Never
// adopt a pre-existing or interrupted tree without the original seal.
func (d *Local) materializeView(i LaunchIntent, initial bool) (*viewSeal, error) {
	if d.selected == nil {
		return nil, nil
	}
	var fresh map[string]string
	if initial {
		base := "runs/" + i.Run + "/" + d.launchDir(i)
		if err := d.createLaunch(i); err != nil {
			return nil, err
		}
		fresh = make(map[string]string, len(d.selected.files))
		for name, f := range d.selected.files {
			stamp, err := d.copySource(base+"/"+name, f)
			if err != nil {
				return nil, err
			}
			fresh[name] = stamp
			for dir := path.Dir(name); dir != "."; dir = path.Dir(dir) {
				fresh[dir+"/"] = ""
			}
		}
	}
	sum, _, err := d.measureView(i, fresh, !initial && i.Engine == "nextflow", nil)
	if err != nil || d.checkSources() != nil {
		return nil, fs.ErrInvalid
	}
	view := &viewSeal{Sources: d.selected.digest, Tree: sum}
	if d.FileOutputs {
		view.Attempt, view.Mounts = i.Attempt, d.selected.mounts
	}
	return view, nil
}

func (d *Local) checkView(i LaunchIntent, want string, allowOutputs bool, sealed []string) ([]string, error) {
	if d.Work == nil || !d.permitsView(i) {
		return nil, fs.ErrInvalid
	}
	sum, mounts, err := d.measureView(i, nil, allowOutputs, sealed)
	if err != nil || sum != want {
		return nil, errors.New("launch inputs changed")
	}
	return mounts, nil
}

// Seal every relative name and identity, including intermediate directories.
// plan has its own seal. Only engine-owned directories may appear on replay.
// Return just the top-level mount points to protect the entire input trees.
func (d *Local) measureView(i LaunchIntent, fresh map[string]string, allowOutputs bool, sealed []string) (string, []string, error) {
	base := "runs/" + i.Run + "/" + d.launchDir(i)
	stamps := map[string]string{}
	var mounts []string
	dirs := []string{""}
	budget := 4096 * 32 // same traversal bound as task evidence
	for len(dirs) != 0 {
		prefix := dirs[len(dirs)-1]
		dirs = dirs[:len(dirs)-1]
		dir, err := d.Work.Directory(path.Join(base, prefix))
		if err != nil {
			return "", nil, err
		}
		st, err := dir.Stat()
		entries, readErr := dir.ReadDir(budget + 4) // plan, results, engine metadata and an overflow sentinel
		_ = dir.Close()
		if err != nil || readErr != nil && !errors.Is(readErr, io.EOF) {
			return "", nil, fs.ErrInvalid
		}
		if prefix == "" {
			root := st.Sys().(*syscall.Stat_t)
			stamps[""] = fmt.Sprintf("%d:%d", root.Dev, root.Ino)
		} else {
			stamps[prefix] = pack.FileStamp(st)
		}
		for _, e := range entries {
			name := prefix + e.Name()
			// Only after the engine drains, ignore private scratch outside
			// the sealed mount points. Still measure every entry within them.
			if prefix == "" && sealed != nil {
				if _, ok := slices.BinarySearch(sealed, name); !ok {
					continue
				}
			}
			if !pack.ReferencePath(name) {
				return "", nil, fs.ErrInvalid
			}
			if prefix == "" {
				if fresh == nil && e.IsDir() && (name == "plan" || allowOutputs && (name == "results" || name == "."+i.Engine)) {
					continue
				}
				mounts = append(mounts, name)
			}
			budget--
			if budget < 0 {
				return "", nil, fs.ErrInvalid
			}
			if e.IsDir() {
				if _, ok := fresh[name+"/"]; fresh != nil && !ok {
					return "", nil, fs.ErrInvalid
				}
				delete(fresh, name+"/")
				dirs = append(dirs, name+"/")
				continue
			}
			fd, err := d.Work.Read(base + "/" + name)
			if err != nil {
				return "", nil, err
			}
			info, err := fd.Stat()
			_ = fd.Close()
			if err != nil || info.Mode().Perm() != 0400 || info.Sys().(*syscall.Stat_t).Nlink != 1 {
				return "", nil, fs.ErrInvalid
			}
			stamp := pack.FileStamp(info)
			if fresh != nil && fresh[name] != stamp {
				return "", nil, fs.ErrInvalid
			}
			delete(fresh, name)
			stamps[name] = fmt.Sprintf("%d:%s", info.Size(), stamp)
		}
	}
	if len(fresh) != 0 {
		return "", nil, fs.ErrInvalid
	}
	raw, err := json.Marshal(stamps)
	return pack.Digest(raw), mounts, err
}
