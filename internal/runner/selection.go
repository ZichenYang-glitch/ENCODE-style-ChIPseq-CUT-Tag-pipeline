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
}

func SelectFiles(files []pack.LaunchFile) (*Selection, error) {
	if len(files) == 0 {
		return nil, nil
	}
	selected := make(map[string]pack.LaunchFile, len(files))
	reserved := map[pack.ReferenceSlot]struct{}{}
	h := sha256.New()
	for _, f := range files {
		top, _, _ := strings.Cut(f.Path, "/")
		if f.Root == nil || f.Root.Role() != safefs.Reference || !pack.ReferencePath(f.Path) ||
			top == "plan" || top == "results" || top == "envelope" ||
			top == "nextflow.config" || strings.HasPrefix(top, ".nextflow") {
			return nil, fs.ErrInvalid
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
	return &Selection{files: selected, digest: fmt.Sprintf("%x", h.Sum(nil))}, nil
}

func (d Local) WithFiles(files *Selection) *Local {
	d.selected = files
	return &d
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
func (d *Local) materializeView(base string, initial bool) (*viewSeal, error) {
	if d.selected == nil {
		return nil, nil
	}
	var fresh map[string]string
	if initial {
		if err := d.Work.Mkdir(base); err != nil {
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
	sum, _, err := measureView(d.Work, base, fresh, !initial)
	if err != nil || d.checkSources() != nil {
		return nil, fs.ErrInvalid
	}
	return &viewSeal{Sources: d.selected.digest, Tree: sum}, nil
}

// Seal every relative name and identity, including intermediate directories.
// plan has its own seal. Only engine-owned directories may appear on replay.
// Return just the top-level mount points to protect the entire input trees.
func measureView(work *safefs.Root, base string, fresh map[string]string, allowOutputs bool) (string, []string, error) {
	stamps := map[string]string{}
	var mounts []string
	dirs := []string{""}
	budget := 4096 * 32 // same traversal bound as task evidence
	for len(dirs) != 0 {
		prefix := dirs[len(dirs)-1]
		dirs = dirs[:len(dirs)-1]
		dir, err := work.Directory(path.Join(base, prefix))
		if err != nil {
			return "", nil, err
		}
		st, err := dir.Stat()
		entries, readErr := dir.ReadDir(budget + 4) // plan, results, .nextflow and an overflow sentinel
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
			if !pack.ReferencePath(name) {
				return "", nil, fs.ErrInvalid
			}
			if prefix == "" {
				if fresh == nil && e.IsDir() && (name == "plan" || allowOutputs && (name == "results" || name == ".nextflow")) {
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
			fd, err := work.Read(base + "/" + name)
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
