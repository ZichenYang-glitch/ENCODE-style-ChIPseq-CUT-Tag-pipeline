// Package safefs binds each trusted Linux volume to a directory descriptor.
// Nested registered mounts are opened as separate roots.
package safefs

import (
	"bufio"
	"errors"
	"fmt"
	"io/fs"
	"os"
	"path"
	"strconv"
	"strings"

	"golang.org/x/sys/unix"
)

type Role string

const (
	Database  Role = "db_root"
	Work      Role = "work_root"
	Bundle    Role = "bundle_root"
	Reference Role = "reference_root"
)

type Options struct {
	TemporaryCI bool
	// SiteVerified attests site durability tests for ZFS or shared work/bundle storage.
	SiteVerified bool
}

type Mount struct {
	Type    string `json:"type"`
	ID      uint64 `json:"mount_id"`
	Device  uint64 `json:"device"`
	Inode   uint64 `json:"inode"`
	NoExec  bool   `json:"-"`
	backing string
}

type Root struct {
	dir      *os.File
	role     Role
	mount    Mount
	absolute string
}

func (r *Root) Role() Role   { return r.role }
func (r *Root) Mount() Mount { return r.mount }
func (r *Root) Close() error { return r.dir.Close() }

func Valid(name string) bool {
	return fs.ValidPath(name) && name != "." && !strings.ContainsAny(name, "\x00\\")
}

const beneath = unix.RESOLVE_BENEATH | unix.RESOLVE_NO_MAGICLINKS | unix.RESOLVE_NO_SYMLINKS

func openAt(fd int, name string, flags int, mode uint32, resolve uint64) (*os.File, error) {
	n, err := unix.Openat2(fd, name, &unix.OpenHow{Flags: uint64(flags | unix.O_CLOEXEC), Mode: uint64(mode), Resolve: resolve})
	if err != nil {
		return nil, err
	}
	return os.NewFile(uintptr(n), name), nil
}

// Open binds an existing absolute root without following links, including in ancestors.
func Open(role Role, absolute string, opts Options) (*Root, error) {
	if absolute != "/" && (!strings.HasPrefix(absolute, "/") || !Valid(absolute[1:])) {
		return nil, fs.ErrInvalid
	}
	base, err := os.Open("/")
	if err != nil {
		return nil, err
	}
	defer func() { _ = base.Close() }()
	rel := strings.TrimPrefix(absolute, "/")
	if rel == "" {
		rel = "."
	}
	dir, err := openAt(int(base.Fd()), rel, unix.O_PATH|unix.O_DIRECTORY, 0, beneath)
	if err != nil {
		return nil, err
	}
	mount, magic, err := identify(int(dir.Fd()), absolute)
	if err == nil {
		err = admit(role, mount.Type, magic, opts)
	}
	if err == nil && (role == Database || role == Bundle) {
		var info unix.Stat_t
		err = unix.Fstat(int(dir.Fd()), &info)
		if err == nil && info.Mode&0022 != 0 {
			err = errors.New("control directory writable by group or others")
		}
	}
	if err == nil {
		access := uint32(unix.W_OK | unix.X_OK)
		if role == Reference {
			access = unix.R_OK | unix.X_OK
		}
		err = unix.Faccessat(int(dir.Fd()), ".", access, unix.AT_EACCESS)
	}
	if err != nil {
		_ = dir.Close()
		return nil, err
	}
	return &Root{dir, role, mount, absolute}, nil
}
func identify(fd int, absolute string) (Mount, int64, error) {
	var st unix.Statx_t
	var s unix.Statfs_t
	if err := unix.Fstatfs(fd, &s); err != nil {
		return Mount{}, 0, err
	}
	if err := unix.Statx(fd, "", unix.AT_EMPTY_PATH, unix.STATX_MNT_ID|unix.STATX_INO, &st); err != nil {
		return Mount{}, 0, err
	}
	if st.Mask&unix.STATX_MNT_ID == 0 {
		// Linux 5.6/5.7 provide openat2 but predate STATX_MNT_ID.
		data, err := os.ReadFile("/proc/self/fdinfo/" + strconv.Itoa(fd))
		if err != nil {
			return Mount{}, 0, err
		}
		for _, line := range strings.Split(string(data), "\n") {
			if id, ok := strings.CutPrefix(line, "mnt_id:"); ok {
				st.Mnt_id, err = strconv.ParseUint(strings.TrimSpace(id), 10, 64)
				if err != nil {
					return Mount{}, 0, err
				}
				break
			}
		}
	}
	if st.Mnt_id == 0 || st.Mask&unix.STATX_INO == 0 {
		return Mount{}, 0, errors.New("mount identity unavailable")
	}
	info, err := os.Open("/proc/self/mountinfo")
	if err != nil {
		return Mount{}, 0, err
	}
	defer func() { _ = info.Close() }()
	id := strconv.FormatUint(st.Mnt_id, 10)
	scan := bufio.NewScanner(info)
	scan.Buffer(make([]byte, 4096), 4<<20)
	for scan.Scan() {
		left, right, ok := strings.Cut(scan.Text(), " - ")
		if !ok || !strings.HasPrefix(left, id+" ") {
			continue
		}
		fields := strings.Fields(right)
		if len(fields) < 3 {
			break
		}
		location := strings.Fields(left)
		if len(location) < 6 {
			break
		}
		unescape := strings.NewReplacer(`\040`, " ", `\011`, "\t", `\012`, "\n", `\134`, "\\")
		point := unescape.Replace(location[4])
		suffix, ok := strings.CutPrefix(absolute+"/", strings.TrimRight(point, "/")+"/")
		if !ok {
			return Mount{}, 0, errors.New("root mount identity changed")
		}
		backing := path.Join(unescape.Replace(location[3]), suffix)
		return Mount{
			Type: fields[0], ID: st.Mnt_id, Device: unix.Mkdev(st.Dev_major, st.Dev_minor),
			Inode: st.Ino, NoExec: s.Flags&unix.ST_NOEXEC != 0, backing: backing,
		}, s.Type, nil
	}
	if err := scan.Err(); err != nil {
		return Mount{}, 0, err
	}
	return Mount{}, 0, errors.New("mount absent from mountinfo")
}

func admit(role Role, typ string, magic int64, opts Options) error {
	switch role {
	case Reference:
		return nil
	case Database, Work, Bundle:
	default:
		return fs.ErrInvalid
	}
	local := map[string]int64{"ext4": unix.EXT4_SUPER_MAGIC, "xfs": unix.XFS_SUPER_MAGIC, "btrfs": unix.BTRFS_SUPER_MAGIC}
	if v, ok := local[typ]; ok && v == magic {
		return nil
	}
	if opts.TemporaryCI && (typ == "overlay" && magic == unix.OVERLAYFS_SUPER_MAGIC || typ == "tmpfs" && magic == unix.TMPFS_MAGIC) {
		return nil
	}
	if opts.SiteVerified {
		if typ == "zfs" && magic == 0x2fc12fc1 {
			return nil
		}
		if role != Database && ((typ == "nfs" || typ == "nfs4") && magic == unix.NFS_SUPER_MAGIC || typ == "lustre" && magic == 0x0bd00bd0) {
			return nil
		}
	}
	return fmt.Errorf("%s rejects filesystem %s", role, typ)
}

func (r *Root) open(name string, flags int, mode uint32) (*os.File, error) {
	return openAt(int(r.dir.Fd()), name, flags, mode, beneath|unix.RESOLVE_NO_XDEV)
}
func (r *Root) Directory(name string) (*os.File, error) {
	if name != "." && !Valid(name) {
		return nil, fs.ErrInvalid
	}
	return r.open(name, unix.O_RDONLY|unix.O_DIRECTORY, 0)
}
func (r *Root) file(name string, flags int, mode uint32) (*os.File, error) {
	if !Valid(name) {
		return nil, fs.ErrInvalid
	}
	f, err := r.open(name, flags|unix.O_NOFOLLOW|unix.O_NONBLOCK, mode)
	if err != nil {
		return nil, err
	}
	st, err := f.Stat()
	if err == nil && !st.Mode().IsRegular() {
		err = errors.New("expected regular file")
	}
	if err != nil {
		_ = f.Close()
		return nil, err
	}
	return f, nil
}
func (r *Root) Read(name string) (*os.File, error) { return r.file(name, unix.O_RDONLY, 0) }
func (r *Root) parent(name string) (*os.File, string, error) {
	if r.role == Reference {
		return nil, "", fs.ErrPermission
	}
	if !Valid(name) {
		return nil, "", fs.ErrInvalid
	}
	f, err := r.Directory(path.Dir(name))
	return f, path.Base(name), err
}
