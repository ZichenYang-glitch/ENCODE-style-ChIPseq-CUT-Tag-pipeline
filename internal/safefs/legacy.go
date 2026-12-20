package safefs

import (
	"errors"
	"io/fs"
	"os"
	"strconv"
	"strings"

	"golang.org/x/sys/unix"
)

// A denied native call on a newer host must not select a compatibility path.
func LegacyKernel() bool {
	var u unix.Utsname
	if unix.Uname(&u) != nil {
		return false
	}
	series := strings.SplitN(unix.ByteSliceToString(u.Release[:]), ".", 3)
	if len(series) < 2 {
		return false
	}
	major, m1 := strconv.Atoi(series[0])
	minor, m2 := strconv.Atoi(series[1])
	return m1 == nil && m2 == nil && (major < 5 || major == 5 && minor < 6)
}

func fdMountID(fd int) (uint64, error) {
	data, err := os.ReadFile("/proc/self/fdinfo/" + strconv.Itoa(fd))
	if err != nil {
		return 0, err
	}
	for line := range strings.SplitSeq(string(data), "\n") {
		if raw, ok := strings.CutPrefix(line, "mnt_id:"); ok {
			id, e := strconv.ParseUint(strings.TrimSpace(raw), 10, 64)
			if e == nil && id != 0 {
				return id, nil
			}
			break
		}
	}
	return 0, errors.New("mount identity unavailable")
}

func trustedDir(fd int, intermediate bool) error {
	var st unix.Stat_t
	if err := unix.Fstat(fd, &st); err != nil {
		return err
	}
	if st.Mode&unix.S_IFMT != unix.S_IFDIR || st.Uid != 0 && st.Uid != uint32(os.Geteuid()) ||
		st.Mode&0022 != 0 && (!intermediate || st.Mode&unix.S_ISVTX == 0) {
		return fs.ErrPermission
	}
	return nil
}

// Retain the ancestor descriptors until every opened name has been checked
// against its pinned parent. Only the initial absolute root may cross mounts.
func walkAt(fd int, name string, flags int, mode uint32, resolve uint64) (*os.File, error) {
	if name != "." && !Valid(name) || len(name) > 4095 || (resolve != beneath && resolve != beneath|unix.RESOLVE_NO_XDEV) {
		return nil, fs.ErrInvalid
	}
	noCross := resolve&unix.RESOLVE_NO_XDEV != 0
	if err := trustedDir(fd, !noCross); err != nil {
		return nil, err
	}
	mount, err := fdMountID(fd)
	if err != nil {
		return nil, err
	}
	parts := strings.Split(name, "/")
	chain := []int{fd}
	defer func() {
		for _, n := range chain[1:] {
			_ = unix.Close(n)
		}
	}()
	for i, part := range parts {
		leaf := i+1 == len(parts)
		how, perm := unix.O_PATH|unix.O_DIRECTORY, uint32(0)
		if leaf {
			how, perm = flags, mode
		}
		child, e := unix.Openat(chain[i], part, how|unix.O_CLOEXEC|unix.O_NOFOLLOW, perm)
		if e != nil {
			return nil, e
		}
		chain = append(chain, child)
		id, e := fdMountID(child)
		if e != nil {
			return nil, e
		}
		if noCross && id != mount {
			return nil, unix.EXDEV
		}
		if how&unix.O_DIRECTORY != 0 {
			if e = trustedDir(child, !leaf && !noCross); e != nil {
				return nil, e
			}
		}
	}
	for i, part := range parts {
		var before, after unix.Stat_t
		if e := unix.Fstat(chain[i+1], &before); e != nil {
			return nil, e
		}
		if e := unix.Fstatat(chain[i], part, &after, unix.AT_SYMLINK_NOFOLLOW); e != nil {
			return nil, e
		}
		if before.Dev != after.Dev || before.Ino != after.Ino || after.Mode&unix.S_IFMT == unix.S_IFLNK {
			return nil, unix.ESTALE
		}
	}
	last := chain[len(parts)]
	chain = chain[:len(parts)]
	return os.NewFile(uintptr(last), name), nil
}
