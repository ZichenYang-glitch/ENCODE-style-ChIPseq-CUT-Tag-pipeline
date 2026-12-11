// Package hook runs stateless scientific extensions in isolated Linux processes.
package hook

import (
	"errors"
	"os"
	"path/filepath"
	"runtime"
	"unsafe"

	"golang.org/x/sys/unix"
)

// FilterExec installs the inner process policy after Bubblewrap constructs
// the private mount, PID and network namespaces.
func FilterExec(args []string) int {
	runtime.LockOSThread()
	if runtime.GOARCH != "amd64" || len(args) < 2 || !limitExec(args[0]) {
		return 2
	}
	policy := []unix.SockFilter{
		{Code: unix.BPF_LD | unix.BPF_W | unix.BPF_ABS, K: 4},
		{Code: unix.BPF_JMP | unix.BPF_JEQ | unix.BPF_K, K: unix.AUDIT_ARCH_X86_64, Jt: 1},
		{Code: unix.BPF_RET | unix.BPF_K, K: unix.SECCOMP_RET_KILL_PROCESS},
		{Code: unix.BPF_LD | unix.BPF_W | unix.BPF_ABS},
		{Code: unix.BPF_JMP | unix.BPF_JGE | unix.BPF_K, K: 0x40000000, Jf: 1},
		{Code: unix.BPF_RET | unix.BPF_K, K: unix.SECCOMP_RET_KILL_PROCESS},
	}
	for _, nr := range []uint32{unix.SYS_CLONE, unix.SYS_CLONE3, unix.SYS_FORK, unix.SYS_VFORK, unix.SYS_SOCKET, unix.SYS_SOCKETPAIR, unix.SYS_UNSHARE, unix.SYS_SETNS, unix.SYS_MOUNT, unix.SYS_PTRACE, unix.SYS_IO_URING_SETUP, unix.SYS_BPF, unix.SYS_USERFAULTFD, unix.SYS_KEYCTL, unix.SYS_ADD_KEY, unix.SYS_REQUEST_KEY} {
		policy = append(policy, unix.SockFilter{Code: unix.BPF_JMP | unix.BPF_JEQ | unix.BPF_K, K: nr, Jf: 1}, unix.SockFilter{Code: unix.BPF_RET | unix.BPF_K, K: unix.SECCOMP_RET_ERRNO | uint32(unix.EPERM)})
	}
	policy = append(policy, unix.SockFilter{Code: unix.BPF_RET | unix.BPF_K, K: unix.SECCOMP_RET_ALLOW})
	for resource, limit := range map[int]uint64{unix.RLIMIT_FSIZE: 16 << 20, unix.RLIMIT_NOFILE: 1024, unix.RLIMIT_AS: 1 << 30, unix.RLIMIT_CORE: 0} {
		if unix.Setrlimit(resource, &unix.Rlimit{Cur: limit, Max: limit}) != nil {
			return 3
		}
	}
	prog := unix.SockFprog{Len: uint16(len(policy)), Filter: &policy[0]}
	if unix.Prctl(unix.PR_SET_SECCOMP, unix.SECCOMP_MODE_FILTER, uintptr(unsafe.Pointer(&prog)), 0, 0) != nil {
		return 3
	}
	if unix.Exec(args[0], args, os.Environ()) != nil {
		return 3
	}
	return 0
}

// The filter permits exec for the initial interpreter transition. Landlock
// restricts that permission to the ELF loader and admitted snapshot.
func limitExec(interpreter string) bool {
	const right = unix.LANDLOCK_ACCESS_FS_EXECUTE
	attr := unix.LandlockRulesetAttr{Handled_access_fs: right}
	rules, _, errno := unix.Syscall(unix.SYS_LANDLOCK_CREATE_RULESET, uintptr(unsafe.Pointer(&attr)), 8, 0)
	if errno != 0 {
		return false
	}
	defer func() { _ = unix.Close(int(rules)) }()
	for _, p := range []string{"/lib64/ld-linux-x86-64.so.2", interpreter} {
		fd, e := unix.Open(p, unix.O_PATH|unix.O_CLOEXEC, 0)
		if e != nil {
			return false
		}
		rule := unix.LandlockPathBeneathAttr{Allowed_access: right, Parent_fd: int32(fd)}
		_, _, errno = unix.Syscall6(unix.SYS_LANDLOCK_ADD_RULE, rules, unix.LANDLOCK_RULE_PATH_BENEATH, uintptr(unsafe.Pointer(&rule)), 0, 0, 0)
		_ = unix.Close(fd)
		if errno != 0 {
			return false
		}
	}
	if unix.Prctl(unix.PR_SET_NO_NEW_PRIVS, 1, 0, 0, 0) != nil {
		return false
	}
	_, _, errno = unix.Syscall(unix.SYS_LANDLOCK_RESTRICT_SELF, rules, 0, 0)
	return errno == 0
}

// Interpreter is selected by deployment, independently of the Pack. These
// defaults target distro runtimes, with no shell or PATH-based resolution.
type Interpreter struct{ Path, SHA256 string }

func sandbox(dir, lang string, rt Interpreter, writes []string, transport []string) ([]string, error) {
	exe, e := os.Executable()
	if e != nil {
		return nil, e
	}
	argv := []string{
		"/usr/bin/bwrap", "--unshare-all", "--die-with-parent", "--new-session", "--cap-drop", "ALL", "--clearenv",
		"--setenv", "PATH", "/nonexistent", "--setenv", "LANG", "C", "--setenv", "TZ", "UTC",
		"--setenv", "HOME", "/work", "--setenv", "TMPDIR", "/work",
		"--ro-bind", "/usr/lib", "/usr/lib", "--ro-bind-try", "/usr/lib64", "/usr/lib64",
		"--symlink", "usr/lib", "/lib", "--symlink", "usr/lib64", "/lib64",
		"--ro-bind", exe, "/launch", "--ro-bind", filepath.Join(dir, "interpreter"), rt.Path,
		"--ro-bind", dir, "/work", "--chdir", "/work",
	}
	var cmd []string
	switch lang {
	case "python":
		cmd = []string{rt.Path, "-I", "-B", "-S", "entry"}
	case "sh":
		cmd = []string{rt.Path, "entry"}
	case "r":
		argv = append(argv, "--ro-bind-try", "/etc/R", "/etc/R", "--ro-bind-try", "/usr/share/R", "/usr/share/R", "--setenv", "R_HOME", "/usr/lib/R", "--setenv", "LD_LIBRARY_PATH", "/usr/lib/R/lib", "--setenv", "R_DEFAULT_PACKAGES", "NULL", "--size", "16777216", "--tmpfs", "/tmp", "--setenv", "TMPDIR", "/tmp", "--dev-bind", "/dev/null", "/dev/null")
		cmd = []string{rt.Path, "--vanilla", "--slave", "-f", "entry", "--args"}
	default:
		return nil, errors.New("interpreter unavailable")
	}
	for _, p := range writes {
		argv = append(argv, "--bind", filepath.Join(dir, p), "/work/"+p)
	}
	argv = append(argv, "--remount-ro", "/", "--", "/launch", "__hook_filter")
	argv = append(argv, cmd...)
	return append(argv, transport...), nil
}
