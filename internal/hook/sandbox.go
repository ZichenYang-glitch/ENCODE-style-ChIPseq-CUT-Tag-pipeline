// Package hook runs stateless scientific extensions in isolated Linux processes.
package hook

import (
	"os"
	"runtime"
	"syscall"
	"unsafe"

	"golang.org/x/sys/unix"
)

// FilterExec installs the inner process policy after the OCI runtime constructs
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
	// Prepare both vectors before applying the interpreter's address-space cap.
	// The Go launcher's existing mappings can already exceed that cap.
	argv, argErr := syscall.SlicePtrFromStrings(args)
	envp, envErr := syscall.SlicePtrFromStrings(os.Environ())
	if argErr != nil || envErr != nil {
		return 3
	}
	for resource, limit := range map[int]uint64{unix.RLIMIT_FSIZE: 16 << 20, unix.RLIMIT_NOFILE: 1024, unix.RLIMIT_CORE: 0} {
		var inherited unix.Rlimit
		if unix.Getrlimit(resource, &inherited) != nil {
			return 3
		}
		limit = min(limit, inherited.Cur)
		if unix.Setrlimit(resource, &unix.Rlimit{Cur: limit, Max: limit}) != nil {
			return 3
		}
	}
	prog := unix.SockFprog{Len: uint16(len(policy)), Filter: &policy[0]}
	if unix.Prctl(unix.PR_SET_SECCOMP, unix.SECCOMP_MODE_FILTER, uintptr(unsafe.Pointer(&prog)), 0, 0) != nil {
		return 3
	}
	if unix.Setrlimit(unix.RLIMIT_AS, &unix.Rlimit{Cur: 1 << 30, Max: 1 << 30}) != nil {
		return 3
	}
	_, _, _ = unix.RawSyscall(unix.SYS_EXECVE, uintptr(unsafe.Pointer(argv[0])), uintptr(unsafe.Pointer(&argv[0])), uintptr(unsafe.Pointer(&envp[0])))
	return 3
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
