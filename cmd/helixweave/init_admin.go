package main

import (
	"bufio"
	"fmt"
	"io"
	"os"
	"strconv"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"golang.org/x/sys/unix"
)

// The lab designates one account in the host's protected /etc (existing non-root allowed).
// Never take the path or the caller's UID from the invocation.
func localAdmin() bool {
	f, err := os.OpenFile("/etc/helixweave-admin.uid", os.O_RDONLY|unix.O_NOFOLLOW|unix.O_NONBLOCK, 0)
	if err != nil {
		return false
	}
	defer func() { _ = f.Close() }()
	var st unix.Stat_t
	if unix.Fstat(int(f.Fd()), &st) != nil || st.Mode&unix.S_IFMT != unix.S_IFREG {
		return false
	}
	// A 32-bit UID takes at most ten digits and one optional newline.
	raw, err := io.ReadAll(io.LimitReader(f, 12))
	return err == nil && assignedAdmin(st, raw, os.Getuid(), os.Geteuid())
}

func assignedAdmin(st unix.Stat_t, raw []byte, uid, euid int) bool {
	return st.Uid == 0 && st.Mode&0022 == 0 && uid > 0 && uid == euid &&
		strings.TrimSuffix(string(raw), "\n") == strconv.Itoa(uid)
}

func localDecision(preview, detail string) string {
	if !runner.SHA.MatchString(preview) {
		return ""
	}
	tty := adminTerminal()
	if tty == nil {
		return ""
	}
	defer func() { _ = tty.Close() }()
	return terminalLine(tty, fmt.Sprintf("预览摘要 %s\n%s确认已对照独立可信发布记录核对来源、修订、入口、锁摘要及本次配置，请输入 approve 包ID@版本，直接回车取消。", preview, detail))
}

func adminTerminal() *os.File {
	if _, err := unix.IoctlGetTermios(int(os.Stdin.Fd()), unix.TCGETS); err != nil {
		return nil
	}
	tty, err := os.OpenFile("/dev/tty", os.O_RDWR, 0)
	if err != nil {
		return nil
	}
	return tty
}

func terminalLine(tty io.ReadWriter, prompt string) string {
	if _, err := fmt.Fprint(tty, prompt, "\n> "); err != nil {
		return ""
	}
	line, err := bufio.NewReader(tty).ReadSlice('\n')
	if err != nil || len(line) == 1 {
		return ""
	}
	return string(line[:len(line)-1])
}
