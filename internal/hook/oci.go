package hook

import (
	"encoding/json"
	"errors"
	"os"
	"path/filepath"
	"strings"
)

// Build an image-free OCI bundle from private snapshots and distro libraries.
// The bundle, rootfs and runtime state stay outside the mounted Hook work view.
func sandbox(dir, lang string, rt Interpreter, writes, transport []string) ([]string, error) {
	exe, e := os.Executable()
	if e != nil {
		return nil, e
	}
	base := filepath.Join(dir, "oci")
	root := filepath.Join(base, "rootfs")
	for _, p := range []string{"work", "dev", "proc/sys/kernel"} {
		if e = os.MkdirAll(filepath.Join(root, p), 0700); e != nil {
			return nil, e
		}
	}
	// runc reads this kernel constant during setup. The Hook needs no proc mount.
	capLast, e := os.ReadFile("/proc/sys/kernel/cap_last_cap")
	if e != nil {
		return nil, e
	}
	if e = os.WriteFile(filepath.Join(root, "proc/sys/kernel/cap_last_cap"), capLast, 0400); e != nil {
		return nil, e
	}
	for _, p := range []string{"lib", "lib64"} {
		if e = os.Symlink("usr/"+p, filepath.Join(root, p)); e != nil {
			return nil, e
		}
	}
	type mount struct {
		Source  string   `json:"source"`
		Target  string   `json:"destination"`
		Type    string   `json:"type"`
		Options []string `json:"options"`
	}
	mounts := []mount{}
	bind := func(src, dst string) {
		opts := []string{"bind", "ro", "nosuid", "nodev"}
		if st, e := os.Stat(src); e == nil && st.IsDir() {
			opts = []string{"rbind", "rro", "ro", "nosuid", "nodev"}
		}
		mounts = append(mounts, mount{src, dst, "bind", opts})
	}
	tmpfs := func(dst, inodes string) {
		mounts = append(mounts, mount{"tmpfs", dst, "tmpfs", []string{"size=16m", "nr_inodes=" + inodes, "nosuid", "nodev", "noexec", "mode=0700"}})
	}
	for _, view := range writes {
		inodes := "513" // root plus 512 plan entries
		if view == "response" {
			inodes = "4" // result and atomic replacement
		}
		tmpfs("/work/"+view, inodes)
	}
	bind("/usr/lib64", "/usr/lib64")
	bind("/usr/lib/x86_64-linux-gnu", "/usr/lib/x86_64-linux-gnu")
	bind(exe, "/launch")
	bind(filepath.Join(dir, "interpreter"), rt.Path)
	// Bind selected views, never the parent containing the OCI configuration.
	entries, e := os.ReadDir(dir)
	if e != nil {
		return nil, e
	}
	for _, entry := range entries {
		name := entry.Name()
		if name == "oci" || name == "interpreter" {
			continue
		}
		bind(filepath.Join(dir, name), "/work/"+name)
	}
	env := []string{"PATH=/nonexistent", "LANG=C", "TZ=UTC", "HOME=/work", "TMPDIR=/work"}
	args := []string{"/launch", "__hook_filter", rt.Path}
	if len(writes) > 0 {
		args = []string{"/launch", "__hook_collect", strings.Join(writes, ","), rt.Path}
	}
	switch lang {
	case "python":
		lib := "/usr/lib/" + filepath.Base(rt.Path)
		bind(lib, lib)
		args = append(args, "-I", "-B", "-S", "entry")
	case "sh":
		args = append(args, "entry")
	case "r":
		for _, p := range []string{"/etc/R", "/usr/share/R", "/usr/lib/R"} {
			bind(p, p)
		}
		tmpfs("/tmp", "256")
		env = append(env[:len(env)-1], "TMPDIR=/tmp", "R_HOME=/usr/lib/R", "LD_LIBRARY_PATH=/usr/lib/R/lib", "R_DEFAULT_PACKAGES=NULL")
		args = append(args, "--vanilla", "--slave", "-f", "entry", "--args")
	default:
		return nil, errors.New("unknown runtime")
	}
	type fields = map[string]any
	ns := []fields{}
	for _, kind := range []string{"user", "mount", "pid", "network", "ipc", "uts"} {
		ns = append(ns, fields{"type": kind})
	}
	idMap := func(id int) []fields { return []fields{{"containerID": 0, "hostID": id, "size": 1}} }
	spec := fields{"ociVersion": "1.0.2", "root": fields{"path": "rootfs", "readonly": true}, "mounts": mounts,
		"process": fields{"args": append(args, transport...), "env": env, "cwd": "/work", "noNewPrivileges": true, "user": fields{"uid": 0, "gid": 0}, "capabilities": fields{}},
		"linux":   fields{"namespaces": ns, "uidMappings": idMap(os.Getuid()), "gidMappings": idMap(os.Getgid())}}
	data, e := json.Marshal(spec)
	if e != nil {
		return nil, e
	}
	if e = os.WriteFile(filepath.Join(base, "config.json"), data, 0600); e != nil {
		return nil, e
	}
	state := filepath.Join(base, "state")
	for _, driver := range []string{"/usr/bin/crun", "/usr/sbin/runc", "/usr/bin/runc"} {
		if st, e := os.Stat(driver); e == nil && st.Mode().IsRegular() {
			opts := []string{driver, "--root", state}
			if filepath.Base(driver) == "crun" {
				opts = append(opts, "--cgroup-manager=disabled")
			} else {
				opts = append(opts, "--rootless=true")
			}
			return append(opts, "run", "--no-new-keyring", "--bundle", base, "hook"), nil
		}
	}
	return nil, errors.New("site lacks a rootless OCI runtime")
}
