package pack

import (
	"bytes"
	"compress/zlib"
	"crypto"
	_ "crypto/sha1" // Git object identity for SHA-1 repositories.
	"crypto/sha256"
	json "encoding/json/v2"
	"errors"
	"fmt"
	stdhash "hash"
	"io"
	"io/fs"
	"path"
	"regexp"
	"slices"
	"strings"
	"syscall"

	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

// GitSource is private. Only the commit and the measured SHA-256 leave the site.
type GitSource struct {
	Commit, EntrySHA256, Path string
}

func (a *AST) GitSource() GitSource { return a.git }

var gitID = regexp.MustCompile(`^([a-f0-9]{40}|[a-f0-9]{64})$`)

// Legacy records omit the field. A present but empty source must never
// decode as an instruction to skip Git verification.
func (s *GitSource) UnmarshalJSON(raw []byte) error {
	type wire GitSource
	if json.Unmarshal(raw, (*wire)(s), json.RejectUnknownMembers(true)) != nil ||
		!gitID.MatchString(s.Commit) || !hash.MatchString(s.EntrySHA256) || !safePath(s.Path) {
		return fs.ErrInvalid
	}
	return nil
}

func (a *AST) EntrySHA256() string {
	if a.git.Commit != "" {
		return a.git.EntrySHA256
	}
	// Legacy script Packs pin the entry bytes directly.
	return a.Revision()
}

// Check reopens the configured path, including its ancestors. A previous
// descriptor alone cannot establish what the engine will open by name.
func (s GitSource) Check(entry string) error {
	dir, ok := strings.CutSuffix(entry, "/"+s.Path)
	if !ok || !safePath(s.Path) || !hash.MatchString(s.EntrySHA256) {
		return fs.ErrInvalid
	}
	root, err := safefs.Open(safefs.Reference, dir, safefs.Options{})
	if err != nil {
		return fs.ErrInvalid
	}
	defer func() { _ = root.Close() }()
	got, err := measureGit(root, ".", s.Path, s.Commit)
	if err != nil || got != s {
		return fs.ErrInvalid
	}
	return nil
}

type gitTree struct {
	root               *safefs.Root
	algorithm          crypto.Hash
	entry, digest      string
	remaining, members int
}

// Read only a loose local HEAD and its commit. The untrusted index, config,
// filters, replace refs and alternates never participate in the proof.
func measureGit(root *safefs.Root, dir, entry, revision string) (GitSource, error) {
	var zero GitSource
	meta := path.Join(dir, ".git") + "/"
	head, err := Read(root, meta+"HEAD", 1024)
	if err != nil {
		return zero, fs.ErrInvalid
	}
	if ref, ok := strings.CutPrefix(string(head), "ref: refs/heads/"); ok {
		head, err = Read(root, meta+"refs/heads/"+strings.TrimSuffix(ref, "\n"), 128)
	}
	if err != nil || !gitID.MatchString(revision) || strings.TrimSuffix(string(head), "\n") != revision {
		return zero, fs.ErrInvalid
	}
	raw, err := Read(root, meta+"objects/"+revision[:2]+"/"+revision[2:], 1<<20)
	if err != nil {
		return zero, fs.ErrInvalid
	}
	compressed := bytes.NewReader(raw)
	r, err := zlib.NewReader(compressed)
	if err != nil {
		return zero, fs.ErrInvalid
	}
	obj, err := io.ReadAll(io.LimitReader(r, 1<<20+1))
	if errors.Join(err, r.Close()) != nil || len(obj) > 1<<20 || compressed.Len() != 0 {
		return zero, fs.ErrInvalid
	}
	header, commit, ok := bytes.Cut(obj, []byte{0})
	tree, _, line := bytes.Cut(commit, []byte{'\n'})
	if !ok || !line || string(header) != fmt.Sprintf("commit %d", len(commit)) {
		return zero, fs.ErrInvalid
	}
	for _, alg := range []crypto.Hash{crypto.SHA1, crypto.SHA256} {
		h := alg.New()
		h.Write(obj)
		if fmt.Sprintf("%x", h.Sum(nil)) != revision {
			continue
		}
		g := gitTree{root: root, algorithm: alg, entry: path.Join(dir, entry), remaining: 64 << 20, members: 4096}
		id, err := g.directory(dir, 0)
		if err == nil && string(tree) == fmt.Sprintf("tree %x", id) && g.digest != "" {
			return GitSource{revision, g.digest, entry}, nil
		}
	}
	return zero, fs.ErrInvalid
}

func (g *gitTree) object(kind string, size int64) stdhash.Hash {
	h := g.algorithm.New()
	_, _ = fmt.Fprintf(h, "%s %d%c", kind, size, 0)
	return h
}

// Rebuild the Git tree from the actual installed bytes, including mode and
// untracked additions. Git sorts a directory as if its name ended in '/'.
func (g *gitTree) directory(dir string, depth int) ([]byte, error) {
	if depth > 32 {
		return nil, fs.ErrInvalid
	}
	f, err := g.root.Directory(dir)
	if err != nil {
		return nil, err
	}
	defer func() { _ = f.Close() }()
	before, err := f.Stat()
	if err != nil {
		return nil, err
	}
	items, err := f.ReadDir(g.members + 1)
	if err != nil && err != io.EOF || len(items) > g.members {
		return nil, fs.ErrInvalid
	}
	g.members -= len(items)
	var names []string
	for _, item := range items {
		name := item.Name()
		if depth == 0 && name == ".git" {
			continue
		}
		if item.IsDir() {
			name += "/"
		}
		names = append(names, name)
	}
	slices.Sort(names)
	var data bytes.Buffer
	for _, name := range names {
		member := path.Join(dir, name)
		mode := "40000"
		var id []byte
		if strings.HasSuffix(name, "/") {
			id, err = g.directory(member, depth+1)
		} else {
			id, mode, err = g.blob(member)
		}
		if err != nil {
			return nil, err
		}
		fmt.Fprintf(&data, "%s %s%c", mode, strings.TrimSuffix(name, "/"), 0)
		data.Write(id)
	}
	after, err := f.Stat()
	if err != nil || FileStamp(before) != FileStamp(after) || len(names) == 0 {
		return nil, fs.ErrInvalid
	}
	h := g.object("tree", int64(data.Len()))
	h.Write(data.Bytes())
	return h.Sum(nil), nil
}

func (g *gitTree) blob(name string) ([]byte, string, error) {
	f, err := g.root.Read(name)
	if err != nil {
		return nil, "", err
	}
	defer func() { _ = f.Close() }()
	st, err := f.Stat()
	if err != nil || st.Sys().(*syscall.Stat_t).Nlink != 1 || st.Size() > int64(min(g.remaining, 32<<20)) {
		return nil, "", fs.ErrInvalid
	}
	h := g.object("blob", st.Size())
	var dst io.Writer = h
	var entry stdhash.Hash
	if name == g.entry {
		entry = sha256.New()
		dst = io.MultiWriter(h, entry)
	}
	n, err := io.Copy(dst, io.LimitReader(f, st.Size()+1))
	after, statErr := f.Stat()
	if err != nil || statErr != nil || n != st.Size() || FileStamp(after) != FileStamp(st) {
		return nil, "", fs.ErrInvalid
	}
	if entry != nil {
		g.digest = fmt.Sprintf("%x", entry.Sum(nil))
	}
	g.remaining -= int(n)
	mode := "100644"
	if st.Mode()&0100 != 0 {
		mode = "100755"
	}
	return h.Sum(nil), mode, nil
}
