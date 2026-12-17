package main

import (
	"context"
	"errors"
	"flag"
	"fmt"
	"io"
	"os"
	"strings"
	"unicode/utf8"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/sqlite"
	"golang.org/x/sys/unix"
	"golang.org/x/term"
)

func operatorAuth(args []string) (any, error) {
	return authCommand(args, localAdmin, adminPassword)
}

func authCommand(args []string, designated func() bool, prompt func() (string, error)) (any, error) {
	maintenance := args[0] == "appoint-admin" || args[0] == "dismiss-admin"
	if !maintenance && args[0] != "bootstrap" && args[0] != "token" {
		return nil, errors.New("unknown auth command")
	}
	flags := flag.NewFlagSet("auth "+args[0], flag.ContinueOnError)
	cfg := flags.String("config", "", "deployment JSON")
	name := flags.String("username", "", "account name")
	var create bool
	var scopes string
	switch args[0] {
	case "appoint-admin":
		flags.BoolVar(&create, "create", false, "create a new successor account")
	case "token":
		flags.StringVar(&scopes, "scopes", "read", "comma-separated read,draft,execute")
	}
	if flags.Parse(args[1:]) != nil || flags.NArg() != 0 || *cfg == "" || *name == "" || len(*name) > 128 {
		return nil, errors.New("auth requires --username and --config")
	}
	if maintenance && !designated() {
		return nil, errors.New("仅限实验室已登记的 Linux 维护人任免管理员，请联系系统管理员核对主机登记")
	}
	if create && !auth.ValidUsername(*name) {
		return nil, errors.New("新用户名须以英文字母或数字开头，只能包含英文字母、数字、下划线、点和短横线")
	}
	var d deployment
	if e := loadConfig(*cfg, &d); e != nil {
		return nil, e
	}
	root, e := safefs.Open(safefs.Database, d.Volumes[safefs.Database], safefs.Options{TemporaryCI: d.TemporaryCI})
	if e != nil {
		if maintenance {
			return nil, errors.New("无法访问控制目录，请核对站点配置和维护人的写权限")
		}
		return nil, e
	}
	defer func() { _ = root.Close() }()
	ctx := context.Background()
	if maintenance {
		return maintainAdmin(ctx, root, args[0], *name, create, prompt)
	}
	db, e := openStore(ctx, root)
	if e != nil {
		return nil, e
	}
	defer func() { _ = db.Close() }()
	switch args[0] {
	case "bootstrap":
		if e := bootstrap(ctx, db, *name); e != nil {
			return nil, e
		}
		return map[string]string{"username": *name}, nil
	case "token":
		var scope auth.Scope
		for _, s := range strings.Split(scopes, ",") {
			switch s {
			case "read":
				scope |= auth.Read
			case "draft":
				scope |= auth.Draft
			case "execute":
				scope |= auth.Execute
			default:
				return nil, errors.New("unknown token scope")
			}
		}
		token, e := db.IssueToken(ctx, *name, scope)
		if e != nil {
			return nil, e
		}
		return map[string]string{"token": token}, nil
	}
	return nil, errors.New("unknown auth command")
}

func bootstrap(ctx context.Context, db *sqlite.Store, name string) error {
	password, err := io.ReadAll(io.LimitReader(os.Stdin, 1026))
	if err != nil || len(password) > 1025 {
		return errors.New("invalid password input")
	}
	return db.Bootstrap(ctx, name, strings.TrimSuffix(string(password), "\n"))
}

// Never take the maintainer identity or a password from flags or site data.
func maintainAdmin(ctx context.Context, root *safefs.Root, op, name string, create bool, prompt func() (string, error)) (any, error) {
	dir, err := root.Directory(".")
	if err != nil {
		return nil, err
	}
	defer func() { _ = dir.Close() }()
	db, err := sqlite.OpenMaintenance(ctx, dir)
	if errors.Is(err, unix.EWOULDBLOCK) {
		return nil, errors.New("控制库已占用，本次操作已停止。请另约维护窗口，待服务正常退出后重试")
	}
	if err != nil {
		return nil, errors.New("无法打开已有控制库，请核对站点、控制库状态和维护人的写权限")
	}
	defer func() { _ = db.Close() }()
	if op == "appoint-admin" {
		password, err := prompt()
		if err != nil {
			return nil, err
		}
		if err = db.AppointAdmin(ctx, os.Getuid(), name, password, create); err != nil {
			return nil, err
		}
		return map[string]string{"username": name, "role": "admin", "next": "请接手人独立登录并检查 System 成员管理，再撤任原管理员"}, nil
	}
	if err := db.DismissAdmin(ctx, os.Getuid(), name); err != nil {
		return nil, err
	}
	return map[string]string{"username": name, "role": "member", "next": "启停状态不变。如需停用，请由 Web 管理员在 System 单独操作"}, nil
}

func adminPassword() (string, error) {
	fd := int(os.Stdin.Fd())
	if !term.IsTerminal(fd) {
		return "", errors.New("请在本机交互终端为接手人设置新密码")
	}
	read := func(label string) (string, error) {
		fmt.Fprint(os.Stderr, label)
		raw, err := term.ReadPassword(fd)
		fmt.Fprintln(os.Stderr)
		if err != nil || !utf8.Valid(raw) || len(raw) < 8 || len(raw) > 1024 {
			return "", errors.New("请输入 8 至 1024 字节的新密码")
		}
		return string(raw), nil
	}
	first, err := read("请接手人输入新密码（8 至 1024 字节）> ")
	if err != nil {
		return "", err
	}
	second, err := read("再次输入新密码 > ")
	if err != nil || first != second {
		return "", errors.New("两次输入不一致，未任命管理员")
	}
	return first, nil
}
