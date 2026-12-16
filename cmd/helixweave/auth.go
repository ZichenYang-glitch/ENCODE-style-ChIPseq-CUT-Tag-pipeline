package main

import (
	"context"
	"errors"
	"flag"
	"io"
	"os"
	"strings"

	"github.com/ZichenYang-glitch/helixweave/internal/auth"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/sqlite"
)

func operatorAuth(args []string) (any, error) {
	flags := flag.NewFlagSet("auth "+args[0], flag.ContinueOnError)
	cfg := flags.String("config", "", "deployment JSON")
	name := flags.String("username", "", "account name")
	scopes := flags.String("scopes", "read", "comma-separated read,draft,execute")
	if flags.Parse(args[1:]) != nil || flags.NArg() != 0 || *name == "" || len(*name) > 128 {
		return nil, errors.New("auth requires --username and --config")
	}
	var d deployment
	if e := loadConfig(*cfg, &d); e != nil {
		return nil, e
	}
	root, e := safefs.Open(safefs.Database, d.Volumes[safefs.Database], safefs.Options{TemporaryCI: d.TemporaryCI})
	if e != nil {
		return nil, e
	}
	defer func() { _ = root.Close() }()
	ctx := context.Background()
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
		for _, s := range strings.Split(*scopes, ",") {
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
