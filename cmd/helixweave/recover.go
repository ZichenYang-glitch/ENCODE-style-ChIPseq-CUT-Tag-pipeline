package main

import (
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"os"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
	"github.com/ZichenYang-glitch/helixweave/internal/sqlite"
)

func verifyAt(v lifecycle.Volume, name string) error {
	dir, e := v.Directory(name)
	if e != nil {
		return e
	}
	defer func() { _ = dir.Close() }()
	full, e := os.Readlink(fmt.Sprintf("/proc/self/fd/%d", dir.Fd()))
	if e != nil {
		return e
	}
	root, e := safefs.Open(safefs.Reference, full, safefs.Options{})
	if e != nil {
		return e
	}
	defer func() { _ = root.Close() }()
	check, e := root.Directory(".")
	if e != nil {
		return e
	}
	defer func() { _ = check.Close() }()
	a, e := dir.Stat()
	if e != nil {
		return e
	}
	b, e := check.Stat()
	if e != nil || !os.SameFile(a, b) {
		return errors.New("generation directory changed")
	}
	if !bundle.Verify(root).OK {
		return errors.New("generation verification failed")
	}
	return nil
}
func recoverControl(ctx context.Context, store *sqlite.Store, roots map[safefs.Role]*safefs.Root, profile string) error {
	if roots[safefs.Work] == nil || roots[safefs.Bundle] == nil {
		return errors.New("recovery requires work and bundle volumes")
	}
	raw, e := os.ReadFile(profile)
	if e != nil {
		return e
	}
	var site runner.Site
	if e = json.Unmarshal(raw, &site); e != nil {
		return e
	}
	driver := &runner.Local{Site: site, Work: roots[safefs.Work], DB: roots[safefs.Database]}
	svc := lifecycle.Service{Store: store, Driver: driver}
	driver.Permit = svc.CheckPermit
	driver.CheckMaterialize = svc.CheckMaterialize
	store.CacheAbsent = driver.CacheAbsent
	disk := lifecycle.Disk{Work: driver.Work, Control: driver.DB, Results: roots[safefs.Bundle], Verify: verifyAt}
	if e = svc.Recover(ctx, func(ctx context.Context, id string) error {
		p, e := store.Pending(ctx, id)
		if e != nil {
			return e
		}
		return svc.Publish(ctx, disk, p)
	}); e != nil {
		return e
	}
	pending, e := store.Cleanups(ctx)
	if e != nil {
		return e
	}
	for _, op := range pending {
		b, e := bundle.New(driver.DB, roots[safefs.Bundle], op.Run)
		if e != nil {
			return e
		}
		purge := func(id string, load bundle.LoadState) error { return b.PurgeWork(driver.Work, id, load) }
		del := func(manual bool, load bundle.LoadState) error { return b.DeleteRun(driver.Work, manual, load) }
		if e = lifecycle.ResumeCleanup(ctx, store, b, purge, del, op); e != nil {
			return e
		}
	}
	return nil
}
