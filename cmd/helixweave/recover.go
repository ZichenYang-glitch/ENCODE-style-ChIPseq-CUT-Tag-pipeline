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
	if !controlVerifier.Verify(root).OK {
		return errors.New("generation verification failed")
	}
	return nil
}
func control(store *sqlite.Store, roots map[safefs.Role]*safefs.Root, profile string) (*runner.Local, lifecycle.Service, error) {
	if roots[safefs.Work] == nil || roots[safefs.Bundle] == nil {
		return nil, lifecycle.Service{}, errors.New("recovery requires work and bundle volumes")
	}
	var site runner.Site
	if e := loadConfig(profile, &site); e != nil {
		return nil, lifecycle.Service{}, e
	}
	driver := &runner.Local{Site: site, Work: roots[safefs.Work], DB: roots[safefs.Database]}
	store.CacheAbsent = driver.CacheAbsent
	return driver, bindController(store, driver), nil
}

func bindController(store *sqlite.Store, driver *runner.Local) lifecycle.Service {
	svc := lifecycle.Service{Store: store, Driver: driver}
	driver.Permit = svc.CheckPermit
	driver.CheckMaterialize = svc.CheckMaterialize
	return svc
}
func cleanupFiles(driver *runner.Local, b *bundle.Store) (lifecycle.WorkPurge, lifecycle.RunDelete) {
	return func(id string, load bundle.LoadState) error { return b.PurgeWork(driver.Work, id, load) }, func(manual bool, load bundle.LoadState) error { return b.DeleteRun(driver.Work, manual, load) }
}
func reconcile(ctx context.Context, store *sqlite.Store, driver *runner.Local, svc lifecycle.Service, disk lifecycle.Disk, results *safefs.Root, report func(*lifecycle.PublicationQuarantined)) error {
	if e := svc.Recover(ctx, func(ctx context.Context, id string) error {
		p, e := store.Pending(ctx, id)
		if e != nil {
			return e
		}
		e = svc.Publish(ctx, disk, p)
		// The server can continue serving the previous verified view.
		// A recovery-only caller receives the diagnostic as an error.
		if q, ok := e.(*lifecycle.PublicationQuarantined); ok && report != nil {
			report(q)
			return nil
		}
		return e
	}); e != nil {
		return e
	}
	return recoverCleanups(ctx, store, driver, results)
}
func recoverCleanups(ctx context.Context, store *sqlite.Store, driver *runner.Local, results *safefs.Root) error {
	pending, e := store.Cleanups(ctx)
	if e != nil {
		return e
	}
	var errs []error
	for _, op := range pending {
		b, err := bundle.New(driver.DB, results, op.Run)
		if err == nil {
			purge, del := cleanupFiles(driver, b)
			err = lifecycle.ResumeCleanup(ctx, store, b, purge, del, op)
		}
		if err != nil {
			errs = append(errs, err)
		}
	}
	return errors.Join(errs...)
}

func loadConfig(path string, v any) error {
	raw, e := os.ReadFile(path)
	if e != nil {
		return e
	}
	switch v.(type) {
	case *deployment, *runner.Site:
		// Never merge a second reference, process or image into the first.
		return decodeManifest(raw, v)
	}
	return json.Unmarshal(raw, v)
}
