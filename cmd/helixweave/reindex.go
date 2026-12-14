package main

import (
	"context"
	"errors"
	"flag"

	"github.com/ZichenYang-glitch/helixweave/internal/bundle"
	lifecycle "github.com/ZichenYang-glitch/helixweave/internal/run"
	"github.com/ZichenYang-glitch/helixweave/internal/runner"
	"github.com/ZichenYang-glitch/helixweave/internal/safefs"
)

func reindex(args []string) (any, error) {
	flags := flag.NewFlagSet("admin reindex", flag.ContinueOnError)
	cfg := flags.String("config", "", "operator deployment JSON")
	id := flags.String("run", "", "run ID")
	gen := flags.String("generation", "", "retained generation ID")
	if flags.Parse(args) != nil || flags.NArg() != 0 || *cfg == "" || !runner.ID.MatchString(*id) || !runner.ID.MatchString(*gen) {
		return nil, errors.New("reindex requires --config, --run and --generation")
	}
	var d deployment
	if err := loadConfig(*cfg, &d); err != nil {
		return nil, err
	}
	roots, err := safefs.OpenVolumes(d.Volumes, safefs.Options{TemporaryCI: d.TemporaryCI})
	if err != nil {
		return nil, err
	}
	for _, r := range roots {
		defer func() { _ = r.Close() }()
	}
	dbRoot, results := roots[safefs.Database], roots[safefs.Bundle]
	if dbRoot == nil || results == nil {
		return nil, errors.New("control and results volumes required")
	}
	existing, err := dbRoot.Read("control.sqlite")
	if err != nil {
		return nil, err
	}
	if err = existing.Close(); err != nil {
		return nil, err
	}
	ctx := context.Background()
	db, err := openStore(ctx, dbRoot)
	if err != nil {
		return nil, err
	}
	defer func() { _ = db.Close() }()
	err = db.Reindex(ctx, *id, *gen, func(p lifecycle.Publication, pruned map[string]string) (lifecycle.Generation, error) {
		b, err := bundle.New(dbRoot, results, p.Run)
		if err != nil {
			return lifecycle.Generation{}, err
		}
		b.Verifier = controlVerifier
		pin, err := b.Pin(p.ID)
		if err != nil {
			return lifecycle.Generation{}, err
		}
		defer func() { _ = pin.Close() }()
		return lifecycle.RetainedProjection(results, p, pin, pruned)
	})
	if err != nil {
		return nil, err
	}
	return map[string]string{"run_id": *id, "generation_id": *gen}, nil
}
