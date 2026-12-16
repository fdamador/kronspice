// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"errors"
	"math"
	"time"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/evo"
)

// FDA's objective: least AC input power to the motor for the most coil
// output power. NSGA-II (evo) over stage B's size, spacing, phase and cam,
// generator A's gap and turns, the load and the run capacitor.
var space = evo.Space{
	{Name: "RB_m", Min: 0.03, Max: 0.06},
	{Name: "LB_m", Min: 0.01, Max: 0.04},
	{Name: "TB_m", Min: 0.003, Max: 0.012},
	{Name: "GB_m", Min: 0.5e-3, Max: 30e-3},
	{Name: "phiB_deg_plus1", Min: 1, Max: 61},
	{Name: "cam_frac", Min: 1e-3, Max: 0.8}, // cam swing as a fraction of GB
	{Name: "GA_m", Min: 0.5e-3, Max: 3e-3},
	{Name: "Nc", Min: 5, Max: 120, Integer: true},
	{Name: "RL_ohm", Min: 10, Max: 1e5},
	{Name: "Crun_F", Min: 1e-6, Max: 60e-6},
}

// FromGenes decodes a gene vector.
func FromGenes(x []float64) Design {
	d := Default()
	d.RB, d.LB, d.TB, d.GB = x[0], x[1], x[2], x[3]
	d.PhiB = (x[4] - 1) * math.Pi / 180
	d.CamDg, d.CamPsi = x[5]*d.GB, d.PhiB // widest when like poles face
	d.GA, d.Nc, d.RL, d.Crun = x[6], x[7], x[8], x[9]
	return d
}

// Books tolerances: a design is accepted only if its energy books close
// and its shaft has settled, so evolution cannot be rewarded for
// integration error or for kinetic energy borrowed from the flywheel
// (CLAUDE.md §1 rule 4: a simulator flaw must never look like progress).
const (
	TolResidual = 0.005 // |books residual| / Pin
	TolDrift    = 0.01  // |d(½Jω̄²)/dt| / Pin
)

func problem() evo.Problem {
	run := func(e *evo.Eval) (Meters, error) {
		v, err := e.Memo("run", func() (any, error) {
			r, err := FromGenes(e.Values).Run(e.Ctx, GARun())
			return r.Meters, err
		})
		if err != nil {
			return Meters{}, err
		}
		return v.(Meters), nil
	}
	return evo.Problem{
		Space: space,
		// The circuit is built for validation; the objectives run their
		// own transient (Run) and share it through Memo.
		Build: func(x []float64) (*circuit.Circuit, error) { return FromGenes(x).Circuit(FromGenes(x).Sync()) },
		Objectives: []evo.Objective{
			{Name: "motor input power / 100 W (least)", Weight: 1, Eval: func(e *evo.Eval) (float64, error) {
				m, err := run(e)
				return m.Pin / 100, err
			}},
			{Name: "100 W / coil output power (most)", Weight: 1, Eval: func(e *evo.Eval) (float64, error) {
				m, err := run(e)
				return 100 / math.Max(m.Pout, 1e-3), err
			}},
			{Name: "energy books do not close", Weight: 1, Constraint: true, Eval: func(e *evo.Eval) (float64, error) {
				m, err := run(e)
				return math.Max(0, math.Abs(m.Residual)/m.Pin-TolResidual), err
			}},
			{Name: "shaft not settled", Weight: 1, Constraint: true, Eval: func(e *evo.Eval) (float64, error) {
				m, err := run(e)
				return math.Max(0, math.Abs(m.Drift)/m.Pin-TolDrift), err
			}},
		},
	}
}

// Evolve runs NSGA-II and returns the final population's Pareto front.
func Evolve(pop, gens int, seed uint64, log func(*evo.State)) ([]evo.Individual, *evo.State, error) {
	opt := evo.Options{Population: pop, Generations: gens, Seed: seed, Algorithm: evo.NSGA2, Sigma: 0.15, Timeout: 300 * time.Second}
	st, err := evo.Run(context.Background(), problem(), opt, nil, func(st *evo.State) error {
		if log != nil {
			log(st)
		}
		return nil
	})
	if err != nil && !errors.Is(err, context.Canceled) {
		return nil, st, err
	}
	return evo.ParetoFront(st.Population), st, nil
}
