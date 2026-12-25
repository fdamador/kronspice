// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/rand/v2"
	"sync"

	"github.com/fdamador/kronspice/examples/flux_squeeze_ship/squeeze"
)

// The ship built round the squeeze (user request, 2026-12-23): the tube's
// squeezed field charges a capacitor through a pickup coil on the tube's axis,
// and the capacitor rings the Tesla coil's primary. All sizes are Claude's.

// maxSqueeze is the largest squeeze trusted for the design: a shell that has
// to turn round whole, so half the 10:1 at which section 2 lets it break up.
const maxSqueeze = 5

// gene ranges, all on a log scale.
var genes = []struct {
	name   string
	lo, hi float64
}{
	{"tube radius m", .01, .08}, {"length m", .03, .4}, {"fill Torr", 1, 100}, {"trapped field T", .1, 4},
	{"bank kV", 5, 40}, {"bank J", 300, 20e3}, {"pickup over tube radius", .08, .5}, {"pickup time s", 3e-8, 3e-6},
}

func decode(x []float64) squeeze.Tube {
	g := make([]float64, len(x))
	for i, q := range x {
		g[i] = genes[i].lo * math.Pow(genes[i].hi/genes[i].lo, q)
	}
	t := squeeze.Base(squeeze.Hydrogen)
	t.R0, t.Rw, t.Len, t.Fill, t.B0, t.V0 = g[0], g[0]+.02, g[1], g[2]*squeeze.Torr, g[3], g[4]*1e3
	t.C = 2 * g[5] / (t.V0 * t.V0)
	a := g[6] * g[0]
	t.Core = squeeze.Core{R: a, C: g[7] * g[7] / t.CoreL(a), Res: squeeze.RhoCu * 2 * math.Pi * a / (t.Len * 3e-4)}
	t.MaxCR = math.Min(maxSqueeze, t.R0/(1.25*a))
	return t
}

// Search evolves the tube (differential evolution, seeded) for the largest
// share of the shot that reaches the pickup's capacitor, with at least want
// joules there and at most most joules in the bank. A shell that passes the squeeze limit does not count.
func Search(want, most float64, seed uint64, gens int) (squeeze.Tube, squeeze.Result) {
	return search(decode, want, most, seed, gens)
}

func search(decode func([]float64) squeeze.Tube, want, most float64, seed uint64, gens int) (squeeze.Tube, squeeze.Result) {
	const np = 64
	rng := rand.New(rand.NewPCG(seed, 5890))
	score := func(x []float64) float64 {
		t := decode(x)
		r := t.Run()
		if r.Broke || r.Core <= 0 || len(r.Points) > 20000 || r.Closed > 1e-3 {
			return 0
		}
		s := r.Core / t.Spent()
		if t.Bank() > most {
			s *= most / t.Bank() * .5
		}
		if r.Core < want {
			s *= r.Core / want
		}
		return s
	}
	pop, fit := make([][]float64, np), make([]float64, np)
	eval := func(xs [][]float64) []float64 {
		f := make([]float64, len(xs))
		var w sync.WaitGroup
		for i := range xs {
			w.Add(1)
			go func() { defer w.Done(); f[i] = score(xs[i]) }()
		}
		w.Wait()
		return f
	}
	for i := range pop {
		pop[i] = make([]float64, len(genes))
		for j := range pop[i] {
			pop[i][j] = rng.Float64()
		}
	}
	copy(fit, eval(pop))
	best := func() int {
		b := 0
		for i := range fit {
			if fit[i] > fit[b] {
				b = i
			}
		}
		return b
	}
	for range gens {
		b := best()
		tr := make([][]float64, np)
		for i := range tr {
			p, q, r := rng.IntN(np), rng.IntN(np), rng.IntN(np)
			k := rng.IntN(len(genes))
			tr[i] = append([]float64(nil), pop[i]...)
			F := .4 + .5*rng.Float64()
			for j := range tr[i] {
				if j == k || rng.Float64() < .8 {
					base := pop[p][j]
					if i%2 == 0 {
						base = pop[i][j] + F*(pop[b][j]-pop[i][j])
					}
					tr[i][j] = math.Min(1, math.Max(0, base+F*(pop[q][j]-pop[r][j])))
				}
			}
		}
		for i, f := range eval(tr) {
			if f >= fit[i] {
				pop[i], fit[i] = tr[i], f
			}
		}
	}
	t := decode(pop[best()])
	return t, t.Run()
}
