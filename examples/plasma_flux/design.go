// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/rand/v2"
	"sync"
)

// The ship built round the squeeze (user request, 2026-12-23): the tube's
// squeezed field charges a capacitor through a pickup coil on the tube's axis,
// and the capacitor rings the Tesla coil's primary. All sizes are Claude's.

// maxSqueeze is the largest squeeze trusted for the design: a shell that has
// to turn round whole, so half the 10:1 at which section 2 lets it break up.
const maxSqueeze = 5

const rhoCu = 1.72e-8

// gene ranges, all on a log scale.
var genes = []struct {
	name   string
	lo, hi float64
}{
	{"tube radius m", .01, .08}, {"length m", .03, .4}, {"fill Torr", 1, 100}, {"trapped field T", .1, 4},
	{"bank kV", 5, 40}, {"bank J", 300, 20e3}, {"pickup over tube radius", .08, .5}, {"pickup time s", 3e-8, 3e-6},
}

func decode(x []float64) Tube {
	g := make([]float64, len(x))
	for i, q := range x {
		g[i] = genes[i].lo * math.Pow(genes[i].hi/genes[i].lo, q)
	}
	t := Base(hydrogen)
	t.R0, t.Rw, t.Len, t.Fill, t.B0, t.V0 = g[0], g[0]+.02, g[1], g[2]*torr, g[3], g[4]*1e3
	t.C = 2 * g[5] / (t.V0 * t.V0)
	a := g[6] * g[0]
	t.Core = Core{R: a, C: g[7] * g[7] / t.CoreL(a), Res: rhoCu * 2 * math.Pi * a / (t.Len * 3e-4)}
	t.MaxCR = math.Min(maxSqueeze, t.R0/(1.25*a))
	return t
}

// CoreL is the pickup's own one-turn inductance, taken as long.
func (t Tube) CoreL(a float64) float64 { return mu0 * math.Pi * a * a / t.Len }

// SeedCoil is the energy of the seed coil's field over the whole bore out to
// 1 cm beyond the return rods [J]. It is counted as spent each shot.
func (t Tube) SeedCoil() float64 {
	r := t.Rw + .01
	return t.B0 * t.B0 / (2 * mu0) * math.Pi * r * r * t.Len
}

// Spent is what a shot takes from the ship's supply if nothing is recovered.
func (t Tube) Spent() float64 { return t.Bank() + t.SeedCoil() }

// Left is what is still in the bank and its circuit when the pickup is done.
func (t Tube) Left(r Result) float64 {
	return .5*t.C*r.End[sV]*r.End[sV] + .5*r.End[sLam]*r.End[sLam]/t.L(r.End[sR])
}

// Search evolves the tube (differential evolution, seeded) for the largest
// share of the shot that reaches the pickup's capacitor, with at least want
// joules there and at most most joules in the bank. A shell that passes the squeeze limit does not count.
func Search(want, most float64, seed uint64, gens int) (Tube, Result) {
	return search(decode, want, most, seed, gens)
}

func search(decode func([]float64) Tube, want, most float64, seed uint64, gens int) (Tube, Result) {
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
