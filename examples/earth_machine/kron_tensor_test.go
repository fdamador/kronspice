// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/kron"
)

// The connection tensor turns the primitive speed tensors into Rikitake's.
func TestKronTransformed(t *testing.T) {
	k := Rikitake().Kron()
	want := map[string][][]float64{
		"L'":   {{1, 0}, {0, 1}},
		"R'":   {{1, 0}, {0, 1}},
		"G'^1": {{0, -1}, {0, 0}},
		"G'^2": {{0, 0}, {-1, 0}},
	}
	got := map[string][][]float64{"L'": k.L, "R'": k.R, "G'^1": k.G[0], "G'^2": k.G[1]}
	for n, w := range want {
		for i := range w {
			for j := range w[i] {
				if math.Abs(got[n][i][j]-w[i][j]) > 1e-15 {
					t.Errorf("%s[%d][%d] = %g, want %g", n, i, j, got[n][i][j], w[i][j])
				}
			}
		}
	}
}

// The primitive speed tensors are the circuit's machine specs, and the
// metric has no Christoffel symbols (constant inductances).
func TestKronFromCircuit(t *testing.T) {
	p := Rikitake()
	p.K = 0.3
	c, err := p.Circuit()
	if err != nil {
		t.Fatal(err)
	}
	k := p.Kron()
	base := map[string]int{"N1": 0, "N2": 2}
	for _, e := range c.Elements {
		b, ok := base[e.Name]
		if !ok {
			continue
		}
		s, err := c.MachineFor(e)
		if err != nil {
			t.Fatal(err)
		}
		sh := b / 2
		for i := 0; i < 2; i++ {
			for j := 0; j < 2; j++ {
				if s.G[i][j] != k.Gp[sh][b+i][b+j] {
					t.Errorf("%s G[%d][%d] = %g, primitive tensor %g", e.Name, i, j, s.G[i][j], k.Gp[sh][b+i][b+j])
				}
			}
		}
		for _, a := range kron.Christoffel(s, 0.7) {
			for _, r := range a {
				for _, v := range r {
					if v != 0 {
						t.Fatalf("%s: Christoffel symbol %g ≠ 0", e.Name, v)
					}
				}
			}
		}
	}
}

// Kron's transformed equation equals the direct equations and its speed
// terms do no work, for every variant of the machine.
func TestKronTwin(t *testing.T) {
	mods := []func(*Params){
		func(*Params) {},
		func(q *Params) { q.G2, q.W2 = -1, -1 },
		func(q *Params) { q.G2, q.Wind2 = -1, -1 },
		func(q *Params) { q.Wind2 = -1 },
		func(q *Params) { q.K = -0.2 },
		func(q *Params) { q.Stacked, q.KS, q.KM = true, 0.519, 0.387 },
		func(q *Params) { q.GMod, q.Wd = 0.5, 0.8 },
	}
	for mi, m := range mods {
		q := Rikitake()
		m(&q)
		k := q.Kron()
		for j := 0; j < 40; j++ {
			x := float64(j)
			s := [4]float64{2 * math.Sin(1.3*x), 2 * math.Cos(0.7*x), 3 * math.Sin(0.4*x+1), 3 * math.Cos(0.9*x)}
			a, b := k.Rate(0.37*x, s), q.rhs(0.37*x, s)
			for i := range a {
				if math.Abs(a[i]-b[i]) > 1e-12*(1+math.Abs(b[i])) {
					t.Fatalf("case %d state %d: Kron %v, direct %v", mi, j, a, b)
				}
			}
			if w := k.CouplingPower(s); math.Abs(w) > 1e-12 {
				t.Fatalf("case %d: coupling power %g", mi, w)
			}
		}
	}
}

// Integrated, Kron's equation follows the kronspice circuit as the RK4
// reference does (t ≤ 10, before chaos separates them).
func TestKronVsCircuit(t *testing.T) {
	p := Rikitake()
	tr, _, err := p.RunCircuit(10, 0.01)
	if err != nil {
		t.Fatal(err)
	}
	k := p.Kron()
	s := [4]float64{p.I1, p.I2, p.W1, p.W2}
	const sub = 10
	var dmax float64
	for n := 1; n < len(tr.T); n++ {
		h := (tr.T[n] - tr.T[n-1]) / sub
		for q := 0; q < sub; q++ {
			s = rk4(k.Rate, tr.T[n-1]+float64(q)*h, s, h)
		}
		dmax = math.Max(dmax, math.Abs(s[0]-tr.I1[n]))
	}
	if dmax > 1e-2 {
		t.Errorf("Kron equation vs circuit: max |ΔI1| = %g", dmax)
	}
	t.Logf("Kron equation vs kronspice circuit, t ≤ 10: max |ΔI1| = %.2g", dmax)
}
