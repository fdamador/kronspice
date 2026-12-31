// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/em"
)

// The quadratic forms of Step 3 against the transient itself, and the
// one-way signal against the plain optimum.
func TestShaper(t *testing.T) {
	b := NewBench(Config{Bifilar: true, Pitch: 0.3, Load: 20})
	s := NewShaper(b)
	u, net, back := s.Best(0)
	x := b.Fire(shape("free", u))
	if math.Abs(x.Net/net-1) > 0.01 || math.Abs(x.Back-back) > 0.01 {
		t.Errorf("net %g and %g, back %g and %g", x.Net, net, x.Back, back)
	}
	for _, r := range standards() {
		if y := b.Fire(r); y.Net > x.Net*1.001 {
			t.Errorf("%s sends %g outward, the optimum %g", r.Name, y.Net, x.Net)
		}
	}
	_, n1, b1 := s.Best(20)
	if back < 0.01 || n1 > net || b1 > back/2 {
		t.Errorf("one way: net %g, back %g; free: %g, %g", n1, b1, net, back)
	}
}

// The sideways force is the slope of the field energy with the ring
// radii, and the lines of force hand the whole lift to the plate.
func TestLiftForces(t *testing.T) {
	d := NewLift(0.04, 0.008, 0.3, 0.25, 50)
	c := d.C
	J := make([]float64, c.N())
	for i := range J {
		J[i] = 1000 + 20*float64(i)
	}
	w := func(k int, e float64) float64 {
		R := append([]float64(nil), c.R...)
		R[k] += e
		s := 0.0
		for i, a := range R {
			for j, b := range R {
				g := 0.0
				if i == j {
					g = c.A
				}
				s += J[i] * J[j] / 2 * (em.MutualCircles(a, b, g) - em.MutualCircles(a, b, 2*c.H))
			}
		}
		return s
	}
	for _, k := range []int{0, 5, c.N() - 1} {
		f, want := c.RadialForce(J)[k], (w(k, 1e-4)-w(k, -1e-4))/2e-4
		if math.Abs(f/want-1) > 1e-3 {
			t.Errorf("turn %d: %g N outward, energy slope %g", k, f, want)
		}
	}
	lift, _ := d.Im.Force(J, make([]float64, len(J)))
	for _, z := range []float64{-c.H, -c.H / 2} {
		p := c.Downflow(J, 0.01, 3000, []float64{z})[0]
		if math.Abs(p[len(p)-1]/lift-1) > 0.01 {
			t.Errorf("force through z = %g: %g, lift %g", z, p[len(p)-1], lift)
		}
	}
}

// The share of energy flowing back, from the closed form, against the flow
// summed over a cycle.
func TestCycle(t *testing.T) {
	b := NewBench(Config{Bifilar: true, Pitch: 0.3})
	for _, r := range []float64{0, 1000} {
		x := b
		if r > 0 {
			x = b.withLoad(r)
		}
		p, err := x.C.AC(200e3)
		if err != nil {
			t.Fatal(err)
		}
		_, _, back := x.S.cycle(p)
		pos, neg := 0.0, 0.0
		for k := 0; k < 2000; k++ {
			if v := flow(x.S.Instant(p, math.Pi*float64(k)/2000), x.S.Mid); v > 0 {
				pos += v
			} else {
				neg -= v
			}
		}
		if math.Abs(back-neg/pos) > 1e-3 {
			t.Errorf("load %g: %g flows back, summed %g", r, back, neg/pos)
		}
	}
}
