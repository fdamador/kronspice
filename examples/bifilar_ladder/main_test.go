// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/em"
)

// At low frequency the coil across its terminals is ΣL_ij, and for the tube
// that sum is Nagaoka's current sheet less the round-wire correction.
func TestLowFrequencyInductance(t *testing.T) {
	g := NewGeometry("tube", 0, 20)
	for _, bif := range []bool{true, false} {
		l := NewLadder(g, 10, bif)
		pts, err := l.Sweep(1e4, 1e4, 1, true)
		if err != nil {
			t.Fatal(err)
		}
		r := 0.0
		for t := 0; t < 20; t++ {
			r += l.turnResistance(t, 1e4)
		}
		want := math.Hypot(r, 2*math.Pi*1e4*l.TotalL())
		if d := math.Abs(pts[0].Z-want) / want; d > 1e-3 {
			t.Errorf("bifilar=%v: |Z| %.4g Ω, |R + jωΣL| %.4g Ω", bif, pts[0].Z, want)
		}
		if r := l.TotalL() / em.Nagaoka(R0, 20*Pitch, 20); r < 0.95 || r > 1.0 {
			t.Errorf("ladder/Nagaoka = %.4f", r)
		}
	}
}

// Every pair of turns is coupled, strongest for neighbours and falling
// with distance; the series winding has 2N(2N−1)/2 couplings.
func TestCouplingFallsWithDistance(t *testing.T) {
	l := NewLadder(NewGeometry("tube", 0, 20), 10, false)
	for d := 2; d < 20; d++ {
		if l.L[0][d] >= l.L[0][d-1] || l.L[0][d] <= 0 {
			t.Fatalf("M(0,%d) = %g not below M(0,%d) = %g", d, l.L[0][d], d-1, l.L[0][d-1])
		}
	}
}

// The bifilar's inter-strand capacitance lowers its first resonance well
// below the ordinary winding's on the same wire positions.
func TestBifilarResonatesLower(t *testing.T) {
	g := NewGeometry("tube", 0, 20)
	first := func(bif bool) float64 {
		pts, err := NewLadder(g, 10, bif).Sweep(1e6, 1e8, 100, true)
		if err != nil {
			t.Fatal(err)
		}
		par, _ := Resonances(pts)
		return par[0]
	}
	fb, fo := first(true), first(false)
	if fb > fo/4 {
		t.Errorf("bifilar f1 %.3g Hz, ordinary %.3g Hz", fb, fo)
	}
}
