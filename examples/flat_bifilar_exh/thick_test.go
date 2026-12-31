// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/em"
)

// Eddy loss across a rod against ω²B²πa⁴/8ρ when it is thin beside the skin
// depth and 2πa·R_s·H² when thick.
func TestTubeAC(t *testing.T) {
	const a, rho = 0.01, 3e-8
	thin := func(f float64) float64 { return sq(2*math.Pi*f) * math.Pi * a * a * a * a / (8 * rho) }
	if _, e := tubeAC(2*a, a, rho, 5); math.Abs(e/thin(5)-1) > 0.04 {
		t.Errorf("thin rod: %g W/m, want %g", e, thin(5))
	}
	const od, wall, f = 0.1, 0.02, 2e3 // δ = 1.95 mm
	rs := math.Sqrt(math.Pi * f * em.Mu0 * rho)
	want := math.Pi * od * rs / sq(em.Mu0)
	if _, e := tubeAC(od, wall, rho, f); math.Abs(e/want-1) > 0.15 {
		t.Errorf("thick tube: %g W/m, want %g", e, want)
	}
}

// The winding solved whole: at next to no frequency its DC resistance; one
// far turn against the lone tube; and finer cells at 50 Hz.
func TestCrowded(t *testing.T) {
	rho := AlResistivity * (1 + AlTemp*(warm-20))
	c := NewCluster(0.3, offset, true)
	w := c.Low[1]
	if r := crowded(w, ground.Wall, rho, 0.01, c.Up[1], 0.3, 0, 2, 14); math.Abs(r/w.Ohms-1) > 2e-3 {
		t.Errorf("DC: %g, want %g", r, w.Ohms)
	}
	one := &Winding{R: []float64{5}, A: ground.OD / 2}
	o, _ := tubeAC(ground.OD, ground.Wall, rho, mains)
	if r := crowded(one, ground.Wall, rho, mains, one, 0.3, 0, 4, 40) / (10 * math.Pi); math.Abs(r/o-1) > 0.01 {
		t.Errorf("one turn: %g Ω/m, lone tube %g", r, o)
	}
	a := crowded(w, ground.Wall, rho, mains, c.Up[1], 0.3, 0.02, 2, 14)
	b := crowded(w, ground.Wall, rho, mains, c.Up[1], 0.3, 0.02, 3, 24)
	if math.Abs(a/b-1) > 0.03 {
		t.Errorf("cells: %g and %g Ω", a, b)
	}
}
