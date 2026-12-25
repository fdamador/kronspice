// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// The Lorentz forces on pole + hull (∝ q·dn/dt) and on the winding
// (∝ n·dq/dt), computed from the charges and currents, add up to −d(qn)/dt
// of the field momentum: each amplitude must equal it.
func TestPoleCoilMomentumBalance(t *testing.T) {
	p := DefaultPoleCoil()
	g := p.MomentumAmp()
	a, b := p.ForceAmps()
	if g <= 0 {
		t.Fatalf("E×B should point up: G = %g", g)
	}
	if math.Abs(a/g-1) > 2e-3 || math.Abs(b/g-1) > 2e-3 {
		t.Errorf("pole %g, winding %g, want both G = %g", a, b, g)
	}
}

// A short pole alone radiates as an electric dipole (Jackson 9.24), and no
// drive pushes harder than P/c.
func TestPoleCoilRadiation(t *testing.T) {
	p := DefaultPoleCoil()
	q := p
	q.NI = 0
	f := 1e5
	w := 2 * math.Pi * f
	dip := p.Q * (p.Z0 + p.Z1) / 2 // plate at z = 0
	want := pcMu0 * dip * dip * math.Pow(w, 4) / (12 * math.Pi * pcC)
	if got, _ := q.Radiated(f, 0); math.Abs(got/want-1) > 1e-3 {
		t.Errorf("dipole power %g, want %g", got, want)
	}
	for _, f := range []float64{1e4, 1e7, 1e8, 2e8} {
		for _, d := range []float64{0, math.Pi / 2, math.Pi} {
			pw, fz := p.Radiated(f, d)
			if math.Abs(fz)*pcC > pw {
				t.Errorf("f %g, delta %g: force %g beyond P/c", f, d, fz)
			}
		}
	}
}
