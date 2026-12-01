// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
	"testing"

	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

// The lock-in is exact for a piecewise-linear signal: a sine sampled 50
// times per period at 2f gives nothing at f over whole periods, and its own
// amplitude at 2f.
func TestLockInExact(t *testing.T) {
	const f = 1000.0
	var tt, x []float64
	for i := 0; i <= 2000; i++ {
		ti := float64(i) / (100 * f)
		tt = append(tt, ti)
		x = append(x, 3*math.Sin(2*math.Pi*2*f*ti))
	}
	if a := cmplx.Abs(lockIn(tt, x, f, 0, 20/f)); a > 1e-12 {
		t.Errorf("leak into f: %g", a)
	}
	// the PL interpolant's own 2f amplitude: 3·sinc²(π/50)
	want := 3 * math.Pow(math.Sin(math.Pi/50)/(math.Pi/50), 2)
	if a := cmplx.Abs(lockIn(tt, x, 2*f, 0, 20/f)); math.Abs(a-want) > 1e-9 {
		t.Errorf("2f amplitude %g, want %g", a, want)
	}
}

// The oxide law: C = c0·(1 + κ·|v|/V_form), the same slope at every bias.
func TestOxideCurve(t *testing.T) {
	cur := OxideCurve(1e-6, 140, 0.02, 2000)
	for _, v := range []float64{10, 70, 130} {
		c := (curveQ(cur, v+1) - curveQ(cur, v-1)) / 2
		if want := 1e-6 * (1 + 0.02*v/140); math.Abs(c/want-1) > 1e-6 {
			t.Errorf("C(%g) = %g, want %g", v, c, want)
		}
	}
	pts := OxideBiasSweep(140, 0.02, KOH30)
	for _, p := range pts {
		if math.Abs(p.DCdV/pts[0].DCdV-1) > 1e-12 {
			t.Errorf("dC/dV not constant: %g at %g V", p.DCdV, p.V)
		}
	}
}

// The double layer rises toward C_H and is steepest in its diffuse part,
// strongest in pure water; every bare tank is overdamped (Q < 0.5).
func TestDoubleLayerSweep(t *testing.T) {
	for _, w := range []common.Water{KOH30, common.Tap, common.Distilled} {
		pts := DoubleLayerBiasSweep(w)
		for i := 1; i < len(pts); i++ {
			if pts[i].C < pts[i-1].C {
				t.Errorf("%s: C falls at %g V", w.Name, pts[i].V)
			}
			if pts[i].Qloc >= 0.5 {
				t.Errorf("%s: Q %g at %g V", w.Name, pts[i].Qloc, pts[i].V)
			}
		}
	}
}

// Meyer's KOH tank pumped at 2f0: the gain at the best and worst signal
// phase matches 1/(1 ∓ mQ/2) and the varactor's books close (Manley–Rowe).
func TestPumpMeyerKOH(t *testing.T) {
	if testing.Short() {
		t.Skip("kronspice transients, ~30 s")
	}
	r, err := PumpTest(PumpSetup{Water: KOH30, Vform: 140, Kappa: 0.02, Vsig: 1e-2, Swing: 0.4, Cycles: 50, Phases: []float64{0, 90}})
	if err != nil {
		t.Fatal(err)
	}
	if r.X > 0.03 || r.X < 0.01 {
		t.Errorf("mQ/2 = %g, want ≈ 0.017", r.X)
	}
	if math.Abs(r.GainMax-r.TheoryMax) > 0.003 || math.Abs(r.GainMin-r.TheoryMin) > 0.003 {
		t.Errorf("gain %g / %g, theory %g / %g", r.GainMax, r.GainMin, r.TheoryMax, r.TheoryMin)
	}
	if math.Abs(r.VarSum) > 1e-3*math.Abs(r.VarW[0]) {
		t.Errorf("varactor books: %v sum %g", r.VarW, r.VarSum)
	}
	if r.Mismatch > 0.01 {
		t.Errorf("ledger mismatch %g", r.Mismatch)
	}
}
