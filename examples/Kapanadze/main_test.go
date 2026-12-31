// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"math"
	"testing"
	"time"
)

func simulate(t *testing.T, d Design, step float64) *Run {
	t.Helper()
	ctx, cancel := context.WithTimeout(context.Background(), 2*time.Minute)
	defer cancel()
	r, err := d.Simulate(ctx, cycles, last, step)
	if err != nil {
		t.Fatal(err)
	}
	return r
}

func near(t *testing.T, what string, got, want, tol float64) {
	t.Helper()
	if math.Abs(got-want) > tol*math.Abs(want) {
		t.Errorf("%s = %g, want %g within %g", what, got, want, tol)
	}
}

// The drawing at each source voltage: the books close, C1's charge bounds
// what can pass the gap, and the 50 Hz EMF stays below the cores' bound.
func TestDrawing(t *testing.T) {
	for _, vs := range []float64{1000, 2000, 3000} {
		t.Run("", func(t *testing.T) {
			t.Parallel()
			r := simulate(t, Drawn(vs), maxStep)
			if x := r.Residual(); x > 1e-3 {
				t.Errorf("books open by %g of the input", x)
			}
			e, err := r.EMF50()
			if err != nil {
				t.Fatal(err)
			}
			if e > r.D.EMFBound() {
				t.Errorf("50 Hz EMF %g V above the bound %g V", e, r.D.EMFBound())
			}
			if past := r.Power("RP", "UT", "RE1", "RE2", "RFE", "RW1", "RW2", "RL"); past > r.Bank() {
				t.Errorf("%g W past the gap from a %g W bank", past, r.Bank())
			}
			if l := r.Power("RL"); l > 1e-6 {
				t.Errorf("load power %g W", l)
			}
		})
	}
}

func TestStepConvergence(t *testing.T) {
	t.Parallel()
	a, b := simulate(t, Drawn(2000), maxStep), simulate(t, Drawn(2000), maxStep/10)
	near(t, "input", a.Power("VS"), b.Power("VS"), 2e-3)
	near(t, "load", a.Power("RL"), b.Power("RL"), 1e-2)
}

// A voltage between the rods: phasor and transient answers agree, and the
// pulser changes the load power by less than 1 %.
func TestGroundVoltage(t *testing.T) {
	t.Parallel()
	d := Drawn(0)
	want, _, _, err := d.Linear(1)
	if err != nil {
		t.Fatal(err)
	}
	d.VG = 1
	off := simulate(t, d, maxStep/4)
	near(t, "load power, transient against phasor", off.Power("RL"), want, 1e-3)
	d.VS = 3000
	on := simulate(t, d, maxStep)
	near(t, "load power with the pulser on", on.Power("RL"), off.Power("RL"), 1e-2)
}

func TestBestLoad(t *testing.T) {
	d := Drawn(0)
	rl, err := d.BestLoad()
	if err != nil {
		t.Fatal(err)
	}
	p := func(r float64) float64 {
		d.RL = r
		x, _, _, err := d.Linear(1)
		if err != nil {
			t.Fatal(err)
		}
		return x
	}
	if b := p(rl); b < p(1.05*rl) || b < p(0.95*rl) || b > 1/(4*2*d.RodR) {
		t.Errorf("load %g Ω takes %g W: not the maximum, or above V²/4R", rl, b)
	}
}

// The rounded evolved designs keep every limit, close their books, and give
// agree with a separate solver.
func TestEvolved(t *testing.T) {
	for _, c := range []struct {
		n    string
		d    Design
		load float64
	}{{"earth", EvolvedEarth, 40}, {"most", EvolvedMost, 550}, {"balanced", EvolvedBalanced, 350}, {"small", EvolvedSmall, 28}} {
		t.Run(c.n, func(t *testing.T) {
			t.Parallel()
			ctx, cancel := context.WithTimeout(context.Background(), 5*time.Minute)
			defer cancel()
			q, err := c.d.quick(ctx)
			if err != nil {
				t.Fatal(err)
			}
			m := q.Meters()
			if o := c.d.Over(m); o > 0 {
				t.Errorf("over its limits by %g: %+v", o, m)
			}
			if m.Load < c.load || m.Load > m.Pin {
				t.Errorf("load %g W of %g W in, want at least %g W and no gain", m.Load, m.Pin, c.load)
			}
			load, in := c.d.Twin(cycles, last, twinStep)
			near(t, "load, kronspice against the twin", m.Load, load, 2e-2)
			near(t, "input, kronspice against the twin", m.Pin, in, 1e-2)
			half, _ := c.d.Twin(cycles, last, twinStep/2)
			near(t, "twin's load at half the step", load, half, 1e-3)
		})
	}
}

// Decoded genes stay the drawing plus the leakage and copper of added turns.
func TestDecode(t *testing.T) {
	want := Drawn(3000)
	d := tiers[0].Design([]float64{1, 3, want.Ratio, want.Fire})
	near(t, "primary leakage", d.LP, want.LP, 1e-12)
	near(t, "primary resistance", d.RP, want.RP, 1e-12)
	near(t, "heavy wire inductance", d.LW, want.LW, 1e-2)
	near(t, "tank inductance", d.L2(), want.L2(), 1e-12)
}
