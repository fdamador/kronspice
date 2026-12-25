// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
	"testing"

	"github.com/fdamador/kronspice/em"
)

// The three rings reproduce their own examples' printed values.
func TestAgainstExamples(t *testing.T) {
	want := []struct {
		f, q, peak4 float64
		tol         float64
	}{
		{1.314e6, 62.7, 3.17, 0.01}, // ring_towers: quarter points 3.008–3.328 V; the mean, since its end-fire pairs slope the envelope
		{37.685e6, 9410, 2379, 0.001},
		{381.4e6, 1.48e4, 148.9e3, 0.002},
	}
	for i, r := range Rings() {
		c, err := Drive(r, 4)
		if err != nil {
			t.Fatal(err)
		}
		w := want[i]
		if math.Abs(c.F/w.f-1) > 1e-3 || math.Abs(c.Q/w.q-1) > 2e-3 || math.Abs(c.Max/w.peak4-1) > w.tol {
			t.Errorf("%s: f %g, Q %g, peak %g; example %g, %g, %g", r.Name, c.F, c.Q, c.Max, w.f, w.q, w.peak4)
		}
	}
}

// One timing rule and one amplitude formula serve all three rings.
func TestOneRule(t *testing.T) {
	for _, r := range Rings() {
		for _, m := range Counts {
			c, err := Drive(r, m)
			if err != nil {
				t.Fatal(err)
			}
			if e := math.Abs(c.Pin-c.Loss) / c.Pin; e > 1e-7 {
				t.Errorf("%s, %d: ledger %g", r.Name, m, e)
			}
			loss := r.LossPerLap()
			want := r.Travelling(c.Q)
			if c.Standing {
				want *= math.Sqrt2
				if c.Min > 0.02*c.Max {
					t.Errorf("%s, %d: no node: %g of %g V", r.Name, m, c.Min, c.Max)
				}
			} else {
				if c.Min < (1-loss-0.01)*c.Max {
					t.Errorf("%s, %d: uneven travelling wave %g to %g V", r.Name, m, c.Min, c.Max)
				}
				turns := cmplx.Phase(c.V[1]/c.V[0]) * float64(r.N) / (2 * math.Pi)
				if math.Abs(turns+float64(r.Mode)) > 0.1*float64(r.Mode) {
					t.Errorf("%s, %d: phase turns %g, want %d", r.Name, m, turns, -r.Mode)
				}
			}
			if math.Abs(c.Max/want-1) > 0.005+loss/5 {
				t.Errorf("%s, %d: peak %g, formula %g", r.Name, m, c.Max, want)
			}
		}
	}
}

// The Pais cavity multipactors on the way up without bias; 5 kV clears it,
// also on a scan three times finer than Bias's, and 3 kV does not.
func TestPaisBias(t *testing.T) {
	r := Rings()[2]
	worst := func(v0, v1, dv, bias float64) (g float64) {
		for v := v0; v <= v1; v += dv {
			x, _ := em.Multipactor(r.Gap, r.Freq(), v, bias, em.CopperAsReceived)
			g = math.Max(g, x)
		}
		return
	}
	if g := worst(5000, 8000, 250, 0); g < 1.5 {
		t.Errorf("unbiased growth %g, want about 1.9", g)
	}
	if g := worst(250, 60000, 170, 5000); g > 1 {
		t.Errorf("growth %g at 5 kV", g)
	}
	if g := worst(500, 60000, 500, 3000); g <= 1 {
		t.Errorf("growth %g at 3 kV, expected above 1", g)
	}
}
