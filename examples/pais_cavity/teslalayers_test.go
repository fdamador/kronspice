// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
	"testing"
)

// The swept peak sits at the line formula's resonance, and the layers share
// the current as their capacitances.
func TestTeslaLayersTuning(t *testing.T) {
	c := DefaultLayeredColumn()
	for _, s := range c.settings()[:4] {
		want := c.Tuned(c.CFloor(s))
		sp, err := c.Sweep(s, 0.97*want, 1.03*want, 1201)
		if err != nil {
			t.Fatal(err)
		}
		p := sp.Peak(0, 1e9)
		if math.Abs(sp.F[p]/want-1) > 5e-4 {
			t.Errorf("%s: peak %.5g Hz, formula %.5g", s.Name, sp.F[p], want)
		}
		if s.On == nil {
			for i, q := range c.Layers {
				if got, w := sp.Layer[i][p]/sp.Foot[p], q.C()/c.CFloor(s); math.Abs(got/w-1) > 1e-3 {
					t.Errorf("%s layer takes %.4g of the current, want %.4g", q.Name, got, w)
				}
			}
		}
	}
}

// The branch model reproduces the exact thickness-shear impedance. Leaving out
// the overtones above n = 5 costs up to 0.4 % within 1 % of the antiresonance.
func TestQuartzBranches(t *testing.T) {
	q := DefaultLayeredColumn().Layers[1]
	c0 := q.C()
	for _, f := range []float64{0.5, 0.9, 0.99, 1.01, 1.1, 2} {
		w := 2 * math.Pi * f * q.Anti()
		y := complex(0, w*c0)
		for _, n := range []int{1, 3, 5} {
			l, c, _ := q.motional(n, c0)
			y += 1 / complex(0, w*l-1/(w*c))
		}
		x := math.Pi / 2 * f
		want := complex(0, w*c0) / complex(1-atK*atK*math.Tan(x)/x, 0)
		if cmplx.Abs(y/want-1) > 5e-3 {
			t.Errorf("f/fa %.2f: Y %.5g, exact %.5g", f, y, want)
		}
	}
}

// Reswitching holds the top voltage through the drift; fixed plates do not.
func TestTeslaLayersRetune(t *testing.T) {
	c := DefaultLayeredColumn()
	r, err := c.Retune(71e3, []float64{-0.04, 0, 0.02})
	if err != nil {
		t.Fatal(err)
	}
	for _, p := range r {
		if p.Tuned < 0.6*p.Follow || p.Follow < 0.95*r[1].Follow {
			t.Errorf("drift %.3g: retuned step-up %.4g, following %.4g", p.Drift, p.Tuned, p.Follow)
		}
		if p.Drift != 0 && p.Fixed > 0.3*r[1].Follow {
			t.Errorf("drift %.3g: fixed plates keep step-up %.4g", p.Drift, p.Fixed)
		}
	}
}
