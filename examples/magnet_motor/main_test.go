// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"math"
	"testing"
)

// L(θ) of stage B is the Fourier series of −U_B(θ)/Im², with and without
// the cam.
func TestBSpecMatchesEnergy(t *testing.T) {
	for _, cam := range []float64{0, 2e-3} {
		d := Default()
		d.RB, d.LB, d.TB, d.GB, d.PhiB = 0.06, 0.05, 0.012, 4e-3, 0.2
		d.CamDg, d.CamPsi = cam, d.PhiB
		s := d.BSpec()
		if err := s.CheckPositive(); err != nil {
			t.Fatal(err)
		}
		for q := 0; q < 50; q++ {
			th := 2 * math.Pi * float64(q) / 50
			m := s.L0[0][1]
			for _, h := range s.Harmonics {
				m += h.Cos[0][1]*math.Cos(float64(h.K)*th) + h.Sin[0][1]*math.Sin(float64(h.K)*th)
			}
			want := -d.UB(th) / (Im * Im)
			if math.Abs(m-want) > 2e-4*d.WB()/(Im*Im) {
				t.Fatalf("cam %g θ %.3f: M %g, want %g", cam, th, m, want)
			}
		}
	}
}

// The generator's inductance matrix stays positive definite over the
// genes' range.
func TestGenSpecPositive(t *testing.T) {
	for _, nc := range []float64{5, 30, 120} {
		for _, ga := range []float64{0.5e-3, 3e-3} {
			d := Default()
			d.Nc, d.GA = nc, ga
			if err := d.GenSpec().CheckPositive(); err != nil {
				t.Fatalf("Nc %g gA %g: %v", nc, ga, err)
			}
		}
	}
}

// One full run: the books close, the shaft has settled, stage B gives no
// net torque over whole turns, and the input power is that of the same
// machine without B (FDA's question; the standard prediction).
func TestStageBNetZero(t *testing.T) {
	if testing.Short() {
		t.Skip("about 20 s")
	}
	rs := GARun()
	off := Default()
	off.BOn = false
	on := Default()
	on.RB, on.LB, on.TB, on.GB = 0.05, 0.04, 0.008, 4e-3
	ro, err := off.Run(context.Background(), rs)
	if err != nil {
		t.Fatal(err)
	}
	rb, err := on.Run(context.Background(), rs)
	if err != nil {
		t.Fatal(err)
	}
	for _, r := range []Result{ro, rb} {
		if math.Abs(r.Residual)/r.Pin > TolResidual {
			t.Errorf("books residual %.3g W of %.3g W", r.Residual, r.Pin)
		}
		if math.Abs(r.Drift)/r.Pin > TolDrift {
			t.Errorf("shaft drift %.3g W", r.Drift)
		}
	}
	if rel := math.Abs(rb.PShaftB) / (rb.TBPeak * rb.Omega); rel > 1e-3 {
		t.Errorf("⟨ω·T_B⟩ over whole turns %.3g W = %.2g of B's peak power", rb.PShaftB, rel)
	}
	if d := math.Abs(rb.Pin-ro.Pin) / ro.Pin; d > 0.005 {
		t.Errorf("input with B %.3f W, without %.3f W", rb.Pin, ro.Pin)
	}
	t.Logf("without B: Pin %.3f W, Pout %.3f W; with B (peak %.1f N·m): Pin %.3f W, Pout %.3f W, ⟨ωT_B⟩ %.4f W",
		ro.Pin, ro.Pout, rb.TBPeak, rb.Pin, rb.Pout, rb.PShaftB)
}
