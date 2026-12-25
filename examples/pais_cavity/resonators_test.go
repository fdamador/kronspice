// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
	"testing"
)

// 4 and 8 in phase stand (nodes near zero), 6 staggered travel (even
// amplitude, one direction) and cancel when fed in phase; the stored energy
// is Q·P/ω in every case, so the standing peak is √2 of the travelling one.
func TestResonators(t *testing.T) {
	cs, err := resonatorCases()
	if err != nil {
		t.Fatal(err)
	}
	for _, c := range cs {
		if r := math.Abs(c.R.Pin-c.R.Ploss) / c.R.Pin; r > 1e-6 {
			t.Errorf("%d: ledger residual %g", c.M, r)
		}
		if want := c.R.Q * c.R.Pin / (2 * math.Pi * c.R.F); math.Abs(c.R.W/want-1) > 1e-6 {
			t.Errorf("%d: stored %g J, Q·P/ω %g J", c.M, c.R.W, want)
		}
		standing := c.G.Mode%c.M == 0
		if standing && (c.Min > 0.02*c.R.Vmax || math.Abs(c.InPhase-1) > 1e-9) {
			t.Errorf("%d: not a standing wave: min %g of max %g, in phase %g", c.M, c.Min, c.R.Vmax, c.InPhase)
		}
		if !standing {
			if c.Min < 0.98*c.R.Vmax || c.InPhase > 1e-3 {
				t.Errorf("%d: not a travelling wave: min %g of max %g, in phase %g", c.M, c.Min, c.R.Vmax, c.InPhase)
			}
			// The phase falls by 360° per wavelength in the direction of travel.
			d := cmplx.Phase(c.R.V[1]/c.R.V[0]) * float64(c.G.N) / (2 * math.Pi)
			if math.Abs(d+float64(c.G.Mode)) > 0.02*float64(c.G.Mode) {
				t.Errorf("%d: phase turns %g times round the ring, want %d", c.M, d, -c.G.Mode)
			}
		}
	}
	if r := cs[0].R.Vmax / cs[1].R.Vmax; math.Abs(r-math.Sqrt2) > 0.02 {
		t.Errorf("standing over travelling peak %g, want √2", r)
	}
}
