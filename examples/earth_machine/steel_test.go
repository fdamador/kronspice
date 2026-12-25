// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// With no saturation and a vanishing eddy time the steel model is the
// air-core machine (KM = 0: the steel model keeps coil–coil coupling on the
// air part only), converging linearly in τe.
func TestSteelAirLimit(t *testing.T) {
	p := StackedFeedback(FeedbackGap, -1)
	p.KM = 0
	a := p.RunRK4(40, 0.001)
	prev := math.Inf(1)
	for _, tau := range []float64{1e-3, 1e-4} {
		b := p.RunSteel(Steel{Is: 1e9, Tau0: tau, La: 0.2}, 40, 0.001, 20)
		d := 0.0
		for i := range a.I1 {
			d = math.Max(d, math.Abs(a.I1[i]-b.I1[i]))
		}
		t.Logf("τe %.0e: max |ΔI1| to t = 40: %.2e", tau, d)
		if d > prev/5 {
			t.Errorf("τe %.0e: %.2e does not converge (previous %.2e)", tau, d, prev)
		}
		prev = d
	}
	if prev > 3e-3 {
		t.Errorf("air limit off by %.2e", prev)
	}
}

// The default steel core locks the field and the machine settles to a
// steady current; the ledger closes.
func TestSteelLocks(t *testing.T) {
	p := StackedFeedback(FeedbackGap, -1)
	tr := p.RunSteel(SteelDefault, 2000, 0.01, 10)
	flips := 0
	lo, hi := math.Inf(1), math.Inf(-1)
	for i := 1; i < len(tr.I1); i++ {
		if tr.T[i] > 1 && (tr.I1[i] > 0) != (tr.I1[i-1] > 0) {
			flips++
		}
		if tr.T[i] > 1000 {
			lo, hi = math.Min(lo, tr.I1[i]), math.Max(hi, tr.I1[i])
		}
	}
	res := tr.Drive - tr.HeatR - tr.HeatEddy - (tr.Stored1 - tr.Stored0)
	t.Logf("flips %d, I1 in [%.5f, %.5f] after t = 1000, ledger: drive %.2f = R %.2f + eddy %.3f + Δstored %.4f, residual %.1e",
		flips, lo, hi, tr.Drive, tr.HeatR, tr.HeatEddy, tr.Stored1-tr.Stored0, res)
	if flips != 0 || hi-lo > 1e-4 {
		t.Errorf("expected a locked, settled field: %d flips, swing %.2e", flips, hi-lo)
	}
	if math.Abs(res) > 1e-5*tr.Drive {
		t.Errorf("ledger residual %.2e of %.2e", res, tr.Drive)
	}
}
