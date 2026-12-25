// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// The scaled geometry gives the copper machine's couplings
// (examples/homopolar: 0.519 and 0.387), falling with the gap.
func TestStackedCouplings(t *testing.T) {
	ks, km := StackedCouplings(StackedGapHomopolar)
	if math.Abs(ks-0.519) > 2e-3 || math.Abs(km-0.387) > 2e-3 {
		t.Errorf("KS %g, KM %g", ks, km)
	}
	prev := 1.0
	for _, g := range []float64{0.6, 1, 2, 4} {
		k, _ := StackedCouplings(g)
		if k >= prev || k <= 0 {
			t.Errorf("KS not falling with the gap: %g at %g", k, g)
		}
		prev = k
	}
}

// The stacked circuit (coil inductors with their Mutual, sense windings)
// equals the RK4 equations, sign included, and its ledger closes.
func TestStackedCircuitMatchesRK4(t *testing.T) {
	for _, g := range []float64{StackedGapHomopolar, 2} {
		tr, mis, err := stackedRunEngine(g, 10, 0.01)
		if err != nil {
			t.Fatal(err)
		}
		ref := StackedRikitake(g).RunRK4(10, 0.01)
		for k := 1; k < len(tr.T); k++ {
			j := int(math.Round(tr.T[k] / 0.01))
			if d := math.Abs(tr.I1[k] - ref.I1[j]); d > 0.02 {
				t.Fatalf("gap %g, t = %g: I1 %g vs RK4 %g", g, tr.T[k], tr.I1[k], ref.I1[j])
			}
		}
		if math.Abs(mis) > 1e-4 {
			t.Errorf("gap %g: ledger mismatch %g J", g, mis)
		}
	}
}

// Any self-coupling drains A = ω1 − ω2, and the field then holds one
// polarity.
func TestStackedLocksPolarity(t *testing.T) {
	p := StackedRikitake(3)
	tr := p.RunRK4(2000, 0.5)
	k := len(tr.T) - 1
	if a := tr.W1[k] - tr.W2[k]; math.Abs(a) > 1e-2 {
		t.Errorf("A = %g after t = 2000", a)
	}
	if r := p.StatRun(5000, 0.002, 200, 1e-2); len(r.Rev) != 0 {
		t.Errorf("%d reversals", len(r.Rev))
	}
}

// TestStackedFeedbackFlips: bucking feedback coils (K = −KS) at a 4 r_o gap
// bring the field reversals back. The kronspice circuit flips at least twice
// by t = 200, its first flip is the RK4 one (within 0.05 in time), and the
// ledger closes (residual below 1e-4 of the drive work). Without the coils
// the same machine locks.
func TestStackedFeedbackFlips(t *testing.T) {
	if testing.Short() {
		t.Skip("circuit run to t = 200")
	}
	p := StackedFeedback(FeedbackGap, -1)
	tr, _, err := p.RunCircuit(200, 0.01)
	if err != nil {
		t.Fatal(err)
	}
	rc := Reversals(tr, 0, 1e-2)
	rr := Reversals(p.RunRK4(200, 0.01), 0, 1e-2)
	if len(rc) < 2 || len(rr) < 2 {
		t.Fatalf("flips: circuit %v, RK4 %v; want at least two", rc, rr)
	}
	if d := rc[0] - rr[0]; d > 0.05 || d < -0.05 {
		t.Errorf("first flip at %.3f, RK4 %.3f", rc[0], rr[0])
	}
	in, _, _, res := p.Books(tr)
	if res > 1e-4*in || res < -1e-4*in {
		t.Errorf("ledger residual %.3g of drive %.3g", res, in)
	}
	if n := Reversals(StackedFeedback(FeedbackGap, 0).RunRK4(2000, 0.01), 200, 1e-2); len(n) != 0 {
		t.Errorf("without coils: %d reversals, want 0", len(n))
	}
}
