// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

func TestMatrices(t *testing.T) {
	if d := cliffordDefect(alphas()) + cliffordDefect(gammas()) + swapDefect(); d != 0 {
		t.Fatalf("eqs. (6), (10), p. 614: defect %g, want exactly 0", d)
	}
}

func TestBoost(t *testing.T) {
	for _, eta := range []float64{0.1, 1, 3} {
		c, r, u := boost(eta)
		if c > 1e-12 || r > 1e-12 {
			t.Errorf("eta %g: algebra %g, relation %g", eta, c, r)
		}
		if u < 0.05 {
			t.Errorf("eta %g: a boost's transformation should not be unitary (%g)", eta, u)
		}
	}
}

func TestOperatorEquations(t *testing.T) {
	for seed := int64(1); seed <= 3; seed++ {
		for _, c := range operatorChecks(seed) {
			if c.Defect > 1e-12 {
				t.Errorf("seed %d %s p. %s: defect %g: %s", seed, c.Eq, c.Page, c.Defect, c.Claim)
			}
		}
		if orbitalNotConserved(seed) < 1 {
			t.Error("m² should not commute with F")
		}
	}
}

// The printed (27) does not follow from (26); it does if the last term of (26)
// has the opposite sign.
func TestEq27(t *testing.T) {
	for _, r := range []float64{0.5, 5, 20} {
		for _, j := range []int{-3, -2, 1, 2} {
			p, c, f := eq27Defects(r, j)
			if c > 1e-9 || f > 1e-9 {
				t.Errorf("r %g j %d: corrected %g, flipped %g", r, j, c, f)
			}
			if p < 0.1 {
				t.Errorf("r %g j %d: printed form agrees (%g)", r, j, p)
			}
		}
	}
}

func TestStateCount(t *testing.T) {
	for n := 1; n < 8; n++ {
		if s, d := stateCount(n); d != 2*s {
			t.Errorf("n %d: %d, %d", n, s, d)
		}
	}
}

func TestLevels(t *testing.T) {
	for _, r := range levels(4) {
		if miss := math.Abs(r.Miss + r.Contact); miss > 1e-3*math.Abs(r.Dirac) {
			t.Errorf("n %d j %d: first order misses by %g MHz of %g", r.N, r.J, miss, r.Dirac)
		}
		if r.L > 0 && math.Abs(r.Miss) > 0.3 {
			t.Errorf("n %d j %d: %g MHz", r.N, r.J, r.Miss)
		}
	}
	fs := split(diracLevel(2, -2), diracLevel(2, 1))
	kg := split(gordonLevel(2, 1), gordonLevel(2, 0))
	if math.Abs(fs-10949.7) > 0.1 || math.Abs(kg/fs-8.0/3) > 1e-3 {
		t.Errorf("fine structure %g, Gordon %g MHz", fs, kg)
	}
}

func TestNegativeShare(t *testing.T) {
	for _, q := range []float64{0.01, 1, 10} {
		if d := negativeShare(q) - 0.5*(1-1/math.Sqrt(1+q*q)); math.Abs(d) > 1e-15 {
			t.Errorf("q %g: %g", q, d)
		}
	}
}

// The textbook's spinors u_k and v_k at one label k overlap by v/c; u_k is
// orthogonal to v_-k, the negative-energy spinor of the same momentum.
func TestTextbook(t *testing.T) {
	k, m := [3]float64{0.3, -0.8, 1.1}, [3]float64{-0.3, 0.8, -1.1}
	k2 := 0.3*0.3 + 0.8*0.8 + 1.1*1.1
	if d := spinorOverlap(k, m) - math.Sqrt(k2/(1+k2)); math.Abs(d) > 1e-14 {
		t.Errorf("u_k, v_k overlap off v/c by %g", d)
	}
	if o := spinorOverlap(k, k); o > 1e-14 {
		t.Errorf("same momentum: %g", o)
	}
	if d := eq15Defect(1, 3, 1); d > 1e-14 {
		t.Errorf("(5.2.15) with c: %g", d)
	}
	if d := eq15Defect(1, 3, 0); d < 0.1 {
		t.Errorf("(5.2.15) as printed should fail: %g", d)
	}
}
