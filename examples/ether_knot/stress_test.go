// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// hopfDerivs returns n and ∂_a n of Rañada's map at a point (central
// differences, step 1e-6).
func hopfDerivs(p [3]float64) (n [3]float64, D [3][3]float64) {
	const e = 1e-6
	for a := 0; a < 3; a++ {
		q, r := p, p
		q[a] += e
		r[a] -= e
		u, v := HopfMap(q[0], q[1], q[2], 1), HopfMap(r[0], r[1], r[2], 1)
		for c := 0; c < 3; c++ {
			D[a][c] = (u[c] - v[c]) / (2 * e)
		}
	}
	return HopfMap(p[0], p[1], p[2], 1), D
}

// The magnetic term alone is Maxwell's magnetic stress κ4(δ|B|² − 2BB)
// (1/2μ0 → κ4) with trace +e4 (outward push); the stiffness term alone
// has trace −e2 (inward pull). Checked on the knotted light itself.
func TestStressParts(t *testing.T) {
	for _, p := range [][3]float64{{0.3, -0.2, 0.5}, {-0.9, 0.4, 0.1}, {1.4, 1.1, -0.7}} {
		n, D := hopfDerivs(p)
		B := [3]float64{dot(n, cross(D[1], D[2])), dot(n, cross(D[2], D[0])), dot(n, cross(D[0], D[1]))}
		b2 := dot(B, B)
		T, _, e4 := StressAt(n, D, 0, 0.7)
		for a := 0; a < 3; a++ {
			for c := 0; c < 3; c++ {
				want := -2 * 0.7 * B[a] * B[c]
				if a == c {
					want += 0.7 * b2
				}
				if math.Abs(T[a][c]-want) > 1e-9*(1+0.7*b2) {
					t.Errorf("magnetic stress at %v [%d][%d]: %.10g, Maxwell %.10g", p, a, c, T[a][c], want)
				}
			}
		}
		if tr := T[0][0] + T[1][1] + T[2][2]; math.Abs(tr-0.7*e4) > 1e-9*(1+e4) || tr <= 0 {
			t.Errorf("magnetic trace %.6g, want +κ4·e4 = %.6g", tr, 0.7*e4)
		}
		T, e2, _ := StressAt(n, D, 1.3, 0)
		if tr := T[0][0] + T[1][1] + T[2][2]; math.Abs(tr+1.3*e2) > 1e-9*(1+e2) {
			t.Errorf("stiffness trace %.6g, want −κ2·e2 = %.6g", tr, -1.3*e2)
		}
	}
}

// Von Laue: for the relaxed knot every stress integral vanishes and the
// local forces balance away from the axis, to the coarse grid's O(h²);
// for the unrelaxed start (Rañada's map pulled in) the forces do not.
func TestStressLaue(t *testing.T) {
	if testing.Short() {
		t.Skip("relaxation")
	}
	a := NewAxi(8, 8, 0.15, 1, 1, 1)
	l0 := a.Stress().Laue(1, 1)
	a.Relax(40000, 0.05, 1e-9, 0, nil)
	l := a.Stress().Laue(1, 1)
	for _, v := range []float64{l.Zz, l.Perp, l.Rz, l.Trace} {
		if math.Abs(v) > 0.12 { // h = 0.15: falls as h² (0.084 at 0.14, 0.044 at 0.1 in the run)
			t.Errorf("relaxed knot: Laue integrals %+v", l)
			break
		}
	}
	if l.ForceResidRM > 0.15 || l.ForceResidRM > 0.5*l0.ForceResidRM {
		t.Errorf("force residual %.3g relaxed vs %.3g at the start", l.ForceResidRM, l0.ForceResidRM)
	}
	t.Logf("start: %+v", l0)
	t.Logf("relaxed: %+v", l)
}
