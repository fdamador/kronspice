// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
	"testing"
)

// At N = 2 both topologies are Rikitake's machine: same equations, same start.
func TestNetTwoIsRikitake(t *testing.T) {
	rk := Rikitake().RunRK4(20, 0.01)
	for _, all := range []bool{false, true} {
		tr := NewNet(2, all).RunRK4(20, 0.01)
		for k := range tr.T {
			if tr.I[0][k] != rk.I1[k] || tr.I[1][k] != rk.I2[k] || tr.W[0][k] != rk.W1[k] || tr.W[1][k] != rk.W2[k] {
				t.Fatalf("%s, t = %g: network (%g, %g) vs Rikitake (%g, %g)",
					topo(all), tr.T[k], tr.I[0][k], tr.I[1][k], rk.I1[k], rk.I2[k])
			}
		}
	}
}

// The kronspice network (machine elements, coils, shafts) follows RK4 over
// the first ten time units (chaos separates them later) and its ledger closes.
func TestNetCircuitMatchesRK4(t *testing.T) {
	for _, c := range []struct {
		n   int
		all bool
	}{{3, false}, {4, true}, {5, false}} {
		q := NewNet(c.n, c.all)
		tr, mis, err := q.RunCircuit(10, 0.01)
		if err != nil {
			t.Fatal(err)
		}
		ref := q.RunRK4(10, 0.01)
		for i := 1; i < len(tr.T); i++ { // i = 0 is the imposed UIC point
			j := int(math.Round(tr.T[i] / 0.01))
			for k := 0; k < c.n; k++ {
				if d := math.Abs(tr.I[k][i] - ref.I[k][j]); d > 0.02 {
					t.Fatalf("N = %d %s, t = %.2f, loop %d: circuit %.4f vs RK4 %.4f", c.n, topo(c.all), tr.T[i], k+1, tr.I[k][i], ref.I[k][j])
				}
			}
		}
		if math.Abs(mis) > 1e-4 {
			t.Errorf("N = %d %s: ledger mismatch %g J", c.n, topo(c.all), mis)
		}
	}
}

// dipoleStats on a square wave with alternating chron lengths 2 and 6.
func TestDipoleStatsSquareWave(t *testing.T) {
	const h = 0.01
	var d []float64
	s := 1.0
	for r := 0; r < 40; r++ {
		n := 200
		if r%2 == 1 {
			n = 600
		}
		for i := 0; i < n; i++ {
			d = append(d, s)
		}
		s = -s
	}
	st := dipoleStats(d, h)
	if st.Reversals != 39 {
		t.Fatalf("reversals %d, want 39", st.Reversals)
	}
	if math.Abs(st.Mean-4) > 1e-9 || math.Abs(st.CV-0.5) > 1e-9 || math.Abs(st.LongRatio-1.5) > 1e-9 {
		t.Errorf("mean %g, CV %g, max/mean %g; want 4, 0.5, 1.5", st.Mean, st.CV, st.LongRatio)
	}
	if math.Abs(st.LateRatio-1) > 1e-9 {
		t.Errorf("late ratio %g, want 1 (constant |D|)", st.LateRatio)
	}
}

func TestSpearman(t *testing.T) {
	a := []float64{1, 2, 3, 4, 5}
	if r := spearman(a, []float64{10, 20, 30, 40, 50}); r != 1 {
		t.Errorf("monotone: %g", r)
	}
	if r := spearman(a, []float64{5, 4, 3, 2, 1}); r != -1 {
		t.Errorf("reversed: %g", r)
	}
}

// The symmetrical components are eigenpairs of the full Jacobian: for each
// mode, v = (z^k·u, z^k·w) with z = e^(2πim/N) satisfies J·v = λ·v, J from
// central differences of rhs at the symmetric steady state.
func TestNetModesAreEigenpairs(t *testing.T) {
	for _, all := range []bool{false, true} {
		for _, n := range []int{2, 3, 4, 5, 8} {
			q := NewNet(n, all)
			q.prepare()
			y := make([]float64, 2*n)
			for k := 0; k < n; k++ {
				y[k], y[n+k] = 1, 1
			}
			jv := func(v []complex128) []complex128 {
				out := make([]complex128, 2*n)
				fp, fm := make([]float64, 2*n), make([]float64, 2*n)
				const e = 1e-6
				for c := 0; c < 2*n; c++ {
					y[c] += e
					q.rhs(0, y, fp)
					y[c] -= 2 * e
					q.rhs(0, y, fm)
					y[c] += e
					for r := range out {
						out[r] += complex((fp[r]-fm[r])/(2*e), 0) * v[c]
					}
				}
				return out
			}
			for _, md := range q.Modes() {
				for _, lam := range []complex128{md.L1, md.L2} {
					// (λ − a)·u = (M·I*/L)·w with u = 1.
					a := complex(1, 0) * (md.Phi - 1)
					w := lam - a
					v := make([]complex128, 2*n)
					for k := 0; k < n; k++ {
						z := cmplx.Exp(complex(0, 2*math.Pi*float64(md.M*k)/float64(n)))
						v[k], v[n+k] = z, z*w
					}
					got := jv(v)
					for r := range got {
						if d := cmplx.Abs(got[r] - lam*v[r]); d > 1e-6*(1+cmplx.Abs(lam)) {
							t.Fatalf("N = %d %s mode %d λ %v: component %d off by %g", n, topo(all), md.M, lam, r, d)
						}
					}
				}
			}
		}
	}
}
