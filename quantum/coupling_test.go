// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

import (
	"errors"
	"math"
	"testing"

	"github.com/fdamador/kronspice/circuit"
)

// twoTransmons builds two grounded transmons coupled by Cg.
func twoTransmons(t testing.TB, Ca, Cb, Cg, EJa, EJb float64) *circuit.Circuit {
	return build(t, func(b *circuit.Builder) {
		b.Model("qa", "jj", map[string]float64{"icrit": icFor(EJa)}).
			Model("qb", "jj", map[string]float64{"icrit": icFor(EJb)}).
			Josephson("JA", "a", "0", "qa").Capacitor("CA", "a", "0", Ca).
			Josephson("JB", "b", "0", "qb").Capacitor("CB", "b", "0", Cb).
			Capacitor("CG", "a", "b", Cg)
	})
}

// chargeCharge is the independent solver: two transmons in the product
// charge basis, H = ½ΣQ_i(C⁻¹)_ijQ_j − E_Ja cos φ_a − E_Jb cos φ_b with
// Q = 2e·n (n_g = 0), and each bare qubit alone with its (C⁻¹)_ii.
func chargeCharge(t *testing.T, Ca, Cb, Cg, EJa, EJb float64) (fa, fb, f1, f2 float64) {
	t.Helper()
	a11, a22, a12 := Ca+Cg, Cb+Cg, -Cg
	det := a11*a22 - a12*a12
	i11, i22, i12 := a22/det, a11/det, -a12/det
	const N = 9
	d := 2*N + 1
	single := func(ii, EJ float64) float64 {
		H := newMat(d)
		for n := -N; n <= N; n++ {
			q := 2 * Charge * float64(n)
			H[n+N][n+N] = 0.5 * ii * q * q
			if n < N {
				H[n+N][n+N+1], H[n+N+1][n+N] = -EJ/2, -EJ/2
			}
		}
		w, _, err := jacobiEigen(H)
		if err != nil {
			t.Fatal(err)
		}
		o := sortIdx(w)
		return (w[o[1]] - w[o[0]]) / Planck
	}
	fa, fb = single(i11, EJa), single(i22, EJb)
	H := newMat(d * d)
	at := func(n, m int) int { return (n+N)*d + m + N }
	for n := -N; n <= N; n++ {
		for m := -N; m <= N; m++ {
			qa, qb := 2*Charge*float64(n), 2*Charge*float64(m)
			s := at(n, m)
			H[s][s] = 0.5*i11*qa*qa + 0.5*i22*qb*qb + i12*qa*qb
			if n < N {
				u := at(n+1, m)
				H[s][u], H[u][s] = -EJa/2, -EJa/2
			}
			if m < N {
				u := at(n, m+1)
				H[s][u], H[u][s] = -EJb/2, -EJb/2
			}
		}
	}
	w, _, err := jacobiEigen(H)
	if err != nil {
		t.Fatal(err)
	}
	o := sortIdx(w)
	return fa, fb, (w[o[1]] - w[o[0]]) / Planck, (w[o[2]] - w[o[0]]) / Planck
}

// Black-box Exchange against the independent charge ⊗ charge solver, on
// resonance and detuned, and against the transmon formula
// g ≈ ½·(C⁻¹)_ab/√((C⁻¹)_aa(C⁻¹)_bb)·√(f_af_b) (Krantz et al. 2019 eq. 31).
func TestExchangeTwin(t *testing.T) {
	EC := 0.25 * hGHz
	Cg := 4e-15
	for _, tc := range []struct {
		name   string
		detune float64
	}{{"resonant", 1}, {"detuned", 1.08}} {
		Ca := capFor(EC)
		Cb := Ca
		EJa, EJb := 60*EC, 60*EC*tc.detune
		c := twoTransmons(t, Ca, Cb, Cg, EJa, EJb)
		r, err := Exchange(c, "a", "b", CouplingOptions{})
		if err != nil {
			t.Fatal(err)
		}
		fa, fb, f1, f2 := chargeCharge(t, Ca, Cb, Cg, EJa, EJb)
		for _, p := range [][2]float64{{r.Fa, fa}, {r.Fb, fb}, {r.F1, f1}, {r.F2, f2}} {
			if rel(p[0], p[1]) > 1e-6 {
				t.Errorf("%s: level %g Hz, charge⊗charge %g Hz", tc.name, p[0], p[1])
			}
		}
		s, dd := f2-f1, fa-fb
		g := 0.5 * math.Sqrt(s*s-dd*dd)
		if rel(r.G, g) > 2e-3 {
			t.Errorf("%s: g %g Hz, charge⊗charge %g Hz", tc.name, r.G, g)
		}
		a11, a22 := Ca+Cg, Cb+Cg
		det := a11*a22 - Cg*Cg
		gf := 0.5 * (Cg / det) / math.Sqrt(a22/det*a11/det) * math.Sqrt(fa*fb)
		if rel(r.G, gf) > 0.05 {
			t.Errorf("%s: g %g Hz, formula %g Hz", tc.name, r.G, gf)
		}
		if rel(r.Capacitive, Cg/det) > 1e-12 {
			t.Errorf("(C⁻¹)_ab %g", r.Capacitive)
		}
		t.Logf("%s: fa %.6f fb %.6f GHz, f1 %.6f f2 %.6f GHz, g %.4f MHz (charge⊗charge %.4f, formula %.4f), dim %d",
			tc.name, r.Fa/1e9, r.Fb/1e9, r.F1/1e9, r.F2/1e9, r.G/1e6, g/1e6, gf/1e6, r.Dim)
	}
}

// Inductive coupling: two flux-shunted transmons joined by an inductor.
// Weak coupling follows g ≈ ½·(L⁻¹)_ab·φ_a·φ_b-type scaling: g grows in
// proportion to 1/L_c, so halving L_c doubles g to first order.
func TestExchangeInductive(t *testing.T) {
	EC := 0.25 * hGHz
	Cq := capFor(EC)
	gFor := func(Lc float64) float64 {
		c := build(t, func(b *circuit.Builder) {
			b.Model("q", "jj", map[string]float64{"icrit": icFor(60 * EC)}).
				Josephson("JA", "a", "0", "q").Capacitor("CA", "a", "0", Cq).Inductor("LA", "a", "0", 40e-9).
				Josephson("JB", "b", "0", "q").Capacitor("CB", "b", "0", Cq).Inductor("LB", "b", "0", 40e-9).
				Inductor("LC", "a", "b", Lc)
		})
		r, err := Exchange(c, "a", "b", CouplingOptions{})
		if err != nil {
			t.Fatal(err)
		}
		if rel(r.Inductive, -1/Lc) > 1e-12 {
			t.Errorf("(L⁻¹)_ab %g", r.Inductive)
		}
		return r.G
	}
	g1, g2 := gFor(2e-6), gFor(1e-6)
	if g1 <= 0 || math.Abs(g2/g1-2) > 0.02 {
		t.Errorf("inductive g %g, %g Hz: ratio %g", g1, g2, g2/g1)
	}
	t.Logf("inductive: g %.4f MHz at 2 µH, %.4f MHz at 1 µH", g1/1e6, g2/1e6)
}

func TestExchangeErrors(t *testing.T) {
	EC := 0.25 * hGHz
	c := twoTransmons(t, capFor(EC), capFor(EC), 4e-15, 60*EC, 60*EC)
	if _, err := Exchange(c, "a", "x", CouplingOptions{}); !errors.Is(err, ErrCoupling) {
		t.Errorf("missing node: %v", err)
	}
	if _, err := Exchange(c, "a", "a", CouplingOptions{}); !errors.Is(err, ErrCoupling) {
		t.Errorf("same node: %v", err)
	}
	three := build(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": icFor(60 * EC)}).
			Josephson("JA", "a", "0", "q").Capacitor("CA", "a", "0", 80e-15).
			Capacitor("CG", "a", "m", 4e-15).Capacitor("CM", "m", "b", 4e-15).Resistor("RM", "m", "0", 1e9).
			Josephson("JB", "b", "0", "q").Capacitor("CB", "b", "0", 80e-15)
	})
	if _, err := Exchange(three, "a", "b", CouplingOptions{}); !errors.Is(err, ErrCoupling) {
		t.Errorf("three nodes: %v", err)
	}
	nojj := build(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": icFor(60 * EC)}).
			Josephson("JA", "a", "0", "q").Capacitor("CA", "a", "0", 80e-15).
			Capacitor("CG", "a", "b", 4e-15).Capacitor("CB", "b", "0", 80e-15).Inductor("LB", "b", "0", 10e-9)
	})
	if _, err := Exchange(nojj, "a", "b", CouplingOptions{}); !errors.Is(err, ErrCoupling) {
		t.Errorf("no junction on b: %v", err)
	}
}
