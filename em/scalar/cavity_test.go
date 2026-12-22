// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package scalar

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/em"
)

// Validation cases from Rentzber, Howard, Minotti, Pinchuk & Modanese,
// arXiv:2610.33953 (2026), H47 step 2 and CLAUDE.md §3k: the paper's
// table of lowest TE, TM and SL levels (ωa/c; coaxial ωb/c), quoted to
// four decimals.
func TestCavityLevelTable(t *testing.T) {
	c := em.SpeedOfLight
	const a = 1.0
	cases := []struct {
		name   string
		spec   Spectrum
		scale  float64 // length that makes ω·scale/c the tabulated number
		te, tm float64
		sl     float64
		below  int // EM modes strictly below SL₁ (Proposition 4)
	}{
		{"rectangular (a, 0.75a, 0.5a)", RectCavity(a, 0.75*a, 0.5*a, 12*c/a), a, 7.0248, 5.2360, 8.1789, 4},
		{"circular, L = 2a", CircCavity(a, 2*a, 4*c/a), a, 2.4202, 2.4048, 2.8724, 3},
		{"coaxial, b = 2a, L = 2b", CoaxCavity(a, 2*a, 4*a, 5*c/a), 2 * a, 2.0743, 6.2461, 6.4406, -1},
	}
	for _, k := range cases {
		got := map[Family]float64{}
		for _, f := range []Family{TE, TM, SL} {
			m, ok := k.spec.Lowest(f)
			if !ok {
				t.Fatalf("%s: no %s mode", k.name, f)
			}
			got[f] = m.Omega * k.scale / c
		}
		t.Logf("%s: TE %.4f, TM %.4f, SL %.4f; EM modes below SL₁: %d",
			k.name, got[TE], got[TM], got[SL], k.spec.EMBelowFirstSL(1e-9))
		for f, want := range map[Family]float64{TE: k.te, TM: k.tm, SL: k.sl} {
			if math.Abs(got[f]-want) > 6e-5 {
				t.Errorf("%s: lowest %s %.5f, paper %.4f", k.name, f, got[f], want)
			}
		}
		if k.below >= 0 {
			if n := k.spec.EMBelowFirstSL(1e-9); n != k.below {
				t.Errorf("%s: %d EM modes below SL₁, paper %d", k.name, n, k.below)
			}
		}
	}
	// Coaxial TEM levels ωb/c = pπ/2 for L = 2b.
	co := CoaxCavity(a, 2*a, 4*a, 5*c/a)
	if m, _ := co.Lowest(TEM); math.Abs(m.Omega*2*a/c-math.Pi/2) > 1e-12 {
		t.Errorf("coaxial TEM₁ ωb/c = %.6f, want π/2", m.Omega*2*a/c)
	}
}

// Proposition 4 in its sharp case: a cube has exactly three EM modes
// (TM110, TE101, TE011, degenerate at π√2) below SL111 (π√3); and
// Theorem 2: in a uniform cavity every SL level with p ≥ 1 equals the TM
// level with the same indices.
func TestCavityModeCountAndCoincidence(t *testing.T) {
	c := em.SpeedOfLight
	cube := RectCavity(1, 1, 1, 8*c)
	if n := cube.EMBelowFirstSL(1e-9); n != 3 {
		t.Errorf("cube: %d EM modes below SL₁, want 3", n)
	}
	for _, spec := range []Spectrum{RectCavity(1, 0.75, 0.5, 14*c), CircCavity(1, 2, 6*c), CoaxCavity(1, 2, 4, 8*c)} {
		tm := map[[3]int]float64{}
		for _, m := range spec {
			if m.Family == TM {
				tm[[3]int{m.M, m.N, m.P}] = m.Omega
			}
		}
		for _, m := range spec {
			if m.Family != SL {
				continue
			}
			w, ok := tm[[3]int{m.M, m.N, m.P}]
			if !ok || math.Abs(w/m.Omega-1) > 1e-14 {
				t.Errorf("SL%d%d%d at %.6g has no TM partner (%.6g)", m.M, m.N, m.P, m.Omega, w)
			}
		}
	}
}

// Trapped modes of divergence cleaning: the critical damping
// 1/(2τ*) = v√λ₁ gives τ* ≈ 0.092 a/v for a cube (the paper's number), the
// slowest decay rate is largest there, and τ → ∞ at v = c is the undamped
// SL mode.
func TestCleaningTrappedModes(t *testing.T) {
	const a, v = 1.0, 1.0
	lam1 := 3 * math.Pi * math.Pi / (a * a)
	tau := CriticalCleaningTau(v, lam1)
	t.Logf("cube: τ* = %.4f a/v", tau*v/a)
	if math.Abs(tau*v/a-0.0919) > 5e-4 {
		t.Errorf("τ* = %.4f a/v, paper ≈ 0.092", tau*v/a)
	}
	best, _ := CleaningTrappedMode(v, tau, lam1)
	for _, f := range []float64{0.3, 0.7, 0.95, 1.05, 1.5, 4} {
		r, _ := CleaningTrappedMode(v, f*tau, lam1)
		if r > best*(1+1e-12) {
			t.Errorf("τ = %.2f τ*: slowest rate %.4g beats the critical %.4g", f, r, best)
		}
	}
	if math.Abs(best-v*math.Sqrt(lam1)) > 1e-12*best {
		t.Errorf("critical rate %.6g, want v√λ₁ = %.6g", best, v*math.Sqrt(lam1))
	}
	c := em.SpeedOfLight
	r, w := CleaningTrappedMode(c, 1e30, lam1)
	if r > 1e-20 || math.Abs(w/(c*math.Sqrt(lam1))-1) > 1e-12 {
		t.Errorf("undamped limit: rate %.3g, ω %.6g against c√λ₁ %.6g", r, w, c*math.Sqrt(lam1))
	}
}

// The benchmark on the Yee grid. In the paper's rectangular cavity
// (a, 0.75a, 0.5a), Region in AB mode rings TM110, TE101 and SL111 each at
// its discrete frequency (to 1e-5) and at the paper's continuum level (to
// the grid's dispersion), with the sectors separate: the EM modes leave
// S = 0, the SL mode leaves B = 0, and the energy ledger closes.
func TestRectCavityBenchmarkOnGrid(t *testing.T) {
	const a, cells = 0.2, 40
	h := a / cells
	N := [3]int{cells + 1, 3*cells/4 + 1, cells/2 + 1}
	D := [3]float64{h, h, h}
	L := [3]float64{a, 0.75 * a, 0.5 * a}
	c := em.SpeedOfLight
	// discrete Dirichlet eigenvalue for half-wave numbers q along each axis
	lamDisc := func(q [3]int) float64 {
		s := 0.0
		for ax := 0; ax < 3; ax++ {
			if q[ax] > 0 {
				s += sq(2 / D[ax] * math.Sin(float64(q[ax])*math.Pi*D[ax]/(2*L[ax])))
			}
		}
		return s
	}
	type run struct {
		name  string
		q     [3]int
		paper float64 // ωa/c
		setE  func(x, y, z float64) [3]float64
		setS  func(x, y, z float64) float64
		probe func(r *Region) float64
	}
	ci, cj, ck := N[0]/2, N[1]/2, N[2]/2
	sin := math.Sin
	runs := []run{
		{"TM110", [3]int{1, 1, 0}, 5.2360,
			func(x, y, z float64) [3]float64 { return [3]float64{0, 0, sin(math.Pi*x/L[0]) * sin(math.Pi*y/L[1])} }, nil,
			func(r *Region) float64 { return r.E[2][r.index(ci, cj, ck)] }},
		{"TE101", [3]int{1, 0, 1}, 7.0248,
			func(x, y, z float64) [3]float64 { return [3]float64{0, sin(math.Pi*x/L[0]) * sin(math.Pi*z/L[2]), 0} }, nil,
			func(r *Region) float64 { return r.E[1][r.index(ci, cj, ck)] }},
		{"SL111", [3]int{1, 1, 1}, 8.1789, nil,
			func(x, y, z float64) float64 {
				return 1e-6 * sin(math.Pi*x/L[0]) * sin(math.Pi*y/L[1]) * sin(math.Pi*z/L[2])
			},
			func(r *Region) float64 { return r.SAt(ci, cj, ck) }},
	}
	for _, k := range runs {
		r, err := New(Config{N: N, D: D})
		if err != nil {
			t.Fatal(err)
		}
		if k.setE != nil {
			r.SetE(k.setE)
		}
		if k.setS != nil {
			r.SetS(k.setS)
		}
		wDisc := 2 / r.Dt * math.Asin(c*r.Dt*math.Sqrt(lamDisc(k.q))/2)
		steps := int(30 * 2 * math.Pi / wDisc / r.Dt)
		prev, tPrev := k.probe(r), r.Time()
		var cross []float64
		var maxE, maxB, maxS, worst float64
		for s := 0; s < steps; s++ {
			r.Step()
			v, tv := k.probe(r), r.Time()
			if (prev < 0) != (v < 0) {
				cross = append(cross, tPrev+(tv-tPrev)*(-prev)/(v-prev))
			}
			prev, tPrev = v, tv
			for cc := 0; cc < 3; cc++ {
				for n := range r.E[cc] {
					maxE = math.Max(maxE, math.Abs(r.E[cc][n]))
					maxB = math.Max(maxB, math.Abs(r.B[cc][n]))
				}
			}
			for _, sv := range r.S {
				maxS = math.Max(maxS, math.Abs(sv))
			}
			if l := r.Ledger(); l.W != 0 {
				worst = math.Max(worst, math.Abs(l.Residual())/l.W)
			}
		}
		if len(cross) < 20 {
			t.Fatalf("%s: only %d zero crossings", k.name, len(cross))
		}
		w := math.Pi * float64(len(cross)-1) / (cross[len(cross)-1] - cross[0])
		norm := w * a / c
		t.Logf("%s: ωa/c %.5f (paper %.4f, %+.3f %%), ω/ω_disc − 1 = %.1g; c|S|/|E| %.1g, c|B|/|E| %.2g, ledger %.1g",
			k.name, norm, k.paper, 100*(norm/k.paper-1), w/wDisc-1, c*maxS/maxE, c*maxB/maxE, worst)
		if math.Abs(w/wDisc-1) > 1e-5 {
			t.Errorf("%s: ω %.8g, discrete theory %.8g", k.name, w, wDisc)
		}
		if math.Abs(norm/k.paper-1) > 3e-3 {
			t.Errorf("%s: ωa/c %.5f, paper %.4f", k.name, norm, k.paper)
		}
		if k.setS == nil && c*maxS > 1e-12*maxE {
			t.Errorf("%s: an EM mode excited S (c|S|/|E| = %.3g)", k.name, c*maxS/maxE)
		}
		if k.setS != nil && c*maxB > 1e-12*maxE {
			t.Errorf("%s: the SL mode carries B (c|B|/|E| = %.3g)", k.name, c*maxB/maxE)
		}
		if worst > 1e-11 {
			t.Errorf("%s: energy residual %.3g", k.name, worst)
		}
	}
}
