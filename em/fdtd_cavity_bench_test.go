// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package em

import (
	"math"
	"testing"
)

// Cavity benchmark of Rentzber, Howard, Minotti, Pinchuk & Modanese,
// arXiv:2610.33953 (2026), Table for the rectangular cavity (a, 0.75a, 0.5a):
// the electromagnetic levels the paper lists below the first SL level,
// in ωa/c — TM110 5.2360, TE101 7.0248, TE011 = TM210 7.5514 (degenerate)
// — rung on the standard Yee solver. Each mode must sit at its discrete
// Yee frequency (to 1e-5), at the paper's level to the grid's dispersion
// (3e-3 at 40 cells per a), keep div B at round-off and close the ledger.
// The SL levels themselves are checked in em/scalar (TestRectCavityBenchmarkOnGrid):
// em.FDTD has no scalar sector, which is the standard prediction S = 0.
func TestFDTDRectCavityBenchmark(t *testing.T) {
	const a, cells = 0.2, 40
	h := a / cells
	N := [3]int{cells + 1, 3*cells/4 + 1, cells/2 + 1}
	L := [3]float64{a, 0.75 * a, 0.5 * a}
	c := SpeedOfLight
	sin := math.Sin
	type mode struct {
		name  string
		q     [3]int // half-wave numbers along x, y, z
		paper float64
		comp  int // E component that carries the mode
		e     func(x, y, z float64) float64
	}
	modes := []mode{
		{"TM110", [3]int{1, 1, 0}, 5.2360, 2, func(x, y, z float64) float64 { return sin(math.Pi*x/L[0]) * sin(math.Pi*y/L[1]) }},
		{"TE101", [3]int{1, 0, 1}, 7.0248, 1, func(x, y, z float64) float64 { return sin(math.Pi*x/L[0]) * sin(math.Pi*z/L[2]) }},
		{"TE011", [3]int{0, 1, 1}, 7.5514, 0, func(x, y, z float64) float64 { return sin(math.Pi*y/L[1]) * sin(math.Pi*z/L[2]) }},
		{"TM210", [3]int{2, 1, 0}, 7.5514, 2, func(x, y, z float64) float64 { return sin(2*math.Pi*x/L[0]) * sin(math.Pi*y/L[1]) }},
	}
	for _, m := range modes {
		f, err := NewFDTD(FDTDConfig{N: N, D: [3]float64{h, h, h}, Ledger: true})
		if err != nil {
			t.Fatal(err)
		}
		f.SetE(func(x, y, z float64) [3]float64 {
			var v [3]float64
			v[m.comp] = m.e(x, y, z)
			return v
		})
		lam := 0.0
		for ax := 0; ax < 3; ax++ {
			if m.q[ax] > 0 {
				s := 2 / h * sin(float64(m.q[ax])*math.Pi*h/(2*L[ax]))
				lam += s * s
			}
		}
		wYee := 2 / f.Dt * math.Asin(c*f.Dt*math.Sqrt(lam)/2)
		// probe at an antinode of the carrying component
		pi, pj, pk := N[0]/2, N[1]/2, N[2]/2
		if m.q[0] == 2 {
			pi = N[0] / 4
		}
		probe := f.index(pi, pj, pk)
		prev, tPrev := f.E[m.comp][probe], f.Time()
		var cross []float64
		steps := int(30 * 2 * math.Pi / wYee / f.Dt)
		for s := 0; s < steps; s++ {
			f.Step()
			v, tv := f.E[m.comp][probe], f.Time()
			if (prev < 0) != (v < 0) {
				cross = append(cross, tPrev+(tv-tPrev)*(-prev)/(v-prev))
			}
			prev, tPrev = v, tv
		}
		if len(cross) < 20 {
			t.Fatalf("%s: only %d zero crossings", m.name, len(cross))
		}
		w := math.Pi * float64(len(cross)-1) / (cross[len(cross)-1] - cross[0])
		norm := w * a / c
		worstB, scaleB := f.DivB()
		l := f.Ledger()
		t.Logf("%s: ωa/c %.5f (paper %.4f, %+.3f %%), ω/ω_Yee − 1 = %.1g, div B %.1g, ledger %.1g",
			m.name, norm, m.paper, 100*(norm/m.paper-1), w/wYee-1, worstB/math.Max(scaleB, 1e-300), l.Residual()/l.W0)
		if math.Abs(w/wYee-1) > 1e-5 {
			t.Errorf("%s: ω %.8g, Yee %.8g", m.name, w, wYee)
		}
		if math.Abs(norm/m.paper-1) > 3e-3 {
			t.Errorf("%s: ωa/c %.5f, paper %.4f", m.name, norm, m.paper)
		}
		if worstB > 1e-10*scaleB {
			t.Errorf("%s: div B %.3g of scale %.3g", m.name, worstB, scaleB)
		}
		if r := math.Abs(l.Residual()) / l.W0; r > 1e-12 {
			t.Errorf("%s: energy residual %.3g", m.name, r)
		}
	}
}
