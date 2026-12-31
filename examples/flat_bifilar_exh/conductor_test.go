// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/em"
	"github.com/fdamador/kronspice/material"
)

// The filament solution against two exact cases: a lone round wire (Bessel
// functions) and a continuous sheet with the field on one side only,
// R/R_dc = ξ(sinh 2ξ + sin 2ξ)/(cosh 2ξ − cos 2ξ), ξ = t/δ (P. L. Dowell,
// Proc. IEE 113, 1387, 1966), which is lifted by μ0·K²/2.
func TestConductor(t *testing.T) {
	a, rho := WireRadius, material.Copper.Resistivity
	for _, f := range []float64{1e3, 5e3, 20e3} {
		r, _ := arrayOhms(tubeCells(a, a, 10, 32), 100*a, 1000*a, rho, f)
		if w := OhmsPerMetre(f); math.Abs(r/w-1) > 0.02 {
			t.Errorf("lone wire at %g Hz: %g, exact %g Ω/m", f, r, w)
		}
	}
	const p, th, h = 0.05, 0.01, 0.2
	for _, x := range []float64{0.5, 1, 2} {
		f := x * x * AlResistivity / (math.Pi * em.Mu0 * th * th)
		var cs []cell
		const nx, ny = 12, 24
		for i := 0; i < nx; i++ {
			for j := 0; j < ny; j++ {
				w, d := p/nx, th/ny
				cs = append(cs, cell{(float64(i)+0.5)*w - p/2, (float64(j)+0.5)*d - th/2, w * d, 0.2235 * (w + d)})
			}
		}
		r, l := arrayOhms(cs, p, h, AlResistivity, f)
		want := AlResistivity / (p * th) * x * (math.Sinh(2*x) + math.Sin(2*x)) / (math.Cosh(2*x) - math.Cos(2*x))
		if math.Abs(r/want-1) > 0.02 {
			t.Errorf("sheet of %g δ: %g, exact %g Ω/m", x, r, want)
		}
		if want := em.Mu0 / (2 * p) / 2; math.Abs(l/want-1) > 1e-3 {
			t.Errorf("sheet lift %g, exact %g N/m", l, want)
		}
	}
}
