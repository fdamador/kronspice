// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
)

// Checks of the modern account of the same theory in Y. D. Chong, Quantum
// Mechanics III, section 5.2 (Physics LibreTexts, CC BY-SA 4.0). Units m = c = 1.

// projector returns ½(1 + s·H/E) for H = α·p + α4: the positive-energy
// (s = +1) or negative-energy (s = −1) states of momentum p.
func projector(p [3]float64, s float64) mat4 {
	a := alphas()
	h := a[3]
	e := 1.0
	for r := range p {
		h = h.lin(1, a[r], complex(p[r], 0))
		e += p[r] * p[r]
	}
	return one.lin(0.5, h, complex(0.5*s/math.Sqrt(e), 0))
}

// spinorOverlap is |u†v| for the page's spinors u_k (energy +E, momentum k)
// and v (energy −E, momentum q). P₊(k)·P₋(q) has two equal singular values,
// so each is its Frobenius norm over √2. The page's v_k belongs to q = −k.
func spinorOverlap(k, q [3]float64) float64 {
	m := projector(k, 1).mul(projector(q, -1))
	var sum float64
	for i := range m {
		for j := range m {
			sum += math.Pow(cmplx.Abs(m[i][j]), 2)
		}
	}
	return math.Sqrt(sum / 2)
}

// eq15Defect checks eqs. (5.2.15) and (5.2.16) with speed of light c on
// every positive-energy state of momentum p along z: the worst mismatch of
// (E ∓ mc²)ψ against c^pow·σ·p ψ, relative to E. pow = 1 is the correct
// power; the page prints pow = 0.
func eq15Defect(p, c float64, pow int) float64 {
	// ψA = (E + mc², 0), ψB = (cp, 0) for spin up along p, unnormalized.
	e := math.Hypot(c*c, c*p)
	psiA, psiB := e+c*c, c*p
	f := math.Pow(c, float64(pow)) * p
	d := math.Max(math.Abs((e-c*c)*psiA-f*psiB), math.Abs((e+c*c)*psiB-f*psiA))
	return d / (e * math.Hypot(psiA, psiB))
}
