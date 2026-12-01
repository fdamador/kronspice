// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package circuit

import (
	"math"
	"sort"
)

// HermiteSlopes returns the knot slopes of the monotone piecewise-cubic
// Hermite interpolant (PCHIP) of a strictly increasing curve, x1 < x2 < …,
// y1 < y2 < …: the law of a nonlinear capacitor or inductor with Smooth set.
//
// Interior slopes are the weighted harmonic mean of the neighbouring secants
// (F. N. Fritsch, J. Butland, "A method for constructing local monotone
// piecewise cubic interpolants," SIAM J. Sci. Stat. Comput. 5, 300, 1984,
// eq. 9; F. N. Fritsch, R. E. Carlson, SIAM J. Numer. Anal. 17, 238, 1980):
//
//	d_k = (w1 + w2) / (w1/δ_{k−1} + w2/δ_k),  w1 = 2h_k + h_{k−1}, w2 = h_k + 2h_{k−1}
//
// which lies between 0 and 3·min(δ_{k−1}, δ_k), so every cubic piece rises
// (Fritsch–Carlson's sufficient condition) and the slope is > 0 at every
// knot. End slopes use the three-point formula, held inside [δ/4, 3δ] of
// the end secant so that they stay positive too. The interpolant is C¹:
// the incremental capacitance (or inductance) dy/dx is continuous, where a
// piecewise-linear curve jumps at every knot. Beyond the end knots the law
// continues as a straight line with the end slope, still C¹.
func HermiteSlopes(xs, ys []float64) []float64 {
	n := len(xs)
	d := make([]float64, n)
	if n < 2 {
		return d
	}
	h := func(k int) float64 { return xs[k+1] - xs[k] }
	del := func(k int) float64 { return (ys[k+1] - ys[k]) / h(k) }
	if n == 2 {
		d[0], d[1] = del(0), del(0)
		return d
	}
	for k := 1; k < n-1; k++ {
		h0, h1 := h(k-1), h(k)
		w1, w2 := 2*h1+h0, h1+2*h0
		d[k] = (w1 + w2) / (w1/del(k-1) + w2/del(k))
	}
	end := func(h0, h1, d0, d1 float64) float64 {
		s := ((2*h0+h1)*d0 - h0*d1) / (h0 + h1)
		return math.Min(math.Max(s, d0/4), 3*d0)
	}
	d[0] = end(h(0), h(1), del(0), del(1))
	d[n-1] = end(h(n-2), h(n-3), del(n-2), del(n-3))
	return d
}

// HermiteAt evaluates the interpolant with knots xs, ys and slopes ds at x,
// and returns y and dy/dx; beyond the end knots it is linear.
func HermiteAt(xs, ys, ds []float64, x float64) (y, dy float64) {
	n := len(xs)
	if x <= xs[0] {
		return ys[0] + ds[0]*(x-xs[0]), ds[0]
	}
	if x >= xs[n-1] {
		return ys[n-1] + ds[n-1]*(x-xs[n-1]), ds[n-1]
	}
	k := sort.SearchFloat64s(xs, x)
	if k == 0 {
		k = 1
	}
	return hermitePiece(xs[k-1], xs[k], ys[k-1], ys[k], ds[k-1], ds[k], x)
}

// hermitePiece evaluates one cubic piece and its derivative.
func hermitePiece(x0, x1, y0, y1, d0, d1, x float64) (y, dy float64) {
	hh := x1 - x0
	t := (x - x0) / hh
	t2, t3 := t*t, t*t*t
	y = (2*t3-3*t2+1)*y0 + (t3-2*t2+t)*hh*d0 + (3*t2-2*t3)*y1 + (t3-t2)*hh*d1
	dy = ((6*t2-6*t)*(y0-y1))/hh + (3*t2-4*t+1)*d0 + (3*t2-2*t)*d1
	return y, dy
}

// HermiteIntegral is ∫ from x0 to x of one cubic piece (x0 ≤ x ≤ x1).
func HermiteIntegral(x0, x1, y0, y1, d0, d1, x float64) float64 {
	hh := x1 - x0
	t := (x - x0) / hh
	t2, t3, t4 := t*t, t*t*t, t*t*t*t
	return hh * ((t4/2-t3+t)*y0 + (t4/4-2*t3/3+t2/2)*hh*d0 + (t3-t4/2)*y1 + (t4/4-t3/3)*hh*d1)
}

// smoothAt evaluates the PCHIP law of a curve x1, y1, x2, y2, … at x.
func smoothAt(c []float64, x float64) float64 {
	n := len(c) / 2
	xs, ys := make([]float64, n), make([]float64, n)
	for i := 0; i < n; i++ {
		xs[i], ys[i] = c[2*i], c[2*i+1]
	}
	y, _ := HermiteAt(xs, ys, HermiteSlopes(xs, ys), x)
	return y
}
