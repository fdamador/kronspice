// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
)

// Bernoulli numbers B_2, B_4, …, B_24 for the Euler–Maclaurin tail.
var bernoulli2k = [...]float64{
	1.0 / 6, -1.0 / 30, 1.0 / 42, -1.0 / 30, 5.0 / 66, -691.0 / 2730,
	7.0 / 6, -3617.0 / 510, 43867.0 / 798, -174611.0 / 330, 854513.0 / 138, -236364091.0 / 2730,
}

// Zeta returns ζ(s) for Re s > 0, s ≠ 1, by Euler–Maclaurin summation
// (H. M. Edwards, Riemann's Zeta Function, Academic Press 1974, §6.4):
//
//	ζ(s) = Σ_{n<N} n^(−s) + N^(1−s)/(s−1) + ½N^(−s)
//	     + Σ_{k=1}^{K} B_2k/(2k)! · s(s+1)…(s+2k−2) · N^(−s−2k+1) + R
//
// N grows with |Im s| so the remainder stays near round-off for the
// heights used here (|Im s| ≤ 1500; TestZeros checks Odlyzko's zeros).
func Zeta(s complex128) complex128 {
	t := math.Abs(imag(s))
	n := 20 + int(t/2)
	var sum complex128
	for k := 1; k < n; k++ {
		sum += cmplx.Exp(-s * complex(math.Log(float64(k)), 0))
	}
	N := complex(float64(n), 0)
	lnN := complex(math.Log(float64(n)), 0)
	nps := cmplx.Exp(-s * lnN) // N^(−s)
	sum += N*nps/(s-1) + nps/2
	// Tail: term_k = B_2k/(2k)! · s(s+1)…(s+2k−2) · N^(−s−2k+1).
	poch := s      // s(s+1)…(s+2k−2) for k = 1
	pow := nps / N // N^(−s−1)
	fact := 2.0    // (2k)!
	for k := 1; k <= len(bernoulli2k); k++ {
		sum += complex(bernoulli2k[k-1]/fact, 0) * poch * pow
		poch *= (s + complex(float64(2*k-1), 0)) * (s + complex(float64(2*k), 0))
		pow /= N * N
		fact *= float64((2*k + 1) * (2*k + 2))
	}
	return sum
}

// Theta is the Riemann–Siegel theta function θ(t) = arg Γ(¼ + it/2) −
// (t/2) ln π, by its Stirling series (Edwards §6.5), accurate to ~1e-12
// for t ≥ 10.
func Theta(t float64) float64 {
	return t/2*math.Log(t/(2*math.Pi)) - t/2 - math.Pi/8 +
		1/(48*t) + 7/(5760*t*t*t) + 31/(80640*math.Pow(t, 5)) + 127/(430080*math.Pow(t, 7))
}

// HardyZ is Z(t) = e^{iθ(t)} ζ(½ + it), real for real t; its sign changes
// are the zeros of ζ on the critical line.
func HardyZ(t float64) float64 {
	return real(cmplx.Exp(complex(0, Theta(t))) * Zeta(complex(0.5, t)))
}

// SmoothCount is the Riemann–von Mangoldt main term N̄(T) = θ(T)/π + 1 of
// the number of zeros with 0 < Im ρ < T (the rest is S(T), |S| small).
func SmoothCount(t float64) float64 { return Theta(t)/math.Pi + 1 }

// ZerosUpTo returns the heights of the zeros of Z(t) in (10, T), found as
// sign changes on a grid of step dt and refined by bisection to double precision.
// A pair closer than dt would be missed; TestZeros checks the counts
// N(100) = 29 and N(1000) = 649 (A. M. Odlyzko's tables) for that.
func ZerosUpTo(T, dt float64) []float64 {
	var zs []float64
	a, za := 10.0, HardyZ(10)
	for a < T {
		b := math.Min(a+dt, T)
		zb := HardyZ(b)
		if za == 0 {
			zs = append(zs, a)
		} else if za*zb < 0 {
			lo, hi, zlo := a, b, za
			for hi-lo > 4e-16*hi {
				m := 0.5 * (lo + hi)
				zm := HardyZ(m)
				if zm*zlo <= 0 {
					hi = m
				} else {
					lo, zlo = m, zm
				}
			}
			zs = append(zs, 0.5*(lo+hi))
		}
		a, za = b, zb
	}
	return zs
}

// Odlyzko10 are the first ten zeros' heights (A. M. Odlyzko, tables of
// zeros of the Riemann zeta function, to 20 digits; here to double).
var Odlyzko10 = [...]float64{
	14.134725141734693790, 21.022039638771554993, 25.010857580145688763,
	30.424876125859513210, 32.935061587739189691, 37.586178158825671257,
	40.918719012147495187, 43.327073280914999519, 48.005150881167159727,
	49.773832477672302181,
}
