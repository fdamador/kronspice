// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package scalar

// Analytic cavity spectra of extended (Aharonov–Bohm) electrodynamics in
// perfectly conducting cavities with the Dirichlet wall condition S = 0:
// the benchmark set of N. Rentzber, J. Howard, F. O. Minotti, A. Pinchuk,
// G. Modanese, "Scalar-Longitudinal Modes of Extended Electrodynamics in
// Perfectly Conducting Cavities and Trapped Modes of Divergence Cleaning,"
// arXiv:2610.33953 (2026), companion of arXiv:2610.28916 (waveguides).
//
// With S = 0 on the wall the sectors separate (their Theorem 1): the
// classical TE, TM (and, in a coaxial cavity, TEM) spectrum is unchanged,
// and the scalar-longitudinal (SL) modes, B = 0 and E along grad S, ring at
// ω = c√λ with λ a Dirichlet eigenvalue of the volume. In a uniform
// cavity of length L along z,
//
//	TM_mnp:  ω² = c²(k_c,TM² + (pπ/L)²),  p ≥ 0
//	TE_mnp:  ω² = c²(k_c,TE² + (pπ/L)²),  p ≥ 1
//	TEM_p:   ω  = c pπ/L,                 p ≥ 1   (coaxial only)
//	SL_mnp:  ω² = c²(k_c,TM² + (pπ/L)²),  p ≥ 1
//
// so every SL level with p ≥ 1 coincides with the TM level of the same
// indices (their Theorem 2) and a frequency alone cannot reveal the
// scalar sector. Their Proposition 4: with a connected wall at least three
// electromagnetic modes (counted with degeneracy) lie strictly below the
// first SL level, exactly three in a cube.
//
// The physical-conductor condition ∂S/∂n = 0 couples the sectors and has
// no separate SL family; it is not modelled here (deferred in the paper).
// The standard prediction is S = 0: no SL mode is excited by conserved
// sources (their Corollary 1). These functions are the continuum targets
// for Region (the Yee-grid AB scheme) and for em.FDTD.

import (
	"math"
	"sort"

	"github.com/fdamador/kronspice/em"
)

// Family names a mode family.
type Family string

const (
	TE  Family = "TE"
	TM  Family = "TM"
	TEM Family = "TEM"
	SL  Family = "SL"
)

// CavityMode is one level of a cavity spectrum.
type CavityMode struct {
	Family  Family
	M, N, P int     // indices (rectangular: m, n along x, y; cylindrical: azimuthal m, radial root n)
	Omega   float64 // angular frequency [rad/s]
	Degen   int     // degeneracy (2 for the cos/sin pair of azimuthal m ≥ 1)
}

// Spectrum is a list of modes sorted by frequency.
type Spectrum []CavityMode

func (s Spectrum) sorted() Spectrum {
	sort.SliceStable(s, func(i, j int) bool { return s[i].Omega < s[j].Omega })
	return s
}

// Lowest returns the lowest mode of a family (ok false if none listed).
func (s Spectrum) Lowest(f Family) (CavityMode, bool) {
	for _, m := range s {
		if m.Family == f {
			return m, true
		}
	}
	return CavityMode{}, false
}

// EMBelowFirstSL counts electromagnetic modes (TE, TM, TEM, with
// degeneracy) strictly below the first SL level, to relative tolerance
// tol (Proposition 4 of arXiv:2610.33953).
func (s Spectrum) EMBelowFirstSL(tol float64) int {
	sl, ok := s.Lowest(SL)
	if !ok {
		return -1
	}
	n := 0
	for _, m := range s {
		if m.Family != SL && m.Omega < sl.Omega*(1-tol) {
			n += m.Degen
		}
	}
	return n
}

// RectCavity lists the modes of a rectangular cavity a × b × L (x, y, z)
// up to ωmax [rad/s].
func RectCavity(a, b, L, wmax float64) Spectrum {
	c := em.SpeedOfLight
	var out Spectrum
	kmax := wmax / c
	mmax := int(kmax*a/math.Pi) + 1
	nmax := int(kmax*b/math.Pi) + 1
	pmax := int(kmax*L/math.Pi) + 1
	for m := 0; m <= mmax; m++ {
		for n := 0; n <= nmax; n++ {
			for p := 0; p <= pmax; p++ {
				w := c * math.Pi * math.Sqrt(sq(float64(m)/a)+sq(float64(n)/b)+sq(float64(p)/L))
				if w == 0 || w > wmax {
					continue
				}
				if m >= 1 && n >= 1 {
					out = append(out, CavityMode{TM, m, n, p, w, 1})
					if p >= 1 {
						out = append(out, CavityMode{SL, m, n, p, w, 1})
					}
				}
				if (m >= 1 || n >= 1) && p >= 1 {
					out = append(out, CavityMode{TE, m, n, p, w, 1})
				}
			}
		}
	}
	return out.sorted()
}

// CircCavity lists the modes of a circular cylindrical cavity of radius
// a and length L up to ωmax.
func CircCavity(a, L, wmax float64) Spectrum {
	c := em.SpeedOfLight
	xmax := wmax / c * a
	var out Spectrum
	for m := 0; ; m++ {
		tm := besselRoots(func(x float64) float64 { return math.Jn(m, x) }, xmax)
		te := besselRoots(func(x float64) float64 { return djn(m, x) }, xmax)
		if len(tm) == 0 && len(te) == 0 {
			break
		}
		deg := 1
		if m >= 1 {
			deg = 2
		}
		out = append(out, axialLevels(TM, m, tm, a, L, wmax, deg)...)
		out = append(out, axialLevels(TE, m, te, a, L, wmax, deg)...)
		out = append(out, axialLevels(SL, m, tm, a, L, wmax, deg)...)
	}
	return out.sorted()
}

// CoaxCavity lists the modes of a coaxial cavity with inner radius a,
// outer radius b and length L up to ωmax. The cross-section roots x are
// k_c·a.
func CoaxCavity(a, b, L, wmax float64) Spectrum {
	c := em.SpeedOfLight
	rho := b / a
	xmax := wmax / c * a
	var out Spectrum
	for p := 1; ; p++ {
		w := c * float64(p) * math.Pi / L
		if w > wmax {
			break
		}
		out = append(out, CavityMode{TEM, 0, 0, p, w, 1})
	}
	for m := 0; ; m++ {
		tm := besselRoots(func(x float64) float64 {
			return math.Jn(m, x)*math.Yn(m, rho*x) - math.Jn(m, rho*x)*math.Yn(m, x)
		}, xmax)
		te := besselRoots(func(x float64) float64 {
			return djn(m, x)*dyn(m, rho*x) - djn(m, rho*x)*dyn(m, x)
		}, xmax)
		if len(tm) == 0 && len(te) == 0 {
			break
		}
		deg := 1
		if m >= 1 {
			deg = 2
		}
		out = append(out, axialLevels(TM, m, tm, a, L, wmax, deg)...)
		out = append(out, axialLevels(TE, m, te, a, L, wmax, deg)...)
		out = append(out, axialLevels(SL, m, tm, a, L, wmax, deg)...)
	}
	return out.sorted()
}

// axialLevels adds the axial index p to cross-section roots x = k_c·a.
func axialLevels(f Family, m int, roots []float64, a, L, wmax float64, deg int) []CavityMode {
	c := em.SpeedOfLight
	p0 := 0
	if f != TM {
		p0 = 1
	}
	var out []CavityMode
	for n, x := range roots {
		for p := p0; ; p++ {
			w := c * math.Sqrt(sq(x/a)+sq(float64(p)*math.Pi/L))
			if w > wmax {
				break
			}
			out = append(out, CavityMode{f, m, n + 1, p, w, deg})
		}
	}
	return out
}

// CleaningTrappedMode is a trapped mode of damped hyperbolic divergence
// cleaning (generalized-Lagrange-multiplier form: the cleaning scalar ψ
// obeys ψ̈ + ψ̇/τ + v²λψ = 0 on a Dirichlet eigenvalue λ of the volume,
// arXiv:2610.33953 Sec. on divergence cleaning). It returns the slowest
// decay rate [1/s] and the ringing frequency [rad/s] (zero when
// overdamped). With τ → ∞ and v = c the mode is an undamped SL mode.
func CleaningTrappedMode(v, tau, lambda float64) (rate, omega float64) {
	g := 1 / (2 * tau)
	w2 := v * v * lambda
	d := g*g - w2
	switch {
	case math.Abs(d) <= 1e-12*w2: // critical: the square root would amplify round-off
		return g, 0
	case d < 0:
		return g, math.Sqrt(-d)
	}
	return g - math.Sqrt(d), 0
}

// CriticalCleaningTau is the damping time that makes the slowest trapped
// mode decay fastest: 1/(2τ*) = v√λ₁ (their Eq. 38), with λ₁ the lowest
// Dirichlet eigenvalue. For a cube of side a, λ₁ = 3π²/a² and
// τ* = a/(2√3 π v) ≈ 0.0919 a/v.
func CriticalCleaningTau(v, lambda1 float64) float64 {
	return 1 / (2 * v * math.Sqrt(lambda1))
}

func sq(x float64) float64 { return x * x }

// djn is dJ_m/dx; dyn is dY_m/dx.
func djn(m int, x float64) float64 {
	if m == 0 {
		return -math.J1(x)
	}
	return 0.5 * (math.Jn(m-1, x) - math.Jn(m+1, x))
}

func dyn(m int, x float64) float64 {
	if m == 0 {
		return -math.Y1(x)
	}
	return 0.5 * (math.Yn(m-1, x) - math.Yn(m+1, x))
}

// besselRoots finds the sign changes of f on (0, xmax] by scanning and
// bisection; x = 0 itself is never a root here.
func besselRoots(f func(float64) float64, xmax float64) []float64 {
	const h = 1e-3
	var out []float64
	x0 := h
	f0 := f(x0)
	for x1 := x0 + h; x1 <= xmax+h; x1 += h {
		f1 := f(x1)
		if f0 == 0 {
			out = append(out, x0)
		} else if (f0 < 0) != (f1 < 0) {
			lo, hi, flo := x0, x1, f0
			for i := 0; i < 60; i++ {
				mid := 0.5 * (lo + hi)
				fm := f(mid)
				if (fm < 0) == (flo < 0) {
					lo, flo = mid, fm
				} else {
					hi = mid
				}
			}
			if r := 0.5 * (lo + hi); r <= xmax {
				out = append(out, r)
			}
		}
		x0, f0 = x1, f1
	}
	return out
}
