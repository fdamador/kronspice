// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package em

// The temporal field, HYPOTHETICAL (CLAUDE.md §3f, register H4): P. M. Jack,
// "Physical Space as a Quaternion Structure, I: Maxwell Equations. A Brief
// Note", arXiv:math-ph/0307038, 2003 (reference/0307038v1.pdf). Off by
// default; results are labelled hypothetical and the T-energy keeps its own
// ledger column. No experiment supports it.
//
// Jack keeps both the symmetric and antisymmetric quaternion derivative of
// the potential A = U + A₁i + A₂j + A₃k with d/dr = (1/c)∂/∂t + i∂x + j∂y +
// k∂z (eqs. 7–10); E gains a scalar part, the temporal field (eq. 29),
//
//	Gaussian:  T = −(1/c)∂U/∂t + div A
//	SI:        T = c·div A − (1/c)∂φ/∂t            [V/m]
//
// (SI by A_G = c·A_SI, U = φ). Its sign on the time term is that of Jack's
// Euclidean d/dr, so T is not the Lorenz combination div A + (1/c²)∂φ/∂t of
// the Aharonov–Bohm scalar S in em/scalar: T is not a Lorentz scalar. E and
// B are the usual −∇φ − ∂A/∂t and curl A; two field equations change
// (eqs. 25–28), in SI
//
//	curl B = μ₀J + (1/c²)∂E/∂t + (1/c)·grad T      div E = ρ/ε₀ + (1/c)∂T/∂t
//	curl E = −∂B/∂t                                div B = 0
//
// Two consequences the paper does not state, derived here and tested
// (CLAUDE.md §3f asks for both before results are used):
//
// Charge conservation fails wherever T is not harmonic in the Euclidean
// four-space Jack's d/dr spans:
//
//	∂ρ/∂t + div J = −(1/(μ₀c))·(∇²T + (1/c²)∂²T/∂t²)
//
// (the plus sign is the Euclidean signature; for the AB scalar it is the
// wave operator and S has a retarded source). TemporalChargeDefect
// evaluates it; every run reports it.
//
// Energy theorem: from the two modified equations,
//
//	∂/∂t(½ε₀E² + B²/2μ₀ − ½ε₀T²) + div(E×B/μ₀ + ε₀c·T·E) = −J·E + c·ρ·T
//
// so T carries NEGATIVE energy density −½ε₀T², an extra longitudinal flux
// ε₀cTE, and exchanges c·ρ·T with charge at rest: Jack's reversible heat
// −qTc (Sec. III.A). The T terms go in their own (hypothetical) ledger
// column; a negative-energy field can feed growth without limit, which is
// the first thing a run must watch.
//
// Thermoelectric coupling. Jack sets T = T(K) in a homogeneous medium
// (eq. 34) and identifies the Thomson coefficient h_T from the Joule–Thomson
// form of Ampère's law (eqs. 35–37): Gaussian h_T = −(c/4πσ)·dT/dK, so in SI
//
//	dT/dK = −σ·μ₀·c·h_T        [V/(m·K)]
//	dQ/dt = J²/σ − h_T·J·grad K (eq. 36)
//
// with σ [S/m] and h_T [V/K] from tabulated, cited material data, so the
// model makes numerical predictions; its signature is an EMF from a
// temperature that changes in time (Bridgman's unobserved effect), the
// measurement target of the §3e Bi–Al element.

// TemporalPotential is a declared potential: φ [V] and A [V·s/m] as
// functions of position [m] and time [s].
type TemporalPotential struct {
	Phi func(x [3]float64, t float64) float64
	A   func(x [3]float64, t float64) [3]float64
}

func (p TemporalPotential) phi(x [3]float64, t float64) float64 {
	if p.Phi == nil {
		return 0
	}
	return p.Phi(x, t)
}

func (p TemporalPotential) a(x [3]float64, t float64) [3]float64 {
	if p.A == nil {
		return [3]float64{}
	}
	return p.A(x, t)
}

// TemporalField is Jack's T = c·div A − (1/c)∂φ/∂t [V/m] by central
// differences of step h [m] (time step h/c).
func TemporalField(p TemporalPotential, x [3]float64, t, h float64) float64 {
	div := 0.0
	for a := 0; a < 3; a++ {
		div += (p.a(shift(x, a, h), t)[a] - p.a(shift(x, a, -h), t)[a]) / (2 * h)
	}
	dt := h / SpeedOfLight
	return SpeedOfLight*div - (p.phi(x, t+dt)-p.phi(x, t-dt))/(2*dt)/SpeedOfLight
}

// TemporalFields returns E [V/m] and B [T] (standard definitions).
func TemporalFields(p TemporalPotential, x [3]float64, t, h float64) (E, B [3]float64) {
	dt := h / SpeedOfLight
	ap, am := p.a(x, t+dt), p.a(x, t-dt)
	for c := 0; c < 3; c++ {
		E[c] = -(p.phi(shift(x, c, h), t)-p.phi(shift(x, c, -h), t))/(2*h) - (ap[c]-am[c])/(2*dt)
	}
	d := func(a, c int) float64 { return (p.a(shift(x, a, h), t)[c] - p.a(shift(x, a, -h), t)[c]) / (2 * h) }
	B = [3]float64{d(1, 2) - d(2, 1), d(2, 0) - d(0, 2), d(0, 1) - d(1, 0)}
	return E, B
}

// TemporalSources are ρ [C/m³] and J [A/m²] that Jack's equations (25),
// (27) require of the potential, with the temporal field at the point.
type TemporalSources struct {
	T   float64
	Rho float64
	J   [3]float64
}

// TemporalSourcesAt computes the sources at (x, t): outer step h, fields and
// T with inner step h/2.
func TemporalSourcesAt(p TemporalPotential, x [3]float64, t, h float64) TemporalSources {
	hi := h / 2
	c := SpeedOfLight
	dt := h / c
	field := func(y [3]float64, s float64) ([3]float64, [3]float64) { return TemporalFields(p, y, s, hi) }
	T := func(y [3]float64, s float64) float64 { return TemporalField(p, y, s, hi) }
	var src TemporalSources
	src.T = T(x, t)
	divE := 0.0
	var dB [3][3]float64 // dB[a][c] = ∂B_c/∂x_a
	var gT [3]float64
	for a := 0; a < 3; a++ {
		ep, bp := field(shift(x, a, h), t)
		em, bm := field(shift(x, a, -h), t)
		divE += (ep[a] - em[a]) / (2 * h)
		for k := 0; k < 3; k++ {
			dB[a][k] = (bp[k] - bm[k]) / (2 * h)
		}
		gT[a] = (T(shift(x, a, h), t) - T(shift(x, a, -h), t)) / (2 * h)
	}
	ep, _ := field(x, t+dt)
	em, _ := field(x, t-dt)
	dTdt := (T(x, t+dt) - T(x, t-dt)) / (2 * dt)
	src.Rho = Eps0 * (divE - dTdt/c)
	curlB := [3]float64{dB[1][2] - dB[2][1], dB[2][0] - dB[0][2], dB[0][1] - dB[1][0]}
	for k := 0; k < 3; k++ {
		src.J[k] = (curlB[k] - (ep[k]-em[k])/(2*dt)/(c*c) - gT[k]/c) / Mu0
	}
	return src
}

// TemporalChargeDefect is ∂ρ/∂t + div J = −(∇²T + (1/c²)∂²T/∂t²)/(μ₀c)
// [A/m³], from T by central differences of step h.
func TemporalChargeDefect(p TemporalPotential, x [3]float64, t, h float64) float64 {
	T := func(y [3]float64, s float64) float64 { return TemporalField(p, y, s, h/2) }
	t0 := T(x, t)
	lap := 0.0
	for a := 0; a < 3; a++ {
		lap += (T(shift(x, a, h), t) - 2*t0 + T(shift(x, a, -h), t)) / (h * h)
	}
	dt := h / SpeedOfLight
	tt := (T(x, t+dt) - 2*t0 + T(x, t-dt)) / (dt * dt)
	return -(lap + tt/(SpeedOfLight*SpeedOfLight)) / (Mu0 * SpeedOfLight)
}

// TemporalEnergy returns the energy density u [J/m³] (including the
// negative −½ε₀T²) and flux P [W/m²] of the derived theorem.
func TemporalEnergy(p TemporalPotential, x [3]float64, t, h float64) (u float64, P [3]float64) {
	E, B := TemporalFields(p, x, t, h)
	T := TemporalField(p, x, t, h)
	u = 0.5*Eps0*(E[0]*E[0]+E[1]*E[1]+E[2]*E[2]) + (B[0]*B[0]+B[1]*B[1]+B[2]*B[2])/(2*Mu0) - 0.5*Eps0*T*T
	ex := [3]float64{E[1]*B[2] - E[2]*B[1], E[2]*B[0] - E[0]*B[2], E[0]*B[1] - E[1]*B[0]}
	for k := 0; k < 3; k++ {
		P[k] = ex[k]/Mu0 + Eps0*SpeedOfLight*T*E[k]
	}
	return u, P
}

// TemporalThomsonSlope is Jack's dT/dK = −σ·μ₀·c·h_T [V/(m·K)] for a
// medium of conductivity σ [S/m] and Thomson coefficient h_T [V/K].
func TemporalThomsonSlope(sigma, hT float64) float64 { return -sigma * Mu0 * SpeedOfLight * hT }

// ThomsonHeat is eq. (36), dQ/dt = J²/σ − h_T·J·grad K [W/m³].
func ThomsonHeat(J, gradK [3]float64, sigma, hT float64) float64 {
	return (J[0]*J[0]+J[1]*J[1]+J[2]*J[2])/sigma - hT*(J[0]*gradK[0]+J[1]*gradK[1]+J[2]*gradK[2])
}

// TemporalEMF1D is the hypothetical EMF [V] across a length L [m] of a
// medium constrained to one dimension (Jack's "anisotropy"), when its
// temperature changes uniformly at rate dK/dt [K/s]: div E_T = (1/c)·dT/dK·
// dK/dt with E_T = 0 at one end gives E_T = (1/c)(dT/dK)(dK/dt)·x and an
// EMF (1/c)(dT/dK)(dK/dt)L²/2. It is an upper estimate (no transverse
// spreading); the standard prediction is zero.
func TemporalEMF1D(dTdK, dKdt, L float64) float64 {
	return dTdK * dKdt * L * L / (2 * SpeedOfLight)
}
