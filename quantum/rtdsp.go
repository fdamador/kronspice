// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

// Self-consistent Schrödinger–Poisson model of a layered tunnelling
// device (the coherent, Hartree level of RTD modelling): electrons are
// injected from both doped contacts as scattering states of the
// effective-mass equation on a grid, their density sets the electrostatic
// potential through Poisson's equation, and the two are iterated to
// self-consistency at each bias. The current is Tsu–Esaki's on the
// self-consistent band profile.
//
// Sources: quantum transmitting boundary method on a finite-difference
// grid (C. S. Lent, D. J. Kirkner, J. Appl. Phys. 67, 6353, 1990);
// BenDaniel–Duke mass at half points; scattering-state density
// n(z) = Σ_{L,R} ∫ dk/2π |ψ_k(z)|²·(m*kT/πħ²)·ln(1 + e^((μ−E)/kT)) (e.g.
// W. R. Frensley, Rev. Mod. Phys. 62, 745, 1990, §III; the transverse
// sum uses the lead mass, as Tsu–Esaki does); Poisson solved by Newton
// with the predictor–corrector density n·e^(e·δφ/kT) (A. Trellakis et
// al., J. Appl. Phys. 81, 7880, 1997).
//
// What it adds over Structure: charge in the well and the emitter's
// accumulation and the collector's depletion, so the bias divides itself
// over the device. What it still leaves out: scattering (phonons, interface
// roughness), the valley current that comes with it, and the X valley.

import (
	"errors"
	"fmt"
	"math"
	"math/cmplx"
)

// ErrNoSelfConsistency reports a Poisson–Schrödinger loop that did not
// converge.
var ErrNoSelfConsistency = errors.New("quantum: Schrödinger–Poisson not self-consistent")

// Region is a layer of the self-consistent device.
type Region struct {
	Width float64 // [m]
	// Offset is the conduction-band offset against the contacts [J].
	Offset float64
	Mass   float64 // effective mass [kg]
	EpsR   float64 // relative permittivity
	Donors float64 // ionized donor density [1/m³]
}

// Device is a layered structure between two doped contacts; the first and
// last regions are the contacts and must be long enough to be neutral at
// their outer ends.
type Device struct {
	Regions     []Region
	Temperature float64
	// Step is the grid spacing (default 0.1 nm, at most a tenth of the
	// narrowest region).
	Step float64
	// Tol is the potential change at which the loop stops [V] (default
	// 1e-6); MaxIter bounds it (default 200).
	Tol     float64
	MaxIter int
}

// SPResult is one self-consistent bias point.
type SPResult struct {
	Bias    float64   // V [V]
	Z       []float64 // grid [m]
	Band    []float64 // conduction-band edge U(z) [J], contacts at 0 and −eV
	Density []float64 // electrons [1/m³]
	Current float64   // [A/m²]
	Fermi   float64   // emitter Fermi level above its band edge [J]
	Iter    int
	// WellCharge is the electron sheet density [1/m²] between the outer
	// edges of the first and last regions with a band offset.
	WellCharge float64
}

type spGrid struct {
	z, offset, mass, eps, donors []float64 // nodes
	mh, eh                       []float64 // half points j+½
	a                            float64
}

func (d Device) grid() (*spGrid, error) {
	if len(d.Regions) < 3 || !(d.Temperature >= 0) {
		return nil, fmt.Errorf("%w: need contacts and at least one inner region", ErrBadStructure)
	}
	a := d.Step
	if a == 0 {
		a = 1e-10
	}
	for _, r := range d.Regions {
		if !(r.Width > 0) || !(r.Mass > 0) || !(r.EpsR > 0) || r.Donors < 0 {
			return nil, fmt.Errorf("%w: region %+v", ErrBadStructure, r)
		}
		a = math.Min(a, r.Width/10)
	}
	g := &spGrid{a: a}
	z := 0.0
	for _, r := range d.Regions {
		n := int(math.Round(r.Width / a))
		for i := 0; i < n; i++ {
			g.z = append(g.z, z+(float64(i)+0.5)*a)
			g.offset = append(g.offset, r.Offset)
			g.mass = append(g.mass, r.Mass)
			g.eps = append(g.eps, r.EpsR*vacuumPermittivity)
			g.donors = append(g.donors, r.Donors)
		}
		z += float64(n) * a
	}
	N := len(g.z)
	g.mh = make([]float64, N-1)
	g.eh = make([]float64, N-1)
	for j := 0; j+1 < N; j++ {
		g.mh[j] = 0.5 * (g.mass[j] + g.mass[j+1])
		g.eh[j] = 0.5 * (g.eps[j] + g.eps[j+1])
	}
	return g, nil
}

const vacuumPermittivity = 8.8541878128e-12

// lattice wave number of energy E (relative to the band edge U) on a lead
// of hopping t: e^(ika) with |e^(ika)| ≤ 1 (propagating or decaying).
func leadPhase(E, U, t float64) complex128 {
	c := 1 - (E-U)/(2*t) // cos ka
	if c >= -1 && c <= 1 {
		// Propagating: the outgoing root, sin ka > 0.
		return complex(c, math.Sqrt(1-c*c))
	}
	// Evanescent: the decaying root, |e^(ika)| < 1 (real, of the sign of c).
	r := c - math.Copysign(math.Sqrt(c*c-1), c)
	return complex(r, 0)
}

// scatter solves the open-boundary equation at energy E for injection from
// the left (fromLeft) or right lead, returning ψ on the grid (unit incident
// amplitude) and the transmission probability.
func (g *spGrid) scatter(U []float64, E float64, fromLeft bool, psi []complex128, work []complex128) float64 {
	N := len(U)
	a2 := g.a * g.a
	tL := HBar * HBar / (2 * g.mass[0] * a2)
	tR := HBar * HBar / (2 * g.mass[N-1] * a2)
	t := func(j int) float64 { return HBar * HBar / (2 * g.mh[j] * a2) } // between j, j+1
	pL, pR := leadPhase(E, U[0], tL), leadPhase(E, U[N-1], tR)
	// Tridiagonal (E − H − Σ)ψ = s: diag, off (symmetric: −t).
	diag := work[:N]
	rhs := psi
	for j := 0; j < N; j++ {
		h := U[j]
		if j > 0 {
			h += t(j - 1)
		} else {
			h += tL
		}
		if j < N-1 {
			h += t(j)
		} else {
			h += tR
		}
		diag[j] = complex(E-h, 0)
		rhs[j] = 0
	}
	diag[0] += complex(tL, 0) * pL
	diag[N-1] += complex(tR, 0) * pR
	if fromLeft {
		rhs[0] = complex(tL, 0) * (pL - 1/pL)
	} else {
		rhs[N-1] = complex(tR, 0) * (pR - 1/pR)
	}
	// Tridiagonal solve with partial pivoting (the band grows a second
	// superdiagonal). Plain Thomas elimination breaks down near a lead's
	// band edge, where the self-energy is almost real and a leading block
	// can be singular.
	sub := make([]complex128, N) // sub[j] = A[j][j−1]
	sup := work[N : 2*N]         // A[j][j+1]
	sup2 := make([]complex128, N)
	for j := 0; j < N; j++ {
		if j > 0 {
			sub[j] = complex(t(j-1), 0)
		}
		if j < N-1 {
			sup[j] = complex(t(j), 0)
		}
		sup2[j] = 0
	}
	for j := 0; j < N-1; j++ {
		// Rows j and j+1 compete for the pivot in column j.
		if cmplx.Abs(sub[j+1]) > cmplx.Abs(diag[j]) {
			diag[j], sub[j+1] = sub[j+1], diag[j]
			sup[j], diag[j+1] = diag[j+1], sup[j]
			sup2[j], sup[j+1] = sup[j+1], sup2[j]
			rhs[j], rhs[j+1] = rhs[j+1], rhs[j]
		}
		m := sub[j+1] / diag[j]
		diag[j+1] -= m * sup[j]
		if j+1 < N-1 {
			sup[j+1] -= m * sup2[j]
		}
		rhs[j+1] -= m * rhs[j]
	}
	psi[N-1] = rhs[N-1] / diag[N-1]
	for j := N - 2; j >= 0; j-- {
		v := rhs[j] - sup[j]*psi[j+1]
		if j+2 < N {
			v -= sup2[j] * psi[j+2]
		}
		psi[j] = v / diag[j]
	}
	// Flux ratio: v ∝ t·sin(ka) = t·Im(e^(ika)).
	vin, vout := tL*imag(pL), tR*imag(pR)
	out := psi[N-1]
	if !fromLeft {
		vin, vout = vout, vin
		out = psi[0]
	}
	if vout <= 0 || vin <= 0 {
		return 0
	}
	return real(out*cmplx.Conj(out)) * vout / vin
}

// soft is kT·ln(1 + e^(x/kT)), its T = 0 limit max(0, x).
func soft(x, kT float64) float64 {
	if kT == 0 {
		return math.Max(0, x)
	}
	if x > 0 {
		return x + kT*math.Log1p(math.Exp(-x/kT))
	}
	return kT * math.Log1p(math.Exp(x/kT))
}

// density integrates the scattering states of both leads into n(z), and
// returns the transmission-weighted current J [A/m²] on the same energies.
func (d Device) density(g *spGrid, U []float64, muL, muR float64, n []float64, qa, qb int) float64 {
	N := len(U)
	kT := Boltzmann * d.Temperature
	a2 := g.a * g.a
	mL, mR := g.mass[0], g.mass[N-1]
	tL := HBar * HBar / (2 * mL * a2)
	tR := HBar * HBar / (2 * mR * a2)
	for j := range n {
		n[j] = 0
	}
	psi := make([]complex128, N)
	work := make([]complex128, 2*N)
	current := 0.0
	// One lead at a time: weight per unit energy dk/2π = dE/(2π·2ta·sin ka),
	// transverse sum F = (m kT/πħ²)·ln(1 + e^((μ−E)/kT)).
	for _, left := range []bool{true, false} {
		U0, t, m, mu, muO := U[0], tL, mL, muL, muR
		if !left {
			U0, t, m, mu, muO = U[N-1], tR, mR, muR, muL
		}
		lo, hi := U0, mu+30*kT+1e-3*Charge
		if hi <= lo {
			continue
		}
		vec := func(E float64, out []float64) float64 {
			T := g.scatter(U, E, left, psi, work)
			p := leadPhase(E, U0, t)
			v := 2 * t * g.a * imag(p)
			if v <= 0 {
				for j := range out {
					out[j] = 0
				}
				return 0
			}
			w := m / (math.Pi * HBar * HBar) * soft(mu-E, kT) / (2 * math.Pi * v)
			for j := range out {
				out[j] = w * real(psi[j]*cmplx.Conj(psi[j]))
			}
			// Tsu–Esaki: e·m/(2π²ħ³)·T·[soft(μ−E) − soft(μ'−E)] per energy.
			// The net current T·(F_L − F_R) is counted once, on the left
			// lead's energies (T = 0 below either lead's band edge); the
			// right lead's states add only to the density.
			if !left {
				return 0
			}
			return Charge * m / (2 * math.Pi * math.Pi * HBar * HBar * HBar) * T * (soft(mu-E, kT) - soft(muO-E, kT))
		}
		// Adaptive Simpson in energy on the vector n and the scalar J,
		// split from an initial grid fine enough to see narrow resonances.
		// Integrable 1/√E edge: substitute E = U0 + s².
		smax := math.Sqrt(hi - lo)
		const n0 = 400
		h := smax / n0
		fa := make([]float64, N)
		fm := make([]float64, N)
		fb := make([]float64, N)
		acc := make([]float64, N)
		at := func(s float64, out []float64) float64 {
			jv := vec(lo+s*s, out)
			for j := range out {
				out[j] *= 2 * s
			}
			return jv * 2 * s
		}
		// Absolute tolerances per unit s, from the contact density and the
		// Tsu–Esaki scale e·m(μ − U₀ + kT)²/2π²ħ³.
		tolN := 1e-5 * g.donors[0] * float64(qb-qa+1) / smax
		w0 := mu - U0 + kT
		tolJ := 1e-5 * Charge * m / (2 * math.Pi * math.Pi * HBar * HBar * HBar) * w0 * w0 / smax
		// Depth limit: resolves resonances down to 2^-14 of an initial
		// interval; sharper ones (emitter notch states) are integrated at
		// that resolution.
		const maxDepth = 14
		var rec func(a, b float64, fa, fm, fb []float64, ja, jm, jb float64, depth int)
		rec = func(a, b float64, fa, fm, fb []float64, ja, jm, jb float64, depth int) {
			m := (a + b) / 2
			l := make([]float64, N)
			r := make([]float64, N)
			jl := at((a+m)/2, l)
			jr := at((m+b)/2, r)
			// Error: on the scalar total density and on J.
			sum := func(v []float64) float64 {
				s := 0.0
				for _, x := range v[qa : qb+1] {
					s += x
				}
				return s
			}
			whole := (b - a) / 6 * (sum(fa) + 4*sum(fm) + sum(fb))
			split := (b-a)/12*(sum(fa)+4*sum(l)+sum(fm)) + (b-a)/12*(sum(fm)+4*sum(r)+sum(fb))
			wj := (b - a) / 6 * (ja + 4*jm + jb)
			sj := (b-a)/12*(ja+4*jl+jm) + (b-a)/12*(jm+4*jr+jb)
			if depth <= 0 || (math.Abs(split-whole) <= 15*tolN*(b-a) && math.Abs(sj-wj) <= 15*tolJ*(b-a)) {
				for j := range acc {
					acc[j] += (b-a)/12*(fa[j]+4*l[j]+fm[j]) + (b-a)/12*(fm[j]+4*r[j]+fb[j])
				}
				current += sj
				return
			}
			rec(a, m, fa, l, fm, ja, jl, jm, depth-1)
			rec(m, b, fm, r, fb, jm, jr, jb, depth-1)
		}
		jprev := at(0, fa)
		for i := 0; i < n0; i++ {
			a, b := float64(i)*h, float64(i+1)*h
			jm := at((a+b)/2, fm)
			jb := at(b, fb)
			rec(a, b, append([]float64(nil), fa...), append([]float64(nil), fm...), append([]float64(nil), fb...), jprev, jm, jb, maxDepth)
			copy(fa, fb)
			jprev = jb
		}
		for j := range n {
			n[j] += acc[j]
		}
	}
	return current
}

// tfDensity is the 3-D Fermi–Dirac density of a parabolic band of mass m
// with the Fermi level η above its edge, n = (1/2π²)(2m/ħ²)^(3/2)·
// ∫√E f(E − η) dE, and dn/dη (Thomas–Fermi, local equilibrium).
func tfDensity(m, eta, kT float64) (n, dn float64) {
	pre := math.Pow(2*m/(HBar*HBar), 1.5) / (2 * math.Pi * math.Pi)
	// E = kT·x², dE = 2kT·x dx: ∫ 2(kT)^(3/2) x² f dx on [0, X].
	X := math.Sqrt(math.Max(eta/kT, 0) + 40)
	const K = 400
	h := X / K
	for k := 0; k <= K; k++ {
		x := float64(k) * h
		w := 2.0
		if k == 0 || k == K {
			w = 1
		} else if k%2 == 1 {
			w = 4
		}
		z := (kT*x*x - eta) / kT
		var f, df float64
		if z > 40 {
			f = math.Exp(-z)
			df = f / kT
		} else {
			e := math.Exp(z)
			f = 1 / (1 + e)
			df = e / ((1 + e) * (1 + e)) / kT
		}
		n += w * x * x * f
		dn += w * x * x * df
	}
	c := pre * 2 * math.Pow(kT, 1.5) * h / 3
	return n * c, dn * c
}

// bulkFermi finds the Fermi level μ above the band edge at which the
// lattice's two injected streams give the donor density nd.
func (d Device) bulkFermi(g *spGrid, m, nd float64) float64 {
	kT := Boltzmann * d.Temperature
	t := HBar * HBar / (2 * m * g.a * g.a)
	bulk := func(mu float64) float64 {
		hi := mu + 30*kT + 1e-3*Charge
		if hi <= 0 {
			return 0
		}
		// E = s²; both directions: 2 × ∫ dE F/(2π·v).
		f := func(s float64) float64 {
			E := s * s
			if E <= 0 {
				// Limit s→0 of 2s/v: v ≈ 2ta·ka, ka ≈ s·a·√(m/2)/ħ·…
				E = 1e-30
			}
			p := leadPhase(E, 0, t)
			v := 2 * t * g.a * imag(p)
			return 2 * m / (math.Pi * HBar * HBar) * soft(mu-E, kT) / (2 * math.Pi * v) * 2 * s
		}
		// Smooth integrand in s: composite Simpson on a fine grid.
		smax := math.Sqrt(hi)
		const n0 = 2000
		h := smax / n0
		sum := 0.0
		for k := 0; k <= n0; k++ {
			x := float64(k) * h
			if k == 0 {
				x = 1e-3 * h // the integrand is finite at s → 0; avoid 0/0
			}
			w := 2.0
			if k == 0 || k == n0 {
				w = 1
			} else if k%2 == 1 {
				w = 4
			}
			sum += w * f(x)
		}
		sum *= h / 3
		return sum
	}
	lo, hi := -0.5*Charge, 1.0*Charge
	for i := 0; i < 100; i++ {
		mid := 0.5 * (lo + hi)
		if bulk(mid) < nd {
			lo = mid
		} else {
			hi = mid
		}
	}
	return 0.5 * (lo + hi)
}

// Solve finds the self-consistent band profile and current at bias V ≥ 0
// (the collector at −eV), starting from guess (nil: a linear drop).
func (d Device) Solve(V float64, guess *SPResult) (*SPResult, error) {
	return d.solveWith(V, guess, func(g *spGrid, U []float64, muL, muR float64, n []float64, qa, qb int) (float64, int, int, error) {
		return d.density(g, U, muL, muR, n, qa, qb), qa, qb, nil
	})
}

// quantumDensity fills n on a quantum region lo..hi that contains the
// barriers qa..qb, for the band U and the contact Fermi levels, and returns
// the current [A/m²] and lo, hi; outside it the density is Thomas–Fermi.
type quantumDensity func(g *spGrid, U []float64, muL, muR float64, n []float64, qa, qb int) (J float64, lo, hi int, err error)

// solveWith is the Poisson loop of Solve with the quantum density supplied
// by dens (scattering states or NEGF).
func (d Device) solveWith(V float64, guess *SPResult, dens quantumDensity) (*SPResult, error) {
	g, err := d.grid()
	if err != nil {
		return nil, err
	}
	N := len(g.z)
	tol := d.Tol
	if tol == 0 {
		tol = 1e-6
	}
	maxIter := d.MaxIter
	if maxIter == 0 {
		maxIter = 200
	}
	kT := Boltzmann * d.Temperature
	if kT == 0 {
		return nil, fmt.Errorf("%w: Schrödinger–Poisson needs T > 0", ErrBadStructure)
	}
	if g.donors[0] <= 0 || g.donors[N-1] <= 0 {
		return nil, fmt.Errorf("%w: contacts must be doped", ErrBadStructure)
	}
	tfFermi := func(m, nd float64) float64 {
		lo, hi := -1.0*Charge, 2.0*Charge
		for i := 0; i < 200; i++ {
			mid := 0.5 * (lo + hi)
			if n, _ := tfDensity(m, mid, kT); n < nd {
				lo = mid
			} else {
				hi = mid
			}
		}
		return 0.5 * (lo + hi)
	}
	mu := tfFermi(g.mass[0], g.donors[0])
	muR := tfFermi(g.mass[N-1], g.donors[N-1])
	// Quantum region: from the first to the last region with a band
	// offset (barriers and wells); outside it the electrons are in local
	// equilibrium with their own contact (Thomas–Fermi), which stands for
	// the scattering that fills the emitter's accumulation layer and its
	// notch states (a hybrid widely used for RTDs: e.g. Mains & Haddad,
	// J. Appl. Phys. 64, 5041, 1988; Fiig & Jauho, Appl. Phys. Lett. 59,
	// 2245, 1991).
	qa, qb := -1, -1
	for j := range g.offset {
		if g.offset[j] != 0 {
			if qa < 0 {
				qa = j
			}
			qb = j
		}
	}
	if qa < 0 {
		return nil, fmt.Errorf("%w: no barrier", ErrBadStructure)
	}
	if math.Abs(mu-muR) > 1e-6*Charge {
		return nil, fmt.Errorf("%w: contacts differ (μ %g, %g eV); use equal contacts", ErrBadStructure, mu/Charge, muR/Charge)
	}
	// φ: electrostatic potential [V], U = offset − eφ; φ(left) = 0,
	// φ(right) = V (Dirichlet one node outside each end).
	phi := make([]float64, N)
	if guess != nil && len(guess.Band) == N {
		for j := range phi {
			phi[j] = (g.offset[j] - guess.Band[j]) / Charge
		}
		// Rescale the old drop onto the new bias.
		if guess.Bias != 0 {
			for j := range phi {
				phi[j] += (V - guess.Bias) * g.z[j] / g.z[N-1]
			}
		}
	} else {
		for j := range phi {
			phi[j] = V * g.z[j] / g.z[N-1]
		}
	}
	U := make([]float64, N)
	n := make([]float64, N)
	r := &SPResult{Bias: V, Z: g.z, Fermi: mu}
	// Newton–Poisson for fixed quantum density, predictor–corrector form.
	A, B, C, R, dphi := make([]float64, N), make([]float64, N), make([]float64, N), make([]float64, N), make([]float64, N)
	a2 := g.a * g.a
	damp := 0.0
	lo, hi := qa, qb
	for it := 1; it <= maxIter; it++ {
		for j := range U {
			U[j] = g.offset[j] - Charge*phi[j]
		}
		if r.Current, lo, hi, err = dens(g, U, mu, mu-Charge*V, n, qa, qb); err != nil {
			return nil, err
		}
		nq := append([]float64(nil), n...)
		phi0 := append([]float64(nil), phi...)
		// Inner Newton on φ with n = nq·exp((φ − φ0)/V_T).
		VT := kT / Charge
		for inner := 0; inner < 50; inner++ {
			worst := 0.0
			for j := 0; j < N; j++ {
				var nj, dndphi float64
				if j >= lo && j <= hi {
					ex := math.Exp(math.Max(-50, math.Min(50, (phi[j]-phi0[j])/VT)))
					nj = nq[j] * ex
					dndphi = nj / VT
				} else {
					muj := mu
					if j > qb {
						muj = mu - Charge*V
					}
					n, dn := tfDensity(g.mass[j], muj-(g.offset[j]-Charge*phi[j]), kT)
					nj, dndphi = n, dn*Charge
				}
				left, right := 0.0, V
				if j > 0 {
					left = phi[j-1]
				}
				if j < N-1 {
					right = phi[j+1]
				}
				el := g.eps[0]
				if j > 0 {
					el = g.eh[j-1]
				}
				er := g.eps[N-1]
				if j < N-1 {
					er = g.eh[j]
				}
				// F = [er(φ+ − φ) − el(φ − φ−)]/a² + e(N_D − n) = 0
				R[j] = (er*(right-phi[j])-el*(phi[j]-left))/a2 + Charge*(g.donors[j]-nj)
				B[j] = -(er+el)/a2 - Charge*dndphi
				A[j], C[j] = el/a2, er/a2
				if j == 0 {
					A[j] = 0
				}
				if j == N-1 {
					C[j] = 0
				}
			}
			// Solve J·dφ = −R (tridiagonal).
			cp := make([]float64, N)
			dp := make([]float64, N)
			for j := 0; j < N; j++ {
				den := B[j]
				rhs := -R[j]
				if j > 0 {
					den -= A[j] * cp[j-1]
					rhs -= A[j] * dp[j-1]
				}
				cp[j] = C[j] / den
				dp[j] = rhs / den
			}
			dphi[N-1] = dp[N-1]
			for j := N - 2; j >= 0; j-- {
				dphi[j] = dp[j] - cp[j]*dphi[j+1]
			}
			for j := range phi {
				step := math.Max(-VT*5, math.Min(VT*5, dphi[j]))
				phi[j] += step
				worst = math.Max(worst, math.Abs(step))
			}
			if worst < 1e-3*tol {
				break
			}
		}
		change := 0.0
		for j := range phi {
			change = math.Max(change, math.Abs(phi[j]-phi0[j]))
		}
		_ = damp
		r.Iter = it
		if change < tol {
			for j := range U {
				U[j] = g.offset[j] - Charge*phi[j]
			}
			if r.Current, lo, hi, err = dens(g, U, mu, mu-Charge*V, n, qa, qb); err != nil {
				return nil, err
			}
			r.Band = append([]float64(nil), U...)
			r.Density = append([]float64(nil), n...)
			for j := range r.Density {
				if j < lo || j > hi {
					muj := mu
					if j > qb {
						muj = mu - Charge*V
					}
					r.Density[j], _ = tfDensity(g.mass[j], muj-U[j], kT)
				}
			}
			// Sheet density from the first to the last offset region.
			first, last := -1, -1
			for j := range g.offset {
				if g.offset[j] != 0 {
					if first < 0 {
						first = j
					}
					last = j
				}
			}
			if first >= 0 {
				for j := first; j <= last; j++ {
					r.WellCharge += n[j] * g.a
				}
			}
			return r, nil
		}
	}
	return r, fmt.Errorf("%w: %d iterations at %g V", ErrNoSelfConsistency, maxIter, V)
}

// IV solves the bias points in order, each started from the last.
func (d Device) IV(vs []float64) ([]*SPResult, error) {
	var out []*SPResult
	var prev *SPResult
	for _, v := range vs {
		r, err := d.Solve(v, prev)
		if err != nil {
			return out, err
		}
		out = append(out, r)
		prev = r
	}
	return out, nil
}
