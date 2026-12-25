// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Soft steel cores in the stacked machine with bucking feedback coils (user
// request, 2026-12-24: "smooth out the audio when the earth machine has soft
// steel at its core").
//
// Each main coil j (the coil of loop j, around the other disk) is wound on a
// soft steel core. Two effects of the steel are modelled, both standard:
//
//   - Saturation. The core's flux follows the magnetizing current m through
//     a saturating curve Φ(m) = Is·tanh(m/Is), slope 1 at m = 0, so a weak
//     field is the air-core machine's (the steel's permeability is folded
//     into the dimensionless units) and fields above about Is flatten.
//   - Eddy currents. The solid core is a shorted secondary of resistance Re
//     perfectly coupled to the core flux (the transformer T model): the coil
//     current splits into the magnetizing current m and the eddy current
//     e = I − m, and L_c·Φ′(m)·ṁ = Re·(I − m). The core flux lags the coil
//     current with time constant τe = L_c·Φ′(m)/Re.
//
// The coil's inductance splits into an air part L_a (leakage) and the core
// part L_c = L − L_a. Loop j:
//
//	L_a(İ_j + KM·İ_other) = −R·I_j − Re·(I_j − m_j) + M·ω_j·Φ(m_other) + KS-terms
//	C·ω̇_j = G_j − M·I_j·Φ(m_other) − KS-terms
//
// The KS and KM paths (stray flux of each coil through its own disk and into
// the other coil) are kept in air on the coil currents; with the bucking
// coils KS + K = 0, and at the 4 r_o gap KM = 0.012. The disk's speed EMF
// M·ω·Φ and torque M·I·Φ are the same speed-voltage pair, so they do no net
// work. Ledger: drive work = R·I² + Re·e² heat + Δ(½L_a·I·I + L_c·W(m) +
// ½C·ω²), W(m) = ∫ m dΦ = Is·(m·tanh(m/Is) − Is·ln cosh(m/Is)).
//
// Declared, not measured: Is, Re (through τe0 = L_c/Re, the eddy time at
// zero field) and L_a. Limit: Is → ∞, Re → ∞ is the air-core machine
// (TestSteelAirLimit). No kronspice circuit twin: the speed EMF needs Φ(m)
// as the coupling current, which the machine element (G·i, linear in its
// winding current) cannot carry.
package main

import (
	"math"
)

// Steel is the core model added to a Params.
type Steel struct {
	Is   float64 // saturation flux (units of the air-core flux at I = 1)
	Tau0 float64 // eddy time constant at zero field, L_c/Re
	La   float64 // air (leakage) part of L, as a fraction of L
}

// SteelDefault: saturation at about 1.6× the steady loop current (I ≈ 1.27),
// eddy time a tenth of the dynamo's 4.2 oscillation period, 20 % leakage.
var SteelDefault = Steel{Is: 2, Tau0: 0.4, La: 0.2}

func (s Steel) phi(m float64) float64 { return s.Is * math.Tanh(m/s.Is) }
func (s Steel) dphi(m float64) float64 {
	c := math.Cosh(m / s.Is)
	return 1 / (c * c)
}

// w is the core energy per unit L_c, ∫0^m x·Φ′(x) dx.
func (s Steel) w(m float64) float64 {
	x := m / s.Is
	return s.Is * (m*math.Tanh(x) - s.Is*logCosh(x))
}

func logCosh(x float64) float64 {
	a := math.Abs(x)
	return a + math.Log1p(math.Exp(-2*a)) - math.Ln2
}

// SteelTrace is a run with the core state and the ledger.
type SteelTrace struct {
	T, I1, I2, W1, W2, M1, M2 []float64
	Drive, HeatR, HeatEddy    float64 // integrated [model energy units]
	Stored0, Stored1          float64 // stored energy at start and end
}

func (p Params) steelRHS(st Steel, s [6]float64) [6]float64 {
	i1, i2, w1, w2, m1, m2 := s[0], s[1], s[2], s[3], s[4], s[5]
	ks, km := p.K+p.KS, p.KM
	la, lc := st.La*p.L, (1-st.La)*p.L
	re := lc / st.Tau0
	f1, f2 := st.phi(m1), st.phi(m2)
	e1 := -p.R*i1 - re*(i1-m1) + p.M*w1*f2 + ks*p.M*w1*i1
	e2 := -p.R*i2 - re*(i2-m2) + p.M*w2*f1 + ks*p.M*w2*i2
	d := la * (1 - km*km)
	return [6]float64{
		(e1 - km*e2) / d,
		(e2 - km*e1) / d,
		(p.G1 - p.M*i1*f2 - ks*p.M*i1*i1) / p.shaftC(),
		(p.G2 - p.M*i2*f1 - ks*p.M*i2*i2) / p.shaftC(),
		re * (i1 - m1) / (lc * st.dphi(m1)),
		re * (i2 - m2) / (lc * st.dphi(m2)),
	}
}

func (p Params) steelStored(st Steel, s [6]float64) float64 {
	la, lc := st.La*p.L, (1-st.La)*p.L
	return 0.5*la*(s[0]*s[0]+2*p.KM*s[0]*s[1]+s[1]*s[1]) + lc*(st.w(s[4])+st.w(s[5])) +
		0.5*p.shaftC()*(s[2]*s[2]+s[3]*s[3])
}

// RunSteel integrates the machine with steel cores by RK4 (sub substeps per
// sample of dt), starting with the core magnetized by the initial currents
// (m = I), and books the ledger by Simpson's rule on each substep.
func (p Params) RunSteel(st Steel, tEnd, dt float64, sub int) SteelTrace {
	s := [6]float64{p.I1, p.I2, p.W1, p.W2, p.I1, p.I2}
	h := dt / float64(sub)
	la, lc := st.La*p.L, (1-st.La)*p.L
	_ = la
	re := lc / st.Tau0
	rates := func(s [6]float64) (drive, hr, he float64) {
		drive = p.G1*s[2] + p.G2*s[3]
		hr = p.R * (s[0]*s[0] + s[1]*s[1])
		he = re * ((s[0]-s[4])*(s[0]-s[4]) + (s[1]-s[5])*(s[1]-s[5]))
		return
	}
	var tr SteelTrace
	tr.Stored0 = p.steelStored(st, s)
	n := int(math.Round(tEnd / dt))
	rec := func(t float64) {
		tr.T = append(tr.T, t)
		tr.I1, tr.I2 = append(tr.I1, s[0]), append(tr.I2, s[1])
		tr.W1, tr.W2 = append(tr.W1, s[2]), append(tr.W2, s[3])
		tr.M1, tr.M2 = append(tr.M1, s[4]), append(tr.M2, s[5])
	}
	rec(0)
	f := func(s [6]float64) [6]float64 { return p.steelRHS(st, s) }
	add := func(a [6]float64, k [6]float64, c float64) [6]float64 {
		for j := range a {
			a[j] += c * k[j]
		}
		return a
	}
	for k := 1; k <= n; k++ {
		for j := 0; j < sub; j++ {
			k1 := f(s)
			mid := add(s, k1, h/2)
			k2 := f(mid)
			k3 := f(add(s, k2, h/2))
			k4 := f(add(s, k3, h))
			next := s
			for q := range next {
				next[q] += h / 6 * (k1[q] + 2*k2[q] + 2*k3[q] + k4[q])
			}
			d0, r0, e0 := rates(s)
			d1, r1, e1 := rates(add(s, k2, h/2))
			d2, r2, e2 := rates(next)
			tr.Drive += h / 6 * (d0 + 4*d1 + d2)
			tr.HeatR += h / 6 * (r0 + 4*r1 + r2)
			tr.HeatEddy += h / 6 * (e0 + 4*e1 + e2)
			s = next
		}
		rec(float64(k) * dt)
	}
	tr.Stored1 = p.steelStored(st, s)
	return tr
}
