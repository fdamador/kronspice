// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

// Q5: tunnelling devices.
//
// A one-dimensional layered structure (barriers and wells, each with its
// band-edge energy and effective mass) between an emitter and a collector
// lead. The transmission T(E) comes from transfer matrices with the
// BenDaniel–Duke matching conditions, ψ and ψ′/m* continuous (BenDaniel &
// Duke, Phys. Rev. 152, 683, 1966); the bias drops linearly across the
// layers, which are sliced into steps. The current density is Tsu & Esaki's
// (Appl. Phys. Lett. 22, 562, 1973, eq. 3):
//
//	J = (e m* kT / 2π²ħ³) ∫ T(E, V) ln[(1 + e^((μ−E)/kT)) / (1 + e^((μ−E−eV)/kT))] dE,
//
// with spin, E from the emitter band edge and μ its Fermi level. The
// resulting I(V) becomes a kronspice N-type element (Builder.NonlinearVC),
// whose negative-slope region is the familiar tunnel-diode oscillator.

import (
	"errors"
	"fmt"
	"math"
	"math/cmplx"
)

// ElectronMass is m_e [kg] (CODATA 2018).
const ElectronMass = 9.1093837015e-31

// ErrBadStructure reports an unusable layer stack or bias.
var ErrBadStructure = errors.New("quantum: bad tunnelling structure")

// Layer is one slab of the active region.
type Layer struct {
	Width     float64 // [m]
	Potential float64 // conduction-band edge relative to the emitter's [J]
	Mass      float64 // effective mass [kg]
}

// Structure is emitter lead | Layers | collector lead.
type Structure struct {
	Layers   []Layer
	LeadMass float64 // effective mass in both leads [kg]
	// Fermi is the emitter's (and, unbiased, the collector's) Fermi level
	// above its band edge [J]; Temperature [K] of both leads.
	Fermi, Temperature float64
	// Slices per layer for the linear bias drop (default 40). Unbiased
	// layers are exact with one slice.
	Slices int
}

func (s Structure) check() error {
	if !(s.LeadMass > 0) || s.Temperature < 0 || s.Fermi < 0 {
		return fmt.Errorf("%w: lead mass, Fermi level or temperature", ErrBadStructure)
	}
	for i, l := range s.Layers {
		if !(l.Width > 0) || !(l.Mass > 0) || math.IsNaN(l.Potential) {
			return fmt.Errorf("%w: layer %d", ErrBadStructure, i)
		}
	}
	return nil
}

// Transmission is T(E) at bias V [V] (collector band edge at −eV), for
// electron energy E [J] above the emitter band edge.
func (s Structure) Transmission(E, V float64) (float64, error) {
	if err := s.check(); err != nil {
		return 0, err
	}
	if !(E > 0) {
		return 0, nil
	}
	ns := s.Slices
	if ns <= 0 {
		ns = 40
	}
	if V == 0 {
		ns = 1
	}
	W := 0.0
	for _, l := range s.Layers {
		W += l.Width
	}
	kOf := func(m, U float64) complex128 {
		return cmplx.Sqrt(complex(2*m*(E-U), 0)) / complex(HBar, 0)
	}
	k0 := kOf(s.LeadMass, 0)
	kN := kOf(s.LeadMass, -Charge*V)
	if real(kN) <= 0 {
		return 0, nil
	}
	// Amplitudes (A, B) of A e^(ikx) + B e^(−ikx), x local to the region's
	// left edge. M maps the emitter's (A, B) at the first interface to the
	// current region's.
	M := [2][2]complex128{{1, 0}, {0, 1}}
	kPrev, mPrev := k0, s.LeadMass
	step := func(k complex128, m, d float64) {
		// Interface: ψ and ψ′/m continuous. With r = (k_prev/m_prev)/(k/m),
		// A = ½[(1+r)A' + (1−r)B'], B = ½[(1−r)A' + (1+r)B'].
		var r complex128
		if k == 0 {
			k = complex(0, 1e-30) // E exactly at a band edge: limit is smooth
		}
		r = (kPrev / complex(mPrev, 0)) / (k / complex(m, 0))
		I := [2][2]complex128{{(1 + r) / 2, (1 - r) / 2}, {(1 - r) / 2, (1 + r) / 2}}
		M = mul2(I, M)
		if d > 0 {
			ph := cmplx.Exp(complex(0, 1) * k * complex(d, 0))
			P := [2][2]complex128{{ph, 0}, {0, 1 / ph}}
			M = mul2(P, M)
		}
		kPrev, mPrev = k, m
	}
	x := 0.0
	for _, l := range s.Layers {
		h := l.Width / float64(ns)
		for j := 0; j < ns; j++ {
			xm := x + (float64(j)+0.5)*h
			U := l.Potential
			if W > 0 {
				U -= Charge * V * xm / W
			}
			step(kOf(l.Mass, U), l.Mass, h)
		}
		x += l.Width
	}
	step(kN, s.LeadMass, 0)
	// Collector: no incoming wave, B_N = 0 ⇒ B₀ = −M₂₁/M₂₂, A_N = det M / M₂₂.
	det := M[0][0]*M[1][1] - M[0][1]*M[1][0]
	AN := det / M[1][1]
	T := real(kN) / real(k0) * sq(cmplx.Abs(AN))
	if math.IsNaN(T) || math.IsInf(T, 0) {
		return 0, fmt.Errorf("%w: transfer matrix overflow (barrier too thick for E = %g J)", ErrBadStructure, E)
	}
	return T, nil
}

func mul2(a, b [2][2]complex128) [2][2]complex128 {
	return [2][2]complex128{
		{a[0][0]*b[0][0] + a[0][1]*b[1][0], a[0][0]*b[0][1] + a[0][1]*b[1][1]},
		{a[1][0]*b[0][0] + a[1][1]*b[1][0], a[1][0]*b[0][1] + a[1][1]*b[1][1]},
	}
}

// supply is Tsu–Esaki's supply function kT·ln[(1 + e^((μ−E)/kT)) /
// (1 + e^((μ−E−eV)/kT))], its T = 0 limit max(0, μ−E) − max(0, μ−E−eV).
func (s Structure) supply(E, V float64) float64 {
	kT := Boltzmann * s.Temperature
	soft := func(x float64) float64 {
		if kT == 0 {
			return math.Max(0, x)
		}
		if x > 0 {
			return x + kT*math.Log1p(math.Exp(-x/kT))
		}
		return kT * math.Log1p(math.Exp(x/kT))
	}
	return soft(s.Fermi-E) - soft(s.Fermi-E-Charge*V)
}

// CurrentDensity is J(V) [A/m²] from emitter to collector.
func (s Structure) CurrentDensity(V float64) (float64, error) {
	if err := s.check(); err != nil {
		return 0, err
	}
	kT := Boltzmann * s.Temperature
	top := s.Fermi + 40*kT
	if V < 0 {
		return 0, fmt.Errorf("%w: reverse bias: swap the structure", ErrBadStructure)
	}
	if top <= 0 {
		return 0, nil
	}
	var ferr error
	f := func(E float64) float64 {
		T, err := s.Transmission(E, V)
		if err != nil && ferr == nil {
			ferr = err
		}
		return T * s.supply(E, V)
	}
	// Adaptive Simpson, started on a grid fine enough to see resonances
	// narrower than the span / 400.
	tol := 1e-10 * top * top
	sum := 0.0
	const n0 = 400
	h := top / n0
	for i := 0; i < n0; i++ {
		a, b := float64(i)*h, float64(i+1)*h
		fa, fm, fb := f(a), f((a+b)/2), f(b)
		sum += simpson(f, a, b, fa, fm, fb, (b-a)/6*(fa+4*fm+fb), tol/n0, 40)
	}
	if ferr != nil {
		return 0, ferr
	}
	return Charge * s.LeadMass / (2 * math.Pi * math.Pi * HBar * HBar * HBar) * sum, nil
}

func simpson(f func(float64) float64, a, b, fa, fm, fb, whole, tol float64, depth int) float64 {
	m := (a + b) / 2
	lm, rm := f((a+m)/2), f((m+b)/2)
	left := (m - a) / 6 * (fa + 4*lm + fm)
	right := (b - m) / 6 * (fm + 4*rm + fb)
	if depth <= 0 || math.Abs(left+right-whole) <= 15*tol {
		return left + right + (left+right-whole)/15
	}
	return simpson(f, a, m, fa, lm, fm, left, tol/2, depth-1) + simpson(f, m, b, fm, rm, fb, right, tol/2, depth-1)
}

// Curve returns the I(V) of a device of the given area [m²] at the biases
// vs (ascending, ≥ 0), as kronspice's v1, i1, v2, i2, … for
// Builder.NonlinearVC. A point at V = 0 (I = 0) is added if absent, and
// the curve is extended antisymmetrically to −V (a symmetric structure).
func (s Structure) Curve(area float64, vs []float64) ([]float64, error) {
	if !(area > 0) || len(vs) == 0 {
		return nil, fmt.Errorf("%w: area or biases", ErrBadStructure)
	}
	pos := append([]float64(nil), vs...)
	if pos[0] != 0 {
		pos = append([]float64{0}, pos...)
	}
	is := make([]float64, len(pos))
	for k, v := range pos {
		if k > 0 && !(v > pos[k-1]) {
			return nil, fmt.Errorf("%w: biases must ascend from 0", ErrBadStructure)
		}
		j, err := s.CurrentDensity(v)
		if err != nil {
			return nil, err
		}
		is[k] = j * area
	}
	var out []float64
	for k := len(pos) - 1; k > 0; k-- {
		out = append(out, -pos[k], -is[k])
	}
	for k := range pos {
		out = append(out, pos[k], is[k])
	}
	return out, nil
}

// ShotNoise is the one-sided current noise density S_I [A²/Hz] of a
// conductor of conductance G [S] with energy-independent transmission and
// Fano factor F (1 for an opaque tunnel barrier) at bias V and temperature
// T: S_I = 4kTG(1 − F) + 2eFGV·coth(eV/2kT) (Blanter & Büttiker, Phys.
// Rep. 336, 1, 2000, eq. 61 summed over channels). It is Johnson's 4kTG at
// V = 0 and Schottky's 2eF|I| at T = 0.
func ShotNoise(G, V, T, F float64) float64 {
	if T <= 0 {
		return 2 * Charge * F * G * math.Abs(V)
	}
	kT := Boltzmann * T
	x := Charge * V / (2 * kT)
	xc := 1.0 // x·coth x
	if math.Abs(x) > 1e-6 {
		xc = x / math.Tanh(x)
	} else {
		xc = 1 + x*x/3
	}
	return 4*kT*G*(1-F) + 4*kT*F*G*xc
}
