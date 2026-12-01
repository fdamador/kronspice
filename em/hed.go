// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package em

import (
	"math"

	"github.com/fdamador/kronspice/hyper/quat"
)

// Quaternionic electrodynamics, HYPOTHETICAL (CLAUDE.md §3f, register H3):
// S. Giardino, "Quaternionic Electrodynamics", arXiv:2010.07748, 2020
// (reference/2010.07748v1.pdf). Off by default; every result is labelled
// hypothetical and books its energy in its own ledger column. No experiment
// supports it, and the paper gives no mechanism by which a laboratory
// source creates β: β is a declared free parameter of each run, and an
// experiment yields either a fitted β or a bound on it.
//
// The vector potential is a quaternionic vector A = αi + βj (eq. 2), α a
// real and β a complex vector; component by component A_n = α_n i +
// Re β_n j + Im β_n k. Products of quaternionic vectors are ordered
// quaternion products, (X×Y)_n = ε_nlm X_l Y_m, which is eq. (4) in the
// symplectic form X = X0 + X1 j: X×Y = X0×Y0 − X1×Ȳ1 + (X0×Y1 + X1×Ȳ0) j
// (checked in hed_test.go, and A×A = β̄×β + 2iα×β j, eq. 3). Then
//
//	B = ∇×A + A×A                    (eq. 3)
//	E = −∇Φ − (1/c)∂A/∂t              (eq. 18)
//
// and the sources are whatever the field equations (9) then require
// (Gaussian units, as the paper):
//
//	4πρ = ∇·E      (4π/c)J = ∇×B − (1/c)∂E/∂t
//	4πρ_M = ∇·B    (4π/c)J_M = −∇×E − (1/c)∂B/∂t
//
// so ∇·B = ∇·(A×A) and J_M = −(1/4π)∂(A×A)/∂t: magnetic charge and current
// come from the self-interaction of A, and ∂ρ_M/∂t + ∇·J_M = 0 (eq. 17)
// holds identically. (The text layer of eqs. 14 and 16 prints the opposite
// sign, which belongs to the conjugated product; the definitions above
// follow eq. 9 directly.) The real energy theorem (eqs. 27–29), with the
// Euclidean product ⟨X, Y⟩ = Σ_n Sc(X̄_n Y_n) of quaternionic vectors, is
//
//	∂U/∂t + ∇·S = −(⟨E, J⟩ + ⟨B, J_M⟩),
//	U = (|E|² + |B|²)/8π,   S_n = (c/4π) ε_nlm ⟨E_l, B_m⟩,
//
// derived here from eq. 9 and checked numerically; with β = 0 everything
// reduces to Maxwell's equations.
//
// Units: Gaussian, as the paper. The self term A×A has the units of ∇×A
// only when A is measured in inverse length (the charge and ħ of the
// quantum covariant derivative of eq. 2 absorbed); a run states the scale
// it uses for β. Hypothetical results never enter the real ledger.

// QVec is a quaternionic vector: one quaternion per spatial component.
type QVec [3]quat.Q

// QCross is the ordered quaternionic cross product (X×Y)_n = ε_nlm X_l Y_m.
func QCross(x, y QVec) QVec {
	return QVec{
		x[1].Mul(y[2]).Sub(x[2].Mul(y[1])),
		x[2].Mul(y[0]).Sub(x[0].Mul(y[2])),
		x[0].Mul(y[1]).Sub(x[1].Mul(y[0])),
	}
}

// QInner is the real inner product ⟨X, Y⟩ = Σ_n Sc(X̄_n Y_n).
func QInner(x, y QVec) float64 { return x[0].Dot(y[0]) + x[1].Dot(y[1]) + x[2].Dot(y[2]) }

// HEDPotential is a declared quaternionic potential: α real, β complex,
// Φ real (any may be nil, meaning zero). Positions in cm, time in s.
type HEDPotential struct {
	Alpha func(x [3]float64, t float64) [3]float64
	Beta  func(x [3]float64, t float64) [3]complex128
	Phi   func(x [3]float64, t float64) float64
}

// A is the quaternionic vector potential at (x, t).
func (p HEDPotential) A(x [3]float64, t float64) QVec {
	var a QVec
	var al [3]float64
	var be [3]complex128
	if p.Alpha != nil {
		al = p.Alpha(x, t)
	}
	if p.Beta != nil {
		be = p.Beta(x, t)
	}
	for n := 0; n < 3; n++ {
		a[n] = quat.Q{X: al[n], Y: real(be[n]), Z: imag(be[n])}
	}
	return a
}

// hedC is the speed of light in cm/s (Gaussian units).
const hedC = SpeedOfLight * 100

// qfield is a quaternionic vector field of space and time.
type qfield func(x [3]float64, t float64) QVec

func shift(x [3]float64, a int, h float64) [3]float64 { x[a] += h; return x }

// qderiv is the central difference of f along axis a (0–2) or time (a = 3).
func qderiv(f qfield, x [3]float64, t float64, a int, h float64) QVec {
	var p, m QVec
	if a == 3 {
		dt := h / hedC
		p, m = f(x, t+dt), f(x, t-dt)
		h = dt
	} else {
		p, m = f(shift(x, a, h), t), f(shift(x, a, -h), t)
	}
	var d QVec
	for n := 0; n < 3; n++ {
		d[n] = p[n].Sub(m[n]).Scale(1 / (2 * h))
	}
	return d
}

func qcurl(f qfield, x [3]float64, t, h float64) QVec {
	d := [3]QVec{qderiv(f, x, t, 0, h), qderiv(f, x, t, 1, h), qderiv(f, x, t, 2, h)}
	return QVec{d[1][2].Sub(d[2][1]), d[2][0].Sub(d[0][2]), d[0][1].Sub(d[1][0])}
}

func qdiv(f qfield, x [3]float64, t, h float64) quat.Q {
	return qderiv(f, x, t, 0, h)[0].Add(qderiv(f, x, t, 1, h)[1]).Add(qderiv(f, x, t, 2, h)[2])
}

// HEDFields returns E and B at (x, t) by central differences of step h [cm]
// (time step h/c).
func HEDFields(p HEDPotential, x [3]float64, t, h float64) (E, B QVec) {
	af := qfield(p.A)
	B = qcurl(af, x, t, h)
	s := QCross(p.A(x, t), p.A(x, t))
	for n := 0; n < 3; n++ {
		B[n] = B[n].Add(s[n])
	}
	dA := qderiv(af, x, t, 3, h)
	for n := 0; n < 3; n++ {
		E[n] = dA[n].Scale(-1 / hedC)
	}
	if p.Phi != nil {
		for a := 0; a < 3; a++ {
			g := (p.Phi(shift(x, a, h), t) - p.Phi(shift(x, a, -h), t)) / (2 * h)
			E[a].W -= g
		}
	}
	return E, B
}

// HEDSources are the electric and magnetic charge and current the field
// equations (9) require of a potential (Gaussian: statC/cm³, statA/cm²).
type HEDSources struct {
	Rho, RhoM quat.Q
	J, JM     QVec
}

// HEDSourcesAt computes the sources at (x, t); h is the outer difference
// step and h/2 the inner one (fields by HEDFields).
func HEDSourcesAt(p HEDPotential, x [3]float64, t, h float64) HEDSources {
	hi := h / 2
	ef := func(y [3]float64, s float64) QVec { e, _ := HEDFields(p, y, s, hi); return e }
	bf := func(y [3]float64, s float64) QVec { _, b := HEDFields(p, y, s, hi); return b }
	var s HEDSources
	s.Rho = qdiv(ef, x, t, h).Scale(1 / (4 * math.Pi))
	s.RhoM = qdiv(bf, x, t, h).Scale(1 / (4 * math.Pi))
	cb, ce := qcurl(bf, x, t, h), qcurl(ef, x, t, h)
	de, db := qderiv(ef, x, t, 3, h), qderiv(bf, x, t, 3, h)
	for n := 0; n < 3; n++ {
		s.J[n] = cb[n].Sub(de[n].Scale(1 / hedC)).Scale(hedC / (4 * math.Pi))
		s.JM[n] = ce[n].Scale(-1).Sub(db[n].Scale(1 / hedC)).Scale(hedC / (4 * math.Pi))
	}
	return s
}

// HEDEnergy returns the energy density U [erg/cm³] and flux S [erg/(cm²·s)]
// of eq. (29) at (x, t).
func HEDEnergy(p HEDPotential, x [3]float64, t, h float64) (U float64, S [3]float64) {
	E, B := HEDFields(p, x, t, h)
	U = (QInner(E, E) + QInner(B, B)) / (8 * math.Pi)
	k := hedC / (4 * math.Pi)
	S[0] = k * (E[1].Dot(B[2]) - E[2].Dot(B[1]))
	S[1] = k * (E[2].Dot(B[0]) - E[0].Dot(B[2]))
	S[2] = k * (E[0].Dot(B[1]) - E[1].Dot(B[0]))
	return U, S
}
