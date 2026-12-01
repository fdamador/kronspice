// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package common

import "math"

// The cell's two voltage-dependent capacitances (the user's direction: if
// nonlinear components are needed, start with a varactor). Both are
// standard physics, and both are off unless Cell.Varactor is set, so every
// result can be shown linear and nonlinear side by side.
//
//  1. The electrode double layer (bare electrodes). Gouy–Chapman–Stern:
//     a compact (Helmholtz) layer of fixed capacitance C_H in series with a
//     diffuse layer whose charge density is
//     σ = √(8·ε·kT·n0)·sinh(e·φ_d/2kT) (Gouy 1910; Chapman 1913; Stern
//     1924; Bard & Faulkner §13.3). The diffuse layer's capacitance rises
//     as cosh(eφ/2kT), so C(V) climbs from a minimum at zero charge toward
//     C_H: a strong varactor at the volt scale.
//  2. The water's permittivity at high field (coated electrodes, where the
//     water is the dielectric in series with the paint). Dielectric
//     saturation, in the Langevin form of Booth (J. Chem. Phys. 19, 391,
//     1951): ε(E) = n² + (ε_s − n²)·3·L(βE)/(βE), L(x) = coth x − 1/x, with
//     n² = 1.78 (optical) and β = 2.5e-9 m/V declared so that ε falls to
//     half near 2e9 V/m, the scale molecular-dynamics studies of water find.
//     At the 1e6 V/m of Meyer's cells the change is ~4e-7: the water is a
//     linear dielectric there, and the curve says so quantitatively.

const (
	kTe25    = 0.025693 // kT/e at 25 °C [V]
	molarLam = 0.012    // declared molar conductivity of the dissolved salts [S·m²/mol] (NaCl 0.0126, CaCO3-type ~0.012)
	nOptical = 1.78     // n² of water at optical frequencies
	betaSat  = 2.5e-9   // Booth saturation coefficient [m/V] (declared)
	avogadro = 6.02214076e23
)

// IonicStrength is the dissolved-ion concentration [mol/m³] implied by
// the water's conductivity, σ/Λ (at least that of pure water's own
// H⁺ and OH⁻, 1e-4 mol/m³).
func (w Water) IonicStrength() float64 { return math.Max(w.Sigma/molarLam, 1e-4) }

// DebyeLength is the diffuse layer's thickness √(ε·kT/(2·e²·N_A·c)) [m]:
// 4.2 nm in tap water, ~1 µm in ultrapure water.
func (w Water) DebyeLength() float64 {
	const e = 1.602176634e-19
	return math.Sqrt(w.EpsR * Eps0 * kTe25 / (2 * e * avogadro * w.IonicStrength()))
}

// gcsPotential is the potential across one electrode's double layer for
// charge density s [C/m²]: compact layer s/C_H plus the diffuse layer
// inverted from Grahame's equation.
func (c Cell) gcsPotential(s float64) float64 {
	w := c.Water
	sigma0 := w.EpsR * Eps0 * 2 * kTe25 / w.DebyeLength() // √(8εkTn0) expressed with λ_D
	phi := 2 * kTe25 * math.Asinh(s/sigma0)
	return s/c.Iface.Cdl + phi
}

// DoubleLayerCurve is the two double layers in series as a nonlinear
// charge curve q(v): for a charge q on the cell, each electrode carries
// density q/A and the voltages add (one positive, one negative layer,
// both rising with |q|).
func (c Cell) DoubleLayerCurve() []float64 {
	ai, ao := c.Geom.Areas()
	f := c.bareFraction()
	ai, ao = ai*f, ao*f
	v := func(q float64) float64 { return c.gcsPotential(q/ai) + c.gcsPotential(q/ao) }
	// Sample q up to the charge that puts 5 V across the layers (far past
	// the electrolysis onset, which clamps them near 1.2–2 V).
	qmax := 1e-3 * ai
	for v(qmax) < 5 {
		qmax *= 2
	}
	var out []float64
	const n = 200
	for j := -n; j <= n; j++ {
		x := float64(j) / n
		q := qmax * x * math.Abs(x) // denser near zero
		out = append(out, v(q), q)
	}
	return out
}

// DoubleLayerSmallSignal is the series double-layer capacitance at zero
// charge with the diffuse layers included [F] (the varactor's minimum).
func (c Cell) DoubleLayerSmallSignal() float64 {
	cur := c.DoubleLayerCurve()
	k := (len(cur) / 4) * 2 // flat index of the (0, 0) point
	return (cur[k+3] - cur[k-1]) / (cur[k+2] - cur[k-2])
}

// SaturatedEps is the water's relative permittivity at field e [V/m].
func (w Water) SaturatedEps(e float64) float64 {
	x := betaSat * math.Abs(e)
	if x < 1e-4 {
		return w.EpsR - (w.EpsR-nOptical)*x*x/15 // L(x)/x → 1/3 − x²/45
	}
	l := 1/math.Tanh(x) - 1/x
	return nOptical + (w.EpsR-nOptical)*3*l/x
}

// waterChargeCurve is the water layer's charge q(v) with saturation, in the
// uniform-field approximation E = v/d across the layer of thickness d
// (exact for plates; for the coaxial cell's thin gap within (b−a)/a).
func (c Cell) waterChargeCurve() []float64 {
	g := c.waterG()
	d := c.Geom.Gap() - 2*c.coatT()
	if c.Coat != nil && c.Coat.OneSide {
		d = c.Geom.Gap() - c.coatT()
	}
	var out []float64
	vmax := 1e10 * d // fields up to 1e10 V/m
	const n = 300
	for j := -n; j <= n; j++ {
		x := float64(j) / n
		v := vmax * x * x * x
		e := v / d
		dfield := Eps0 * c.Water.SaturatedEps(e) * e
		out = append(out, v, g*d*dfield)
	}
	return out
}
