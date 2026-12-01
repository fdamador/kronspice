// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package common

import (
	"fmt"
	"math"
)

// Cavitation in the cell (the user's question: is there a drive frequency
// at which high voltage makes the water cavitate?). Three mechanisms are
// computed, all standard:
//
//  1. Electrostriction. A dielectric liquid in a field E feels the
//     Helmholtz pressure p = ½ε0·E²·ρ(∂εr/∂ρ) (Landau & Lifshitz, ECM
//     §15; Jones 1995 ch. 1). For water ρ∂εr/∂ρ is declared 1.5·εr ≈ 118
//     (the value Shneider & Pekker, J. Appl. Phys. 114, 214906, 2013, use
//     for water); the Clausius–Mossotti form (εr−1)(εr+2)/3 ≈ 2070 is the
//     upper bound and is printed beside it. Shneider & Pekker find that
//     cavitation by this pressure needs a negative pressure near −30 MPa,
//     which takes non-uniform fields of order 1e8–1e9 V/m switched in
//     nanoseconds.
//  2. The cell's acoustic modes: the radial gap, the azimuthal ring and the
//     length of the tube, at the water's sound speed.
//  3. Bubbles. Electrolysis makes gas bubbles; a bubble of radius R0 rings
//     at Minnaert's frequency (Phil. Mag. 16, 235, 1933) and is driven by
//     the electrostrictive pressure; its motion is integrated with the
//     Rayleigh–Plesset equation (viscosity and surface tension included),
//     and inertial cavitation is counted by Flynn's criterion R_max ≥ 2R0.

const (
	RhoWater     = 997.0   // water density [kg/m³] (25 °C)
	SoundWater   = 1497.0  // sound speed [m/s]
	ViscWater    = 0.89e-3 // viscosity [Pa·s]
	TensionWater = 0.072   // surface tension [N/m]
	BulkWater    = 2.2e9   // bulk modulus [Pa]
	P0           = 101325  // ambient pressure [Pa]
	GammaGas     = 1.4     // adiabatic index of H2 / O2
	// Electrostriction coefficient ρ∂εr/∂ρ, declared (see above).
	EstrictFactor     = 1.5
	CavitationTension = 30e6 // Shneider & Pekker's negative-pressure threshold [Pa]
)

// Electrostriction is the Helmholtz pressure at field e [V/m] with the
// declared coefficient and with the Clausius–Mossotti upper bound.
func Electrostriction(w Water, e float64) (declared, upper float64) {
	half := 0.5 * Eps0 * e * e
	return half * EstrictFactor * w.EpsR, half * (w.EpsR - 1) * (w.EpsR + 2) / 3
}

// AcousticMode is one natural frequency of the water in the cell.
type AcousticMode struct {
	Name string
	Hz   float64
}

// AcousticModes are the first radial, azimuthal and axial modes of the
// Example I annulus (rigid walls radially and round the ring; the tube
// open at both ends along its length).
func AcousticModes(g Coaxial) []AcousticMode {
	gap := g.B - g.A
	ring := math.Pi * (g.A + g.B) // mean circumference
	return []AcousticMode{
		{"axial, open tube, n = 1 (c/2L)", SoundWater / (2 * g.L)},
		{"axial, n = 2", SoundWater / g.L},
		{"azimuthal ring, n = 1 (c/πd_mean)", SoundWater / ring},
		{"radial across the gap, n = 1 (c/2gap)", SoundWater / (2 * gap)},
	}
}

// Minnaert is the natural frequency of a gas bubble of radius r [Hz],
// with surface tension.
func Minnaert(r float64) float64 {
	pin := P0 + 2*TensionWater/r
	return math.Sqrt(3*GammaGas*pin-2*TensionWater/r) / (2 * math.Pi * r * math.Sqrt(RhoWater))
}

// MinnaertRadius is the bubble radius that rings at f [m] (bisection).
func MinnaertRadius(f float64) float64 {
	lo, hi := 1e-7, 1e-1
	for i := 0; i < 200; i++ {
		m := math.Sqrt(lo * hi)
		if Minnaert(m) > f {
			lo = m
		} else {
			hi = m
		}
	}
	return math.Sqrt(lo * hi)
}

// Bubble is one Rayleigh–Plesset run.
type Bubble struct {
	R0   float64               // equilibrium radius [m]
	Pext func(float64) float64 // pressure added to P0 far from the bubble [Pa]
	T    float64               // run length [s]
}

// BubbleResult is what the run gives.
type BubbleResult struct {
	RmaxRatio, RminRatio float64
	Inertial             bool    // Flynn: R_max ≥ 2 R0
	CollapseJ            float64 // potential energy of the largest cavity, (4π/3)(R_max³ − R0³)·P0 [J]
	WorkJ                float64 // work the far-field pressure did on the bubble over the run [J]
}

// Run integrates R̈R + 3/2·Ṙ² = (p_gas − p∞ − 4μṘ/R − 2σ/R)/ρ (Rayleigh
// 1917; Plesset 1949) with RK4, polytropic gas, and books the work done
// on the bubble by the drive, ∫ −p∞·dV of the excess pressure.
func (b Bubble) Run() (BubbleResult, error) {
	var r BubbleResult
	if b.R0 <= 0 || b.T <= 0 {
		return r, fmt.Errorf("bubble: R0 and T must be positive")
	}
	pg0 := P0 + 2*TensionWater/b.R0
	acc := func(t, R, V float64) float64 {
		pg := pg0 * math.Pow(b.R0/R, 3*GammaGas)
		pl := pg - 4*ViscWater*V/R - 2*TensionWater/R
		return ((pl-(P0+b.Pext(t)))/RhoWater - 1.5*V*V) / R
	}
	// RK4 with the step limited to a 0.2 % change of R (and to 1/400 of
	// the bubble's period), so a violent collapse is resolved.
	dtMax := 1 / Minnaert(b.R0) / 400
	R, V, t := b.R0, 0.0, 0.0
	rmax, rmin := R, R
	for steps := 0; t < b.T; steps++ {
		if steps > 50_000_000 {
			return r, fmt.Errorf("bubble: step limit at t = %g s", t)
		}
		dt := math.Min(dtMax, b.T-t)
		if V != 0 {
			dt = math.Min(dt, 2e-3*R/math.Abs(V))
		}
		if a := math.Abs(acc(t, R, V)); a > 0 {
			dt = math.Min(dt, math.Sqrt(4e-3*R/a))
		}
		k1r, k1v := V, acc(t, R, V)
		k2r, k2v := V+0.5*dt*k1v, acc(t+0.5*dt, R+0.5*dt*k1r, V+0.5*dt*k1v)
		k3r, k3v := V+0.5*dt*k2v, acc(t+0.5*dt, R+0.5*dt*k2r, V+0.5*dt*k2v)
		k4r, k4v := V+dt*k3v, acc(t+dt, R+dt*k3r, V+dt*k3v)
		dR := dt / 6 * (k1r + 2*k2r + 2*k3r + k4r)
		pm := b.Pext(t + 0.5*dt)
		Rm := R + 0.5*dR
		r.WorkJ += -pm * 4 * math.Pi * Rm * Rm * dR
		R += dR
		V += dt / 6 * (k1v + 2*k2v + 2*k3v + k4v)
		t += dt
		if R <= 0 || math.IsNaN(R) {
			return r, fmt.Errorf("bubble: radius left the physical range at t = %g s", t)
		}
		rmax, rmin = math.Max(rmax, R), math.Min(rmin, R)
	}
	r.RmaxRatio, r.RminRatio = rmax/b.R0, rmin/b.R0
	r.Inertial = r.RmaxRatio >= 2
	r.CollapseJ = 4 * math.Pi / 3 * (rmax*rmax*rmax - b.R0*b.R0*b.R0) * P0
	return r, nil
}

// PulsePressure is the electrostrictive pressure of a square field train:
// p_es while the field is on (duty d), 0 while it is off.
func PulsePressure(pes, f, d float64) func(float64) float64 {
	return func(t float64) float64 {
		x := t*f - math.Floor(t*f)
		if x < d {
			return pes
		}
		return 0
	}
}

// ElasticEnergy is the energy stored in the water's compression by
// pressure p over the water volume vol, p²·vol/(2K) [J]: the most the
// field can hand to sound per charging.
func ElasticEnergy(p, vol float64) float64 { return p * p * vol / (2 * BulkWater) }

// WaterVolume is the Example I annulus volume [m³].
func WaterVolume(g Coaxial) float64 { return math.Pi * (g.B*g.B - g.A*g.A) * g.L }
