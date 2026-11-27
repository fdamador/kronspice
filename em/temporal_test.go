// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package em

import (
	"math"
	"testing"
)

// TestTemporalMaxwellLimit: a potential with T = 0 (here a plane wave in
// Jack's gauge c·div A = (1/c)∂φ/∂t, which holds trivially for transverse A
// and φ = 0) gives Maxwell's sources: none, and no charge defect.
func TestTemporalMaxwellLimit(t *testing.T) {
	k := 2 * math.Pi / 0.5
	w := k * SpeedOfLight
	p := TemporalPotential{A: func(x [3]float64, t float64) [3]float64 {
		return [3]float64{1e-6 * math.Sin(k*x[2]-w*t), 0, 0}
	}}
	x, t0, h := [3]float64{0.1, 0.2, 0.13}, 1e-10, 1e-4
	if T := TemporalField(p, x, t0, h); math.Abs(T) > 1e-12 {
		t.Errorf("T = %g", T)
	}
	s := TemporalSourcesAt(p, x, t0, h)
	E, _ := TemporalFields(p, x, t0, h)
	jscale := math.Abs(E[0]) / (Mu0 * SpeedOfLight * 0.5)
	if math.Abs(s.Rho) > 1e-12 || math.Hypot(s.J[0], math.Hypot(s.J[1], s.J[2])) > 1e-5*jscale {
		t.Errorf("free wave has sources ρ %g, J %v (scale %g)", s.Rho, s.J, jscale)
	}
	if d := TemporalChargeDefect(p, x, t0, h); math.Abs(d) > 1e-6*jscale/0.5 {
		t.Errorf("charge defect %g", d)
	}
}

// tempPotential is a smooth potential with T ≠ 0 and ∇²T + T_tt/c² ≠ 0.
func tempPotential() TemporalPotential {
	w := 2 * math.Pi * 2e8
	return TemporalPotential{
		Phi: func(x [3]float64, t float64) float64 { return 3 * x[0] * x[1] * math.Cos(w*t) },
		A: func(x [3]float64, t float64) [3]float64 {
			return [3]float64{2e-8 * x[0] * x[0] * math.Sin(w*t), 1e-8 * x[1] * x[2], 1e-8 * math.Sin(3*x[2]) * x[0]}
		},
	}
}

// TestTemporalChargeDefect: ∂ρ/∂t + div J from the sources equals the
// closed form −(∇²T + T_tt/c²)/(μ₀c), and is not zero.
func TestTemporalChargeDefect(t *testing.T) {
	p := tempPotential()
	x, t0, h := [3]float64{0.3, -0.2, 0.4}, 0.7e-9, 2e-3
	dt := h / SpeedOfLight
	drho := (TemporalSourcesAt(p, x, t0+dt, h).Rho - TemporalSourcesAt(p, x, t0-dt, h).Rho) / (2 * dt)
	divJ := 0.0
	for a := 0; a < 3; a++ {
		divJ += (TemporalSourcesAt(p, shift(x, a, h), t0, h).J[a] - TemporalSourcesAt(p, shift(x, a, -h), t0, h).J[a]) / (2 * h)
	}
	want := TemporalChargeDefect(p, x, t0, h)
	if want == 0 || math.Abs(drho+divJ-want) > 1e-3*math.Abs(want) {
		t.Errorf("∂ρ/∂t + div J = %g, closed form %g", drho+divJ, want)
	}
	t.Logf("HYPOTHETICAL: charge created at %.4g A/m³ (closed form %.4g); T = %.4g V/m", drho+divJ, want, TemporalField(p, x, t0, h))
}

// TestTemporalEnergyTheorem: the derived theorem closes, with the T-energy
// negative.
func TestTemporalEnergyTheorem(t *testing.T) {
	p := tempPotential()
	x, t0, h := [3]float64{0.3, -0.2, 0.4}, 0.7e-9, 2e-3
	dt := h / SpeedOfLight
	u1, _ := TemporalEnergy(p, x, t0+dt, h/2)
	u0, _ := TemporalEnergy(p, x, t0-dt, h/2)
	du := (u1 - u0) / (2 * dt)
	divP := 0.0
	for a := 0; a < 3; a++ {
		_, pp := TemporalEnergy(p, shift(x, a, h), t0, h/2)
		_, pm := TemporalEnergy(p, shift(x, a, -h), t0, h/2)
		divP += (pp[a] - pm[a]) / (2 * h)
	}
	E, _ := TemporalFields(p, x, t0, h/2)
	s := TemporalSourcesAt(p, x, t0, h)
	rhs := -(s.J[0]*E[0] + s.J[1]*E[1] + s.J[2]*E[2]) + SpeedOfLight*s.Rho*s.T
	scale := math.Abs(du) + math.Abs(divP) + math.Abs(rhs)
	if r := math.Abs(du+divP-rhs) / scale; r > 1e-4 {
		t.Errorf("∂u/∂t %g + div P %g ≠ −J·E + cρT %g (rel %.2g)", du, divP, rhs, r)
	}
	t.Logf("HYPOTHETICAL: energy theorem with −½ε₀T² closes to %.2g; T-energy density %.4g J/m³", math.Abs(du+divP-rhs)/scale, -0.5*Eps0*s.T*s.T)
}

// TestTemporalThomson: the coupling slope inverts Jack's eq. 37, the heat
// is Joule plus Thomson, and the 1-D EMF scales as L²·dK/dt.
func TestTemporalThomson(t *testing.T) {
	sigma, hT := 3.5e7, -1.5e-6 // illustrative inputs, not cited material data
	s := TemporalThomsonSlope(sigma, hT)
	if back := -s / (sigma * Mu0 * SpeedOfLight); math.Abs(back/hT-1) > 1e-15 {
		t.Errorf("h_T back %g", back)
	}
	J, g := [3]float64{1e6, 0, 0}, [3]float64{100, 0, 0}
	if q := ThomsonHeat(J, g, sigma, hT); math.Abs(q-(1e12/sigma+1.5e-6*1e8)) > 1e-9 {
		t.Errorf("heat %g", q)
	}
	if r := TemporalEMF1D(s, 10, 0.02) / TemporalEMF1D(s, 10, 0.01); math.Abs(r-4) > 1e-12 {
		t.Errorf("EMF ratio %g", r)
	}
	t.Logf("HYPOTHETICAL, illustrative inputs: σ %.3g S/m, h_T %.3g V/K → dT/dK %.4g V/(m·K); 1 cm at 10 K/s: EMF %.3g V (standard 0)",
		sigma, hT, s, TemporalEMF1D(s, 10, 0.01))
}
