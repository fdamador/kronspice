// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// The magnetopause of today's dipole in a typical wind is about 10 R_E, and
// the polar cap it opens is about 18° (observed: 15–20°).
func TestMagnetopauseAndCap(t *testing.T) {
	w := StandardWinds()[0]
	if r := w.Magnetopause(); math.Abs(r-10.47) > 0.02 {
		t.Errorf("R_mp = %.3f R_E, want 10.47", r)
	}
	if th := w.CapColatitude() * 180 / math.Pi; math.Abs(th-18.0) > 0.1 {
		t.Errorf("θc = %.2f°, want 18.0", th)
	}
	// R_mp ∝ (dipole)^(1/3)
	w2 := w
	w2.Dipole = 0.125
	if q := w2.Magnetopause() / w.Magnetopause(); math.Abs(q-0.5) > 1e-12 {
		t.Errorf("R_mp ratio %.15f, want 0.5", q)
	}
}

// Boyle et al. 1997 at 400 km/s, 5 nT due south: 16 + 58.5 kV; due north:
// the viscous 16 kV only.
func TestBoylePotential(t *testing.T) {
	w := StandardWinds()[1]
	if phi := w.Potential(); math.Abs(phi-16e3) > 1e-6 {
		t.Errorf("northward Φ = %g V, want 16 kV", phi)
	}
	w.Clock = math.Pi
	if phi := w.Potential(); math.Abs(phi-74.5e3) > 1e-6 {
		t.Errorf("southward Φ = %g V, want 74.5 kV", phi)
	}
}

// The circuit's Pedersen heat equals (π/2)Σ_PΦ²; the global V_I is
// unchanged by the wind; the half-cap currents are (V_I ∓ u)/R; the wind's
// inflow equals the heat it causes; the storms still supply V_I·I; the
// ledger closes.
//
// Tolerance: the shell conductances grow as e^(z/H) over 60 km / 2.08 km,
// about 12 decades, so the ladder's solve carries 1e-6–1e-5 relative
// round-off in V_I (the no-wind ladder alone differs by 5e-6 between the
// dense and sparse backends, and layer 2's circuit vs exact ladder is 9e-6).
// Checks on V_I-sized quantities use 2e-5; the Pedersen and wind books,
// which do not cancel against V_I, keep 1e-9. The wind's extra heat in the
// cap columns is a difference of two cap heats (≈ 10⁷ W each), so its
// checks are scaled by that heat.
const ladderTol = 2e-5

func TestSolarWindCircuit(t *testing.T) {
	a := StandardAtmosphere()
	for _, w := range StandardWinds() {
		s, err := a.SolveSolarWind(w)
		if err != nil {
			t.Fatal(err)
		}
		if r := math.Abs(s.Joule-s.JouleAn) / s.JouleAn; r > 1e-9 {
			t.Errorf("%s: Joule circuit %g vs analytic %g (rel %.1g)", w.Name, s.Joule, s.JouleAn, r)
		}
		if d := math.Abs(s.VI - s.VI0); d > ladderTol*s.VI0 {
			t.Errorf("%s: V_I moved by %g V", w.Name, d)
		}
		if d := math.Abs(s.JDawn - (1 - s.U/s.VI0)); d > ladderTol {
			t.Errorf("%s: dawn J ratio %.8f, want %.8f", w.Name, s.JDawn, 1-s.U/s.VI0)
		}
		if d := math.Abs(s.JDusk - (1 + s.U/s.VI0)); d > ladderTol {
			t.Errorf("%s: dusk J ratio %.8f, want %.8f", w.Name, s.JDusk, 1+s.U/s.VI0)
		}
		if d := math.Abs(s.FairExtra - s.FairExtraAn); d > ladderTol*s.FairCap0 {
			t.Errorf("%s: extra cap heat %g vs 2u²/R %g", w.Name, s.FairExtra, s.FairExtraAn)
		}
		if d := math.Abs(s.InWind - s.Joule - s.FairExtra); d > 1e-9*s.InWind+ladderTol*s.FairCap0 {
			t.Errorf("%s: wind inflow %g ≠ heat it causes %g", w.Name, s.InWind, s.Joule+s.FairExtra)
		}
		if r := math.Abs(s.InStorm-s.VI*a.GlobalCurrent()) / s.InStorm; r > 1e-9 {
			t.Errorf("%s: storms %g ≠ V_I·I %g", w.Name, s.InStorm, s.VI*a.GlobalCurrent())
		}
		if s.Ledger > 1e-9 {
			t.Errorf("%s: ledger residual %g", w.Name, s.Ledger)
		}
		if s.Joule > s.Kin {
			t.Errorf("%s: Joule heat %g above the wind's kinetic power %g", w.Name, s.Joule, s.Kin)
		}
	}
}
