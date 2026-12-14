// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

import (
	"math"
	"testing"
)

// Measured GaAs/AlAs RTDs: E. Wolak, E. Özbay, B. G. Park, S. K. Diamond,
// D. M. Bloom, J. S. Harris, "The design of GaAs/AlAs resonant tunneling
// diodes with peak current densities over 2×10⁵ A cm⁻²", J. Appl. Phys. 69,
// 3345 (1991). Three wafers, AlAs barriers b and a GaAs well w, 100 Å
// undoped spacers each side, cathode doped ≈ 10¹⁸ cm⁻³ next to the spacer:
// (i) w 45 Å b 17 Å, (ii) w 51 Å b 14 Å, (iii) w 45 Å b 14 Å. Measured
// room-temperature peak current densities (text averages) 1.4, 2.5 and
// 2.0 × 10⁵ A/cm²; wafer (iii) 2.2 × 10⁵ at 77 K; best peak-to-valley
// ratios at 77 K 3.3, 3.1, 3.0. The paper's measured peak voltages include
// series resistance and are not compared.
//
// Model: Γ-band AlAs barrier 1.0 eV, m* 0.15 m₀ in AlAs and 0.067 m₀ in
// GaAs, emitter Fermi level 54 meV (n = 10¹⁸ cm⁻³ at T = 0), coherent
// Tsu–Esaki current with a linear drop over spacers, barriers and well.
// Standard expectation for this model: it over-estimates the peak by up to
// a few times (no scattering, no charge build-up in the well, no Γ–X
// mixing; Bowen et al., J. Appl. Phys. 81, 3207, 1997, report a factor 3
// for single-band models in the other direction on InGaAs) and misses
// almost all of the valley current, which is scattering and X-valley
// transport. The test records that reading: peak ratio within 1–2.5,
// wafer (i) (thickest barrier) lowest, and the model's valley below the
// measured valley J_p/PVR.
func TestRTDMeasuredWolak(t *testing.T) {
	m0 := 9.1093837015e-31
	type wafer struct {
		name             string
		well, barrier    float64
		jp300, jp77, pvr float64 // [A/m²], [A/m²] (0 = not reported), 77 K
	}
	ws := []wafer{
		{"(i)", 4.5e-9, 1.7e-9, 1.4e9, 0, 3.3},
		{"(ii)", 5.1e-9, 1.4e-9, 2.5e9, 0, 3.1},
		{"(iii)", 4.5e-9, 1.4e-9, 2.0e9, 2.2e9, 3.0},
	}
	peak := func(w wafer, T float64) (jp, vp, jv float64) {
		s := Structure{
			Layers: []Layer{{10e-9, 0, 0.067 * m0}, {w.barrier, 1.0 * Charge, 0.15 * m0}, {w.well, 0, 0.067 * m0},
				{w.barrier, 1.0 * Charge, 0.15 * m0}, {10e-9, 0, 0.067 * m0}},
			LeadMass: 0.067 * m0, Fermi: 0.054 * Charge, Temperature: T,
		}
		J := func(v float64) float64 {
			j, err := s.CurrentDensity(v)
			if err != nil {
				t.Fatal(err)
			}
			return j
		}
		for v := 0.5; v <= 1.4; v += 0.02 {
			if j := J(v); j > jp {
				jp, vp = j, v
			}
		}
		jv = jp
		for v := vp + 0.05; v <= vp+0.5; v += 0.05 {
			jv = math.Min(jv, J(v))
		}
		return
	}
	lowest, lowJ := "", math.Inf(1)
	for _, w := range ws {
		jp, vp, _ := peak(w, 300)
		r := jp / w.jp300
		if r < 1 || r > 2.5 {
			t.Errorf("wafer %s at 300 K: model %.3g kA/cm², measured %.3g (ratio %.2f)", w.name, jp/1e7, w.jp300/1e7, r)
		}
		if jp < lowJ {
			lowest, lowJ = w.name, jp
		}
		jp77, _, jv77 := peak(w, 77)
		meas := w.jp77
		if meas == 0 {
			meas = w.jp300
		}
		if jv77 > meas/w.pvr {
			t.Errorf("wafer %s: model valley %.3g kA/cm² above the measured %.3g", w.name, jv77/1e7, meas/w.pvr/1e7)
		}
		t.Logf("wafer %s: 300 K peak %.0f kA/cm² at %.2f V (measured %.0f, ratio %.2f); 77 K peak %.0f, PVR %.0f (measured %.1f)",
			w.name, jp/1e7, vp, w.jp300/1e7, r, jp77/1e7, jp77/jv77, w.pvr)
	}
	if lowest != "(i)" {
		t.Errorf("lowest model peak %s; the thickest barrier (i) is lowest in the measurement", lowest)
	}
}
