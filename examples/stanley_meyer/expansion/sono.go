// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"

	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

// E3. Sonoluminescence and cavitation in the Meyer cell (user,
// 2026-11-29: "the sonoluminescence work we have done"; earlier: "Perhaps
// we need to find a frequency that produced cavitation").
//
// examples/bubble_collapse holds the repo's sonoluminescing bubble: argon,
// R0 = 4.5 µm, 1.3 atm at 25.02 kHz (Brenner, Hilgenfeldt & Lohse, Rev.
// Mod. Phys. 74, 425, 2002), R_max 32.6 µm, gas at 1.5e4 K, its ledger
// 14.29 nJ in from the sound field per cycle (13.25 nJ radiated as sound,
// 1.04 nJ viscous). Here the same bubble is driven by the Meyer cell
// itself: the cell's field squeezes the water (electrostriction, ∝ E², so
// at twice the electrical frequency), and the question is what field,
// voltage and power that takes, against what the water allows.

// SL constants from examples/bubble_collapse (its run_output.txt).
const (
	slR0      = 4.5e-6
	slPa      = 1.3 * 101325
	slF       = 25.02e3
	slRmax    = 32.60e-6
	slInPerCy = 14.2923e-9 // J per acoustic cycle into the bubble
	// stygar is the pulsed breakdown of water, E·τ^(1/3) = 0.135 MV/cm·µs^(1/3)
	// (Stygar et al., Phys. Rev. ST Accel. Beams 9, 070401, 2006; as in
	// examples/sparkgap_diode).
	stygar = 0.135e8
	// sonoYield is the sonochemical efficiency, mol of product per joule
	// of acoustic power, order 1e-10 (KI dosimetry: S. Koda et al.,
	// Ultrason. Sonochem. 10, 149, 2003; declared order, not H2).
	sonoYield = 1e-10
	// usIntensity is the ultrasonic intensity of sono-electrolysis
	// studies, declared at the low end, 0.1 W/cm² on the electrode.
	usIntensity = 1e3
)

// SLDrive is what driving the SL bubble by electrostriction in the Meyer
// cell takes.
type SLDrive struct {
	Field, Volts        float64 // E in the water for p_es = Pa (declared factor), and across the gap
	Breakdown           float64 // pulsed breakdown field for a half period of the acoustic drive [V/m]
	JouleW              map[string]float64
	AcousticW           float64 // power into one SL bubble (bubble_collapse ledger) [W]
	RmaxRatio           float64 // this example's reduced Rayleigh–Plesset model at 1.3 atm
	BubbleCollapseRatio float64
}

// SLInCell computes it. The electrostrictive pressure is
// ½ε0E²·1.5εr (common.Electrostriction's declared form); its oscillating
// part at 2f has amplitude p_es/2 for a sinusoidal field at f, so the
// field amplitude for Pa is √(4Pa/(1.5·ε0·εr)).
func SLInCell() (SLDrive, error) {
	var d SLDrive
	w := common.Distilled
	d.Field = math.Sqrt(4 * slPa / (common.EstrictFactor * common.Eps0 * w.EpsR))
	g := common.MeyerExampleI()
	d.Volts = d.Field * g.Gap()
	tau := 1 / (2 * slF)
	d.Breakdown = stygar / math.Cbrt(tau*1e6)
	vol := common.WaterVolume(g)
	d.JouleW = map[string]float64{}
	for _, ww := range common.Grades() {
		// rms field E/√2 for a sinusoid
		d.JouleW[ww.Name] = ww.Sigma * d.Field * d.Field / 2 * vol
	}
	d.AcousticW = slInPerCy * slF
	d.BubbleCollapseRatio = slRmax / slR0
	b := common.Bubble{R0: slR0, Pext: func(t float64) float64 { return -slPa * math.Sin(2*math.Pi*slF*t) }, T: 3 / slF}
	r, err := b.Run()
	if err != nil {
		return d, err
	}
	d.RmaxRatio = r.RmaxRatio
	return d, nil
}

// UltrasoundBubbles is the books of ultrasound used to clear bubbles off
// the electrodes at current density j: the electrical power saved by
// removing the coverage against the acoustic power at usIntensity.
func UltrasoundBubbles(e Electrode, w common.Water, j float64) (saved, acoustic float64) {
	g := common.MeyerExampleI()
	ai, _ := g.Areas()
	i := j * ai
	saved = (bubbleV(e, w, j, Coverage(j)) - bubbleV(e, w, j, 0)) * i
	acoustic = usIntensity * ai
	return saved, acoustic
}

// SonolysisPerJoule compares sonochemistry with electrolysis: mol of
// product per joule [mol/J], sonolysis at the declared order against
// Faraday at 1.481 V.
func SonolysisPerJoule() (sono, faraday float64) {
	return sonoYield, 1 / (2 * common.Faraday * common.ThermoneutralVoltage())
}
