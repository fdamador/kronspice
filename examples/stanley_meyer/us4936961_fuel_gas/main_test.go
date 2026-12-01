// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

func quickRun(c common.Cell) common.Run {
	cy, win, per := sizes(true)
	return common.Run{FuelCell: common.MeyerFig1(c), Cycles: cy, Window: win, PerCycle: per}
}

// The Fig. 1 circuit on a bare cell in tap water: gas by Faraday's law,
// more than 1.229 V of input per electron, the books closed.
func TestBareCellFaraday(t *testing.T) {
	r, err := quickRun(Cases(common.Tap, false)[0].Cell).Steady(analysis.Options{})
	if err != nil {
		t.Fatal(err)
	}
	if r.Ifaradaic <= 0 || r.Pin <= 0 {
		t.Fatalf("no electrolysis: I_F %g A, Pin %g W", r.Ifaradaic, r.Pin)
	}
	if r.Yield.VoltsPerElectron < common.ReversibleVoltage() {
		t.Errorf("%g V per electron, below the Gibbs floor", r.Yield.VoltsPerElectron)
	}
	if r.Yield.LitresPerKJ > common.FaradayCeiling() {
		t.Errorf("%g L/kJ above the Faraday ceiling %g", r.Yield.LitresPerKJ, common.FaradayCeiling())
	}
	if r.Mismatch > 1e-2 {
		t.Errorf("ledger mismatch %g", r.Mismatch)
	}
	// All the mean cell current is electrolysis once the double layers are
	// at their steady charge.
	if d := math.Abs(r.Icell-r.Ifaradaic) / r.Ifaradaic; d > 0.02 {
		t.Errorf("cell %g A vs Faradaic %g A", r.Icell, r.Ifaradaic)
	}
}

// A painted cell makes no gas: the paint blocks the Faradaic path.
func TestPaintedCellNoGas(t *testing.T) {
	r, err := quickRun(Cases(common.Distilled, false)[1].Cell).Steady(analysis.Options{})
	if err != nil {
		t.Fatal(err)
	}
	if r.Ifaradaic != 0 || r.VcellPeak < 50 {
		t.Errorf("painted cell: I_F %g A, Vpk %g V", r.Ifaradaic, r.VcellPeak)
	}
}

func TestResonances(t *testing.T) {
	f := common.MeyerFig1(Cases(common.Tap, false)[0].Cell)
	r := Resonances(f)
	want := 1 / (2 * math.Pi * math.Sqrt((f.L1+f.L2)*f.Cell.WaterC()))
	if math.Abs(r[0].Hz-want) > 1e-9*want {
		t.Errorf("choke resonance %g, want %g", r[0].Hz, want)
	}
}

// Minnaert: a 1 mm H2 bubble rings at (1/2πR)√(3γp0/ρ) ≈ 3.29 kHz.
func TestMinnaert(t *testing.T) {
	want := math.Sqrt(3*common.GammaGas*common.P0/common.RhoWater) / (2 * math.Pi * 1e-3)
	if d := math.Abs(common.Minnaert(1e-3)-want) / want; d > 2e-3 {
		t.Errorf("Minnaert %g, want %g", common.Minnaert(1e-3), want)
	}
	if r := common.MinnaertRadius(1e4); math.Abs(common.Minnaert(r)-1e4) > 1 {
		t.Errorf("MinnaertRadius(10 kHz) = %g m rings at %g Hz", r, common.Minnaert(r))
	}
}

// Rayleigh–Plesset: at rest without drive; a small sinusoidal drive at
// resonance gives the linear amplitude p/(ρ ω0² R0 δ) within the damping
// estimate; a −1.2 atm tension makes it cavitate (Flynn's 2R0).
func TestBubble(t *testing.T) {
	r0 := 100e-6
	f0 := common.Minnaert(r0)
	b := common.Bubble{R0: r0, Pext: func(float64) float64 { return 0 }, T: 20 / f0}
	res, err := b.Run()
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(res.RmaxRatio-1) > 1e-9 || math.Abs(res.RminRatio-1) > 1e-9 {
		t.Errorf("undriven bubble moved: %g, %g", res.RmaxRatio, res.RminRatio)
	}
	big := common.Bubble{R0: 5e-6, Pext: func(t float64) float64 { return 1.2e5 * math.Sin(2*math.Pi*20e3*t) }, T: 2 / 20e3}
	res, err = big.Run()
	if err != nil {
		t.Fatal(err)
	}
	if !res.Inertial {
		t.Errorf("1.2 bar at 20 kHz on a 5 µm bubble: Rmax/R0 %g, want ≥ 2", res.RmaxRatio)
	}
}

func TestElectrostriction(t *testing.T) {
	p, pu := common.Electrostriction(common.Tap, 1e6)
	if want := 0.5 * common.Eps0 * 1e12 * 1.5 * 78.4; math.Abs(p-want) > 1e-12*want {
		t.Errorf("p_es %g, want %g", p, want)
	}
	if pu <= p {
		t.Errorf("Clausius–Mossotti bound %g not above %g", pu, p)
	}
	if e := CavitationField(common.Tap); math.Abs(func() float64 { p, _ := common.Electrostriction(common.Tap, e); return p }()-common.CavitationTension) > 1 {
		t.Errorf("cavitation field %g", e)
	}
}

// Kron's water network: its bend at 1595 cm⁻¹, and a quasi-static
// response at Meyer's frequencies.
func TestMolecule(t *testing.T) {
	m, err := Molecule(MoleculeSpec{})
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(m.BendCm-1595) > 2 {
		t.Errorf("bend %g cm⁻¹", m.BendCm)
	}
	if m.Flatness > 1.01 {
		t.Errorf("not quasi-static below 100 cm⁻¹: %g", m.Flatness)
	}
	// Stretch per V/m: q·E projected on the bond, over k_r, within the
	// bend coupling (a factor ≲ 4).
	est := 0.41 * eCharge * 0.612 / m.Kr / angst
	if m.StretchPerVm < 0.5*est || m.StretchPerVm > 4*est {
		t.Errorf("stretch %g Å per V/m, estimate %g", m.StretchPerVm, est)
	}
}
