// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

// Butler–Volmer reproduces its own benchmark: η(100 A/m²) = η10 within
// the asinh-vs-Tafel difference, and falls to 0 at zero current.
func TestButlerVolmer(t *testing.T) {
	for _, e := range Electrodes[:4] {
		if d := math.Abs(eta(100, e.HER10, e.HERb) - e.HER10); d > 1e-3 { // asinh(x/2) = ln x + O(1/x²): 0.1 mV at x = 15
			t.Errorf("%s HER: %g V off", e.Name, d)
		}
		if eta(0, e.OER10, e.OERb) != 0 {
			t.Errorf("%s: η(0) ≠ 0", e.Name)
		}
	}
}

// The lumped single-Tafel fit passes through both fit points.
func TestLumpedFit(t *testing.T) {
	e := Electrodes[0]
	in := e.Lumped(10, 1000)
	for _, j := range []float64{10, 1000} {
		got := in.B * math.Log(j/in.J0)
		if d := math.Abs(got - e.Overpotential(j)); d > 1e-9 {
			t.Errorf("j = %g: lumped %g V vs %g V", j, got, e.Overpotential(j))
		}
	}
}

// The kronspice DC run equals the analytic floor of the lumped law, no
// drive beats DC at the same current, and nothing goes below 1.229 V.
func TestCatalystCircuits(t *testing.T) {
	e := Electrodes[3]
	var dc CatalystRun
	for i, c := range Candidates {
		r, err := AtCurrent(c, e, KOH30, 100, true)
		if err != nil {
			t.Fatalf("%s: %v", c.Name, err)
		}
		if r.VPerE < common.ReversibleVoltage() {
			t.Errorf("%s: %g V per electron, below the Gibbs floor", c.Name, r.VPerE)
		}
		if r.Mismatch > 1e-2 {
			t.Errorf("%s: ledger mismatch %g", c.Name, r.Mismatch)
		}
		if i == 0 {
			dc = r
			cell := common.Cell{Geom: common.MeyerExampleI(), Water: KOH30, Iface: e.Lumped(10, 1000)}
			want := common.ReversibleVoltage() + cell.OverpotentialFor(r.If) + r.If*(cell.WaterR()+rSwitch)
			// the B element's PWL curve (10 mV steps) shifts η by a few mV
			if d := math.Abs(r.VPerE - want); d > 0.02 {
				t.Errorf("DC: %g V per electron vs analytic %g", r.VPerE, want)
			}
			continue
		}
		if r.VPerE < dc.VPerE*(1-1e-3) {
			t.Errorf("%s: %g V per electron below DC %g", c.Name, r.VPerE, dc.VPerE)
		}
	}
}

// Pulsing at the same mean current never beats DC in the declared bubble
// model, in either limit.
func TestPulsedBubbles(t *testing.T) {
	for _, j := range []float64{100, 1000, 5000} {
		for _, d := range []float64{0.9, 0.5, 0.1} {
			dc, fast, slow, _ := PulsedBubbles(Electrodes[3], KOH30, j, d)
			if fast < dc || slow < dc {
				t.Errorf("j %g, duty %g: DC %g, pulsed %g / %g", j, d, dc, fast, slow)
			}
		}
	}
}

// The Al-oxide cell in KOH tunes as 1/2π√((L1+L2)·C_film).
func TestVaractorTuning(t *testing.T) {
	for _, vf := range []float64{50, 400} {
		tp, err := Tune(vf, KOH30)
		if err != nil {
			t.Fatal(err)
		}
		if d := math.Abs(tp.F0/tp.F0Formula - 1); d > 0.05 {
			t.Errorf("V_form %g: f0 %g vs %g", vf, tp.F0, tp.F0Formula)
		}
	}
}

// The field that would drive the SL bubble by electrostriction exceeds
// water's pulsed breakdown.
func TestSLField(t *testing.T) {
	d, err := SLInCell()
	if err != nil {
		t.Fatal(err)
	}
	if d.Field < d.Breakdown {
		t.Errorf("SL field %g below breakdown %g", d.Field, d.Breakdown)
	}
	if d.RmaxRatio < 2 {
		t.Errorf("SL drive gives no inertial cavitation in the RP model: %g", d.RmaxRatio)
	}
}
