// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"testing"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

// The VIC on the coated cell makes no gas and its peak voltage stays
// bounded near the 30:1 step-up (resonant charging at most doubles it).
func TestVICBounded(t *testing.T) {
	p, err := at(Cells()[0].Cell, 1e4, true)
	if err != nil {
		t.Fatal(err)
	}
	if p.Ifaradaic != 0 {
		t.Errorf("coated cell made gas: %g A", p.Ifaradaic)
	}
	if p.VcellPeak <= 0 || p.VcellPeak > 2*12*30*1.2 {
		t.Errorf("peak %g V", p.VcellPeak)
	}
}

// Gating throttles the gas and stays under the ceiling.
func TestGating(t *testing.T) {
	cy, _, per := sizes(true)
	c := Cells()[1].Cell
	var rates []float64
	for _, gt := range [][2]int{{0, 0}, {5, 15}} {
		v := VIC(c)
		v.GateOn, v.GateOff = gt[0], gt[1]
		r, err := common.Run{FuelCell: v, Cycles: cy, Window: cy / 2, PerCycle: per}.Steady(analysis.Options{})
		if err != nil {
			t.Fatal(err)
		}
		if r.Yield.LitresPerKJ > common.FaradayCeiling() {
			t.Errorf("gate %v: %g L/kJ above the ceiling", gt, r.Yield.LitresPerKJ)
		}
		rates = append(rates, r.Ifaradaic)
	}
	if rates[1] >= rates[0] {
		t.Errorf("gated %g A not below continuous %g A", rates[1], rates[0])
	}
}
