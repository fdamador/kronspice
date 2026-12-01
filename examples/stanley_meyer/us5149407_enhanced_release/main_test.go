// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

// The thermal loop never returns more heat than went in: COP ≤ 1, and an
// ideal cell (1.481 V per electron) with a lossless laser gives exactly 1.
func TestLoopCOP(t *testing.T) {
	ideal := 2 * common.Faraday * common.ThermoneutralVoltage()
	for _, x := range []float64{0, 0.01, 0.5, 1} {
		if c := Loop(ideal, x, 1).COP; math.Abs(c-1) > 1e-12 {
			t.Errorf("ideal, x = %g: COP %g", x, c)
		}
		if c := Loop(3*ideal, x, 0.3).COP; c >= 1 {
			t.Errorf("lossy, x = %g: COP %g", x, c)
		}
	}
}

// Step charging of the coated cell: the first pulse overshoots the
// settled peak (resonant charging through the chokes), then it settles.
func TestStepCharging(t *testing.T) {
	ep := common.EpoxyPaint(50e-6)
	c := common.Cell{Geom: common.MeyerExampleI(), Water: common.Ultrapure, Coat: &ep}
	r, err := Step(c, 20, true)
	if err != nil {
		t.Fatal(err)
	}
	p := r.PeakPerPeriod
	if p[0] <= p[len(p)-1] {
		t.Errorf("first pulse %g V not above the settled %g V", p[0], p[len(p)-1])
	}
}
