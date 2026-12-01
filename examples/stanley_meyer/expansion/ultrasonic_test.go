// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// The ultrasonic device reproduces examples/bubble_collapse Part 2 (EMF
// 1.9240 V, source 26.5416 mW, bubble 357.66 µW at 1.3 atm), closes its
// ledger in AC and in time, and the transient settles to the AC answer.
func TestUltrasonicSL(t *testing.T) {
	d, err := UltrasonicSL(1.3*101325, 1000)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(d.EMF-1.9240)/1.9240 > 1e-3 {
		t.Errorf("EMF %g, bubble_collapse 1.9240 V", d.EMF)
	}
	if math.Abs(d.Source-26.5416e-3)/26.5416e-3 > 1e-3 {
		t.Errorf("source %g, bubble_collapse 26.5416 mW", d.Source)
	}
	if math.Abs(d.Heat["RBUBBLE"]-357.66e-6)/357.66e-6 > 1e-3 {
		t.Errorf("bubble %g, bubble_collapse 357.66 µW", d.Heat["RBUBBLE"])
	}
	var sum float64
	for _, h := range d.Heat {
		sum += h
	}
	if math.Abs(sum-d.Source)/d.Source > 1e-9 || d.Residual > 1e-9 {
		t.Errorf("AC ledger: heat %g vs source %g, residual %g", sum, d.Source, d.Residual)
	}
	tr := d.Tran
	if tr.Mismatch > 1e-3 || tr.MaxResidual > 1e-6 {
		t.Errorf("transient ledger mismatch %g residual %g", tr.Mismatch, tr.MaxResidual)
	}
	if tr.Tau <= 0 || math.Abs(tr.PeakPa-1.3*101325)/(1.3*101325) > 5e-3 {
		t.Errorf("transient does not settle to 1.3 atm: %+v", tr)
	}
	if math.Abs(tr.BubbleW-d.Heat["RBUBBLE"])/d.Heat["RBUBBLE"] > 1e-2 {
		t.Errorf("transient bubble power %g vs AC %g", tr.BubbleW, d.Heat["RBUBBLE"])
	}
}
