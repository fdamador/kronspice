// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// The push from the mutual inductances against the Lorentz force summed
// round the turns, Earnshaw's −1/2 for the sideways stiffness, the torque
// against the work it must do, and the plate as a mirror.
func TestPair(t *testing.T) {
	up, low := winding("up", 0.02, 0.4), winding("low", 0.04, 0.6)
	const z = 0.5
	f, k := Push(up, low, z)
	_, fz, _ := Shift(up, low, z, 0, 0)
	if f <= 0 || math.Abs(fz/f-1) > 1e-4 {
		t.Errorf("push %g, Lorentz %g", f, fz)
	}
	fx, _, _ := Shift(up, low, z, 0.002, 0)
	if r := fx / 0.002 / k; math.Abs(r-0.5) > 2e-3 {
		t.Errorf("sideways push is %g of the vertical stiffness, want 0.5", r)
	}
	// Tilt and shift commute: ∂F_x/∂θ = ∂τ/∂x for fixed currents.
	a, _, _ := Shift(up, low, z, 0, 0.002)
	_, _, b := Shift(up, low, z, 0.002, 0)
	if math.Abs(a-b) > 5e-3*math.Abs(a) {
		t.Errorf("cross terms %g and %g", a/0.002, b/0.002)
	}
	d := NewLift(0.04, 0.008, 0.3, 0.25, 50)
	w := winding("tube", 0.02, 0.3)
	if m, _ := Push(w, w, 2*d.C.H); math.Abs(m/(2*d.Per)-1) > 1e-3 {
		t.Errorf("mirror: %g N/A² from the pair, %g from the plate", m, 2*d.Per)
	}
}
