// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

func TestFieldPush(t *testing.T) {
	// A small coaxial loop over a dipole's pole: I·∮dl×B with the dipole's
	// radial field B_ρ = 3Bρ/(2r) equals m·dB/dr.
	const i, a, b, r = 5.0, 2.0, bEarthPole, rEarth
	loop := i * 2 * math.Pi * a * (3 * b * a / (2 * r))
	if got := PoleGradientForce(i*math.Pi*a*a, b, r); math.Abs(got/loop-1) > 1e-12 {
		t.Errorf("gradient force %g, loop integral %g", got, loop)
	}
	if b := SunB(1); math.Abs(b/bSun1AU-1) > 1e-12 {
		t.Errorf("field at 1 AU %g", b)
	}
}
