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
	// Published: about 9.08 µN/m² on a perfect sail at 1 AU.
	if s := SailForce(1, 1); math.Abs(s/9.08e-6-1) > 1e-3 {
		t.Errorf("sail pressure %g", s)
	}
}
