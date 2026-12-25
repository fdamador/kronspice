// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// The gas force in the toroid equals the volume integral of J×B, and hover
// power equals thrust times the induced speed that momentum theory gives.
func TestGasPush(t *testing.T) {
	p := DefaultPoleCoil()
	const ir = 1e3
	f := 0.0
	h := p.ZB - p.ZA
	mid(p.R1, p.R2, 2000, func(r, dr float64) {
		j := ir / (2 * math.Pi * r * h)
		f += 0.5 * j * p.BPhi(r) * 2 * math.Pi * r * h * dr
	})
	if got := p.MediumForce(ir); math.Abs(got/f-1) > 1e-6 {
		t.Errorf("gas force %g, integral %g", got, f)
	}
	const th, rho, a = 9.8e4, 1.225, 12.0
	vi := math.Sqrt(th / (2 * rho * a))
	if got := HoverPower(th, rho, a); math.Abs(got/(th*vi)-1) > 1e-12 {
		t.Errorf("hover power %g, want %g", got, th*vi)
	}
}
