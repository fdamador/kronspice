// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

func TestMagRod(t *testing.T) {
	m := DefaultMagRod()
	// All the flux leaving through a cylinder round the upper half is what
	// the rod carries up through its middle, less what returns through the
	// middle plane inside the cylinder: check div B = 0 with a wide cylinder.
	flux := 0.0
	const r = 50.0
	mid(0, 5000, 2000000, func(z, dz float64) { flux += m.BRho(r, z) * 2 * math.Pi * r * dz })
	phi := math.Pi * m.A * m.A * m.B0
	// Flux of the poles through the plane z = 0 inside r: −Φ(1 − h/√(r²+h²)).
	want := phi * m.H / math.Hypot(r, m.H)
	if math.Abs(flux/want-1) > 1e-2 {
		t.Errorf("flux out %g, want %g", flux, want)
	}
	if up := m.MeanUp(1e6, 0.35, -0.25, 0); up <= 0 {
		t.Errorf("in step should point up: %g", up)
	}
	if q := m.MeanUp(1e6, 0.35, -0.25, math.Pi/2); math.Abs(q) > 1e-6 {
		t.Errorf("quarter cycle apart should average 0: %g", q)
	}
}

// Plates on edge as charge pairs round the ring: E circles one way inside each
// pair, but its sum round the ring is zero, so with the rod's axisymmetric B
// the total upward E×B is zero too.
func TestPlateFieldHasNoNetCirculation(t *testing.T) {
	const n, r, half = 6, 0.35, 0.1
	ephi := func(ph float64) float64 {
		s := 0.0
		for i := 0; i < n; i++ {
			for _, q := range []float64{1, -1} {
				a := 2*math.Pi*float64(i)/n - q*half
				dx, dy := r*(math.Cos(ph)-math.Cos(a)), r*(math.Sin(ph)-math.Sin(a))
				d := math.Pow(dx*dx+dy*dy+1e-4, 1.5) // charges 1 cm below the ring
				s += q * (-dx*math.Sin(ph) + dy*math.Cos(ph)) / d
			}
		}
		return s
	}
	sum, abs := 0.0, 0.0
	mid(0, 2*math.Pi, 7200, func(ph, d float64) { sum += ephi(ph) * d; abs += math.Abs(ephi(ph)) * d })
	if ephi(0) <= 0 {
		t.Errorf("gap field should run counterclockwise: %g", ephi(0))
	}
	if math.Abs(sum)/abs > 1e-9 {
		t.Errorf("net circulation %g of %g", sum, abs)
	}
}
