// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"io"
	"math"
)

// The inverse of polecoil.go (user design, 2026-12-22): the magnetic field
// runs up and down a rod in the centre, and capacitor plates at its middle
// and bottom supply E.
//
//   - Flat plates round the rod: E and B both lie in planes through the axis,
//     so E×B only circles the rod, at any timing.
//   - Plates on edge round the lower half: E circles the rod in the gaps and
//     the rod's B comes in sideways there, so E×B is vertical in the gaps,
//     with mean ½·E·B_ρ·cos(phase). Plate fields have no curl, ∮E·dl = 0, so
//     what is up in the gaps is matched by down behind the plates and the
//     total over the ring is zero.
//   - The E that the rod's own changing flux induces also circles, but is a
//     quarter cycle from B, so its E×B averages to zero.

// MagRod is a uniformly magnetized (or wound) rod: half-length H, radius A,
// flux density B0 inside [m, m, T]. Outside it is the field of its two end
// poles of flux ±πA²B0, taken as points (good at distances beyond A).
type MagRod struct{ H, A, B0 float64 }

// DefaultMagRod: 1 m long, 0.1 m radius, 0.1 T; chosen here.
func DefaultMagRod() MagRod { return MagRod{H: 0.5, A: 0.1, B0: 0.1} }

// BRho is the outward field at (rho, z) outside the rod, z from its middle.
func (m MagRod) BRho(rho, z float64) float64 {
	k := m.B0 * m.A * m.A / 4 // Φ/4π
	t := func(u float64) float64 { return rho / math.Pow(rho*rho+u*u, 1.5) }
	return k * (t(z-m.H) - t(z+m.H))
}

// MeanUp is the cycle mean of (E×B)_z/μ0 [W/m²] in a gap whose circling
// field has amplitude e (counterclockwise from above) and leads B by phase.
// φ̂×ρ̂ = −ẑ.
func (m MagRod) MeanUp(e, rho, z, phase float64) float64 {
	return -0.5 * e * m.BRho(rho, z) * math.Cos(phase) / pcMu0
}

func writeMagRod(out io.Writer) {
	m := DefaultMagRod()
	const rho, z, e = 0.35, -0.25, 1e6
	fmt.Fprintf(out, "Magnetic rod in the centre (declared: %.0f m long, radius %.1f m, %.1f T), plates on edge round its\n", 2*m.H, m.A, m.B0)
	fmt.Fprintf(out, "lower half with %.0f MV/m in the gaps; at r %.2f m, halfway from middle to bottom:\n\n", e/1e6, rho)
	fmt.Fprintf(out, "sideways B when the rod's B is up: %.3g T (inward)\n", m.BRho(rho, z))
	fmt.Fprintf(out, "  E leads B by   mean E×B/μ0 in the gap\n")
	for _, d := range []float64{0, 45, 90, 135, 180} {
		s := m.MeanUp(e, rho, z, d*math.Pi/180)
		if math.Abs(s) < 1e-3 {
			s = 0
		}
		fmt.Fprintf(out, "  %3.0f°           %+.3g W/m²\n", d, s)
	}
	fmt.Fprintf(out, "\nflat plates at the middle and bottom: no upward part at any timing\n")
}
