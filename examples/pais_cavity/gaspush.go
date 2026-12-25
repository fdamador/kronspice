// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"io"
	"math"
)

// A force on the ship that never reverses (user question, 2026-12-22).
//
// In vacuum the only current across the gap is the displacement current, a
// quarter cycle from E and so from B: its push goes as sin·cos and averages to
// zero. No waveform avoids that: F = −dG/dt > 0 at all times needs a field
// momentum that falls for ever. A conducting gas carries a current J = σE in
// step with E, so J×B ∝ sin²ωt, the E×B curve itself. The gas goes one way and
// the ship the other; one winding (or the plates' polarity) is reversed so the
// gas goes down.

// GasForce is the mean force [N] on the gas in n plate gaps of width gap [m]
// at (rho, z), each crossed by a current of amplitude i in step with B, with
// B taken at the gap's centre.
func (m MagRod) GasForce(i, gap, rho, z float64, n int) float64 {
	return 0.5 * i * gap * float64(n) * math.Abs(m.BRho(rho, z))
}

// HoverPower is the least jet power [W] that holds thrust t [N] at rest on
// air of density rho drawn through area a (ideal actuator disc).
func HoverPower(t, rho, a float64) float64 { return math.Pow(t, 1.5) / math.Sqrt(2*rho*a) }

// RocketPower is the jet power [W] for thrust t with carried gas leaving at v.
func RocketPower(t, v float64) float64 { return 0.5 * t * v }

func writeGasPush(out io.Writer) {
	p, m := DefaultPoleCoil(), DefaultMagRod()
	f1 := p.MediumForce(1e3)
	gap := 0.35 * 22 * math.Pi / 180
	f2 := m.GasForce(1e3, gap, 0.35, -0.25, 6)
	fmt.Fprintf(out, "Conducting gas in the coil or the gaps, current in step with B, per kA of amplitude:\n")
	fmt.Fprintf(out, "  toroid round the electric rod      ship's force 0 to %.3g N, never reversed, mean %.3g N\n", 2*f1, f1)
	fmt.Fprintf(out, "  plates on edge round magnetic rod  ship's force 0 to %.2g N, never reversed, mean %.2g N (6 gaps of %.0f mm)\n", 2*f2, f2, gap*1e3)
	w := 1e4 * 9.80665
	a := math.Pi * p.Rh * p.Rh
	fmt.Fprintf(out, "\nto hold up 10 t (%.4g N), least power into the moving gas:\n", w)
	fmt.Fprintf(out, "  sea-level air through the hull's area (%.3g m²)  %.3g MW\n", a, HoverPower(w, 1.225, a)/1e6)
	fmt.Fprintf(out, "  carried gas at 10 km/s in space                  %.3g MW, %.3g kg/s\n", RocketPower(w, 1e4)/1e6, w/1e4)
	fmt.Fprintf(out, "  light alone (P = F·c)                             %.3g TW\n", w*pcC/1e12)
}
