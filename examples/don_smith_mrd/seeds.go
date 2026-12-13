// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import "math"

// seedB are the variant-B designs that oscillated in the first run of this
// example (2026-12-01, before the saturation objective; one per rod:
// Terfenol-D, Samfenol, nickel, cobalt ferrite), in SpaceB gene order with a
// default Earth collector (10 m, 1 m², collector node). The widened search
// space of the saturation runs has no gradient towards oscillation (every
// non-oscillating design scores the same), so each search starts with these
// in its first generation, plus copies driven harder (VCC ×2, ×4 up to the
// gene's 100 V, on the high-current transistor); with magnets, 8 mm discs.
// These seeds oscillate but swing M by only 0.001–0.01 Ms (probe,
// 2026-12-02), so the driven-saturation term still has to be earned. The rest of the start is
// random, as before.
var seedB = [][]float64{
	{40.8, 390, 56e3, 8.2e-6, 10e-6, 20, 862, 10, 0.3034e-3, 0.3304e-3, 0.06096, 0.005, 0.004283, 2, 2, 10, 1, 2, 7.5},
	{16.64, 120, 100e3, 4.7e-6, 0.56e-6, 330, 320, 31, 0.3972e-3, 2.0e-3, 0.05986, 0.02083, 0.001896, 2, 1, 10, 1, 2, 82},
	{20.52, 360, 47e3, 1.2e-6, 1.5e-6, 510, 372, 23, 0.5867e-3, 0.8677e-3, 0.05825, 0.005705, 0.3e-3, 2, 1, 10, 1, 2, 150},
	{9.04, 820, 100e3, 39e-6, 4.7e-6, 200, 642, 34, 0.3966e-3, 1.912e-3, 0.1049, 0.00974, 0.006948, 2, 2, 10, 1, 2, 82},
}

// seedC are blocking-oscillator starts (variant C): the TestBlocking
// design and harder-driven copies.
var seedC = [][]float64{
	{3, 470, 1e3, 10e-6, 10e-6, 100, 200, 100, 0.5e-3, 0.3e-3, 0.06, 0.01, 0.5e-3, 2, 2, 10, 1, 4, 1},
}

// Seeds returns the starting designs for a variant, as gene vectors of
// its space (n genes).
func Seeds(variant string, n int) [][]float64 {
	base := seedB
	if variant == "C" {
		base = seedC
	}
	var out [][]float64
	for _, b := range base {
		for _, k := range []float64{1, 2, 4} {
			x := append([]float64(nil), b...)
			x[0] = math.Min(x[0]*k, 100)
			if k > 1 {
				x[14] = 3 // high-current NPN
			}
			if n > len(x) {
				x = append(x, 8e-3) // magnet thickness (SpaceM): 8 mm discs
			}
			out = append(out, x[:n])
		}
	}
	return out
}
