// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"io"
	"math"
)

// Pushing on the planets' and the Sun's own fields with no gas (user
// question, 2026-12-22).
//
// Those fields are steady, so an oscillating drive averages to zero against
// them; the drive must be steady too. A steady, isolated ship then has only
//
//	F = q(E + v×B) + ∇(m·B)
//
// (Jackson §5.7): its net charge q and its magnetic moment m. A toroid has
// neither, since its field stays inside, and a closed current loop gets no net
// force from a uniform B. Three ways do better: a current that leaves the
// ship at one end of a long wire and closes through the space plasma
// (F = I·L×B), and sunlight or the solar wind on a large area.

// Published typical field values [T], [V/m], [W/m²].
const (
	bEarthOrbit = 3e-5   // low orbit, near the equator (IGRF order)
	bEarthPole  = 6e-5   // surface, magnetic pole
	bJupiter    = 4.2e-4 // surface equator (4.2 G)
	bSun1AU     = 5e-9   // interplanetary field at 1 AU
	eFair       = 100.0  // fair-weather field at the ground
	sun1AU      = 1361.0 // total solar irradiance
	rEarth      = 6.371e6
	vOrbit      = 7.67e3
)

// TetherForce is I·L·B [N] on a straight wire across the field.
func TetherForce(i, l, b float64) float64 { return i * l * b }

// PoleGradientForce is m·dB/dr on a magnet over a dipole planet's pole:
// B ∝ 1/r³, so dB/dr = 3B/r.
func PoleGradientForce(m, b, r float64) float64 { return 3 * m * b / r }

// SailForce is the push of sunlight on a perfect mirror facing the Sun.
func SailForce(area, au float64) float64 { return 2 * sun1AU / (au * au) * area / pcC }

func writeFieldPush(out io.Writer) {
	const mass, q = 1e4, 153e-6 // the ship of dyon.go: 10 t, hull at 1 MV
	w := mass * 9.80665
	rod := DefaultMagRod()
	m := rod.B0 * math.Pi * rod.A * rod.A * 2 * rod.H / pcMu0
	fmt.Fprintf(out, "Steady push on outside fields, no gas; 10 t ship weighs %.3g N\n\n", w)
	row := func(name string, f float64) { fmt.Fprintf(out, "  %-58s %9.2g N   %.1e of weight\n", name, f, f/w) }
	row("toroid with the electric rod (rod uncharged on average)", 0)
	row("magnetic rod, steady 0.1 T, over Earth's magnetic pole", PoleGradientForce(m, bEarthPole, rEarth))
	row("hull at 1 MV in the ground's 100 V/m", q*eFair)
	row("hull at 1 MV moving at 7.67 km/s across Earth's B", q*vOrbit*bEarthOrbit)
	row("10 km wire, 10 A, low Earth orbit", TetherForce(10, 1e4, bEarthOrbit))
	row("10 km wire, 10 A, close to Jupiter", TetherForce(10, 1e4, bJupiter))
	row("10 km wire, 10 A, the Sun's field at 1 AU", TetherForce(10, 1e4, bSun1AU))
	row("1 km² mirror in sunlight at 1 AU", SailForce(1e6, 1))
	f := TetherForce(10, 1e4, bEarthOrbit)
	fmt.Fprintf(out, "\nwire boosting along the orbit: least power F·v %.3g kW, %.3g m/s per day for 10 t\n", f*vOrbit/1e3, f/mass*86400)
	fmt.Fprintf(out, "to carry the weight: wire %.2g A·m across Earth's B (%.2g A in 10 km);\n", w/bEarthOrbit, w/bEarthOrbit/1e4)
	fmt.Fprintf(out, "  magnet over the pole %.2g A·m² (%.2g × the 0.1 T rod)\n", w/PoleGradientForce(1, bEarthPole, rEarth), w/PoleGradientForce(m, bEarthPole, rEarth))
	s := SailForce(1e6, 1)
	fmt.Fprintf(out, "1 km² mirror at 10 g/m² weighs as much as the ship: %.3g m/s per day for both\n", s/(2*mass)*86400)
}
