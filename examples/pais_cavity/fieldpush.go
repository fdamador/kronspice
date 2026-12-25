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
// ship at one end of a wire and closes through the space plasma
// (F = I·L×B). The wire is inside the ship, along its centre column (user,
// 2026-12-22): 5 m, declared, so it needs 20,000 A for what 10 A does in 10 km.

// Published typical field values [T], [V/m], [m/s].
const (
	bEarthOrbit = 3e-5   // low orbit, near the equator (IGRF order)
	bEarthPole  = 6e-5   // surface, magnetic pole
	bJupiter    = 4.2e-4 // surface equator (4.2 G)
	bSun1AU     = 5e-9   // interplanetary field at 1 AU
	eFair       = 100.0  // fair-weather field at the ground
	vWind       = 4e5    // solar wind speed; E = −v×B in a frame at rest to the Sun
	rEarth      = 6.371e6
	vOrbit      = 7.67e3
)

// TetherForce is I·L·B [N] on a straight wire across the field.
func TetherForce(i, l, b float64) float64 { return i * l * b }

// PoleGradientForce is m·dB/dr on a magnet over a dipole planet's pole:
// B ∝ 1/r³, so dB/dr = 3B/r.
func PoleGradientForce(m, b, r float64) float64 { return 3 * m * b / r }

// SunB is the Sun's (Parker) field [T] at a distance in AU: radial part
// ∝ 1/r², circling part ∝ 1/r, equal at 1 AU (45° spiral).
func SunB(au float64) float64 {
	c := bSun1AU / math.Sqrt2
	return math.Hypot(c/(au*au), c/au)
}

func writeFieldPush(out io.Writer) {
	const mass, q = 1e4, 153e-6 // the ship of dyon.go: 10 t, hull at 1 MV
	const iCol, lCol = 2e4, 5.0 // current through the centre column, its length
	const loopArea = 5 * 3      // column up, hull wall 3 m away back down [m²]
	w := mass * 9.80665
	rod := DefaultMagRod()
	m := rod.B0 * math.Pi * rod.A * rod.A * 2 * rod.H / pcMu0
	fmt.Fprintf(out, "Steady push on outside fields, no gas; 10 t ship weighs %.3g N\n\n", w)
	row := func(name string, f float64) { fmt.Fprintf(out, "  %-58s %9.2g N   %.1e of weight\n", name, f, f/w) }
	row("toroid with the electric rod (rod uncharged on average)", 0)
	row("magnetic rod, steady 0.1 T, over Earth's magnetic pole", PoleGradientForce(m, bEarthPole, rEarth))
	row("hull at 1 MV in the ground's 100 V/m", q*eFair)
	row("hull at 1 MV moving at 7.67 km/s across Earth's B", q*vOrbit*bEarthOrbit)
	row("same column, 20 kA returning inside the hull (gradient only)", PoleGradientForce(iCol*loopArea, bEarthOrbit, rEarth))
	row("5 m column, 1 A, low Earth orbit", TetherForce(1, lCol, bEarthOrbit))
	row("5 m column, 20 kA, low Earth orbit", TetherForce(iCol, lCol, bEarthOrbit))
	row("5 m column, 20 kA, close to Jupiter", TetherForce(iCol, lCol, bJupiter))
	row("5 m column, 20 kA, the Sun's field at 1 AU", TetherForce(iCol, lCol, bSun1AU))
	row("5 m column, 20 kA, the Sun's field at 0.1 AU", TetherForce(iCol, lCol, SunB(0.1)))
	row("hull at 1 MV in the Sun's E at 1 AU (v·B of the solar wind)", q*vWind*bSun1AU)
	f := TetherForce(iCol, lCol, bEarthOrbit)
	fmt.Fprintf(out, "\ncolumn at 20 kA boosting along the orbit: least power F·v %.3g kW, %.3g m/s per day for 10 t\n", f*vOrbit/1e3, f/mass*86400)
	fmt.Fprintf(out, "to carry the weight: %.2g A·m across Earth's B (%.2g A in 5 m laid level, east-west; an upright column's force is level);\n", w/bEarthOrbit, w/bEarthOrbit/lCol)
	fmt.Fprintf(out, "  magnet over the pole %.2g A·m² (%.2g × the 0.1 T rod)\n", w/PoleGradientForce(1, bEarthPole, rEarth), w/PoleGradientForce(m, bEarthPole, rEarth))
	fmt.Fprintf(out, "Sun's fields at 1 AU: B %.2g T, E at most %.2g V/m; 1 N needs %.2g A·m across B (%.2g A in 5 m) or %.2g C\n",
		bSun1AU, vWind*bSun1AU, 1/bSun1AU, 1/bSun1AU/lCol, 1/(vWind*bSun1AU))
}
