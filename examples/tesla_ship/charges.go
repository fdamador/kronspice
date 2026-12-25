// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"

	"github.com/fdamador/kronspice/em"
)

// The ship as an electric charge q and a magnetic charge q_m, and the
// Earth's and the Sun's fields that push it, for the three-coil and megavolt
// studies. Taken from ../pais_cavity/dyon.go and thrust.go, where the ship
// was first treated this way and where the checks are. The magnetic charge
// is HYPOTHETICAL (H2): a real magnet has two poles and a net q_m of zero.

const (
	pcEps0 = 8.8541878128e-12
	pcMu0  = 1.25663706212e-6
	pcC    = 299792458.0
	eps0   = pcEps0
	mu0    = pcMu0
	qe     = 1.602176634e-19

	gravity = 9.80665

	// The solar wind's field at 1 AU for a ship at rest to the Sun (400 km/s
	// across 5 nT), and the Sun's gravity.
	solarWindE = 2e-3             // V/m
	solarWindB = 5e-9             // T
	sunGM      = 1.32712440018e20 // m³/s²
	au         = 1.495978707e11   // m
)

// SunPull is the Sun's gravity on the ship at 1 AU [N].
func SunPull(mass float64) float64 { return sunGM * mass / (au * au) }

// Coil is a thin solenoid on the z axis (a current sheet).
type Coil struct {
	R, L float64 // radius, length [m]
	B0   float64 // field at its centre [T]
	N    int     // filaments used where the sheet is summed
}

// Sheet is the sheet current nI [A/m]: B0 = μ0·nI·(L/2)/√(R² + L²/4).
func (c Coil) Sheet() float64 { return c.B0 / mu0 * math.Hypot(c.R, c.L/2) / (c.L / 2) }

// Pole is the pole strength nI·πR² [A·m]: outside, the solenoid's field is
// that of discs of magnetic charge ±Pole on its two ends (Jackson §5.9),
// and μ0·Pole is the flux the infinite solenoid would carry.
func (c Coil) Pole() float64 { return c.Sheet() * math.Pi * c.R * c.R }

// Moment is the dipole moment Pole·L [A·m²].
func (c Coil) Moment() float64 { return c.Pole() * c.L }

// Ship is the charged disc: an oblate spheroidal conductor (semi-axes A in
// the disc's plane, B along its axis) with the coil at its centre.
type Ship struct {
	A, B float64 // [m]
	V    float64 // hull potential [V]
	Mass float64 // [kg]
	Coil Coil
}

// DefaultShip: the patent example's 2 m radius and this example's 0.5 m
// height; 20 T in a 0.5 m bore (the scale of the 20 T high-temperature
// superconductor fusion magnets of 2021); the hull negative at 1 MV, just
// below breakdown of air at its rim; 10 t. All declared.
var DefaultShip = Ship{A: 2, B: 0.25, V: -1e6, Mass: 10e3, Coil: Coil{R: 0.25, L: 0.4, B0: 20, N: 40}}

// capLength is C/4πε0 of the spheroid, √(A² − B²)/arccos(B/A).
func (s Ship) capLength() float64 { return math.Sqrt(s.A*s.A-s.B*s.B) / math.Acos(s.B/s.A) }

// Q is the hull charge CV [C].
func (s Ship) Q() float64 { return 4 * math.Pi * eps0 * s.capLength() * s.V }

// RimField is the surface field at the hull's rim, |q|/(4πε0AB) [V/m],
// the largest on the hull.
func (s Ship) RimField() float64 { return math.Abs(s.Q()) / (4 * math.Pi * eps0 * s.A * s.B) }

// Qm is the magnetic charge given to the ship: the lower (south) pole of
// its magnet, counted alone. HYPOTHETICAL.
func (s Ship) Qm() float64 { return -s.Coil.Pole() }

// Earth's fields at the test site (declared): 50 µT dipping 60° below
// north, 100 V/m fair-weather field pointing down. x east, y north, z up.
var (
	EarthB = [3]float64{0, 50e-6 * math.Cos(math.Pi/3), -50e-6 * math.Sin(math.Pi/3)}
	EarthE = [3]float64{0, 0, -100}
)

// OnShip is the ship's force [N] and power [W] in an external field: em.LorentzGA
// for q and q_m moving at v. It refuses q_m ≠ 0 unless the hypothetical mode
// is on.
func OnShip(h em.Hypothetical, q, qm float64, v, e, b [3]float64) ([3]float64, float64, error) {
	if qm != 0 && !h.MagneticCharge {
		return [3]float64{}, 0, em.ErrHypotheticalDisabled
	}
	f, p := em.LorentzGA(em.FieldMV(e, b), em.ElectricQ(q, v).Add(em.MagneticQ(qm, v)))
	return f, p, nil
}
