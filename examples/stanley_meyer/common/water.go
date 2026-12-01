// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Package common holds the parts shared by the Stanley Meyer patent
// examples (examples/stanley_meyer/*): the water itself, the "water
// capacitor" cell with bare or insulation-coated electrodes, electrolysis
// by Faraday's law with its thermodynamic floor, and the energy of the gas
// when it is burned.
//
// Every number here is either a physical constant with its source, or a
// declared material value with the range it was taken from. The cell model
// is standard electrochemistry: a lossy dielectric (the water) between two
// electrodes, each electrode face an interface where electrolysis happens
// (bare) or a thin insulator (coated). Meyer's claims are tested against
// it in the examples; nothing in this package assumes them.
package common

import "fmt"

// Physical constants (CODATA 2018 exact or recommended values; NIST
// Chemistry WebBook and CRC Handbook for water at 25 °C, 1 atm).
const (
	Eps0        = 8.8541878128e-12 // vacuum permittivity [F/m]
	Faraday     = 96485.33212      // Faraday constant [C/mol]
	MolarVolSTP = 22.414e-3        // ideal-gas molar volume at 0 °C, 101.325 kPa [m³/mol]
	// GibbsH2O is ΔG of H2O(l) → H2 + ½O2 at 25 °C [J/mol]: the least
	// electrical work that splits water, E_rev = ΔG/2F = 1.229 V.
	GibbsH2O = 237.13e3
	// EnthalpyH2O is ΔH of the same reaction [J/mol]: the higher heating
	// value of hydrogen, returned when the gas is burned back to liquid
	// water; E_tn = ΔH/2F = 1.481 V (thermoneutral voltage).
	EnthalpyH2O = 285.83e3
	// LowerHeatingH2 is the heat when the product water leaves as vapour
	// (lower heating value) [J/mol].
	LowerHeatingH2 = 241.83e3
)

// ReversibleVoltage is the open-circuit (Gibbs) voltage of a water cell, ΔG/2F [V].
func ReversibleVoltage() float64 { return GibbsH2O / (2 * Faraday) }

// ThermoneutralVoltage is ΔH/2F [V]: below it a cell draws heat from its
// surroundings, above it it heats them.
func ThermoneutralVoltage() float64 { return EnthalpyH2O / (2 * Faraday) }

// Water is a grade of water as the cell's dielectric and conductor.
type Water struct {
	Name string
	// EpsR is the static relative permittivity at 25 °C: 78.4 (CRC
	// Handbook; Meyer quotes 78.54 from the 68th edition). It falls to
	// about 5 above ~20 GHz (Debye τ ≈ 8.3 ps, em/dispersion.go), far
	// above any frequency in Meyer's circuits, so the static value holds.
	EpsR float64
	// Sigma is the conductivity [S/m].
	Sigma float64
	Note  string
}

// The grades of water used in the examples. Conductivities: ultrapure
// water is 0.055 µS/cm (18.2 MΩ·cm, ASTM D1193 type I, set by water's own
// ionization); laboratory distilled water is typically 0.5–3 µS/cm (1 is
// used); tap water ranges about 50–800 µS/cm (USGS, "Specific conductance";
// 500 is used). Meyer specifies natural water with no electrolyte added
// (US 4,936,961; US 4,798,661 "natural water").
var (
	Ultrapure = Water{"ultrapure (18.2 MΩ·cm)", 78.4, 5.5e-6, "ASTM D1193 type I"}
	Distilled = Water{"distilled (1 µS/cm)", 78.4, 1e-4, "declared, lab distilled 0.5–3 µS/cm"}
	Tap       = Water{"tap (500 µS/cm)", 78.4, 0.05, "declared, USGS tap 50–800 µS/cm"}
)

// Grades lists the waters in order of rising conductivity.
func Grades() []Water { return []Water{Ultrapure, Distilled, Tap} }

// Rho is the resistivity [Ω·m].
func (w Water) Rho() float64 { return 1 / w.Sigma }

// RelaxationTime is the charge relaxation (Maxwell) time ε/σ [s]: at
// frequencies well above 1/(2π·τ) the water acts as a capacitor, well below
// as a resistor. It does not depend on the cell's shape.
func (w Water) RelaxationTime() float64 { return w.EpsR * Eps0 / w.Sigma }

// CrossoverHz is 1/(2π·τ), where the water's conduction and displacement
// currents are equal [Hz].
func (w Water) CrossoverHz() float64 { return 1 / (2 * 3.141592653589793 * w.RelaxationTime()) }

func (w Water) String() string {
	return fmt.Sprintf("%s: σ = %.3g S/m, ε/σ = %.3g s", w.Name, w.Sigma, w.RelaxationTime())
}
