// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package common

import "math"

// Faraday's law of electrolysis: every molecule of H2 takes two electrons
// through the electrode interface, whatever the voltage that pushed them
// (M. Faraday, Phil. Trans. R. Soc. 124, 77, 1834; Bard & Faulkner §1.3).

// H2Moles is the hydrogen produced by an electrolysis charge q [C] [mol].
func H2Moles(q float64) float64 { return q / (2 * Faraday) }

// GasLitresSTP is the volume [L at 0 °C, 1 atm] of the 2:1 H2 + O2 mixture
// ("HHO") from n moles of hydrogen.
func GasLitresSTP(nH2 float64) float64 { return 1.5 * nH2 * MolarVolSTP * 1e3 }

// Yield is the gas made per joule of electrical input.
type Yield struct {
	ChargeC   float64 // electrolysis charge [C]
	EnergyJ   float64 // electrical energy into the cell [J]
	H2Mol     float64 // hydrogen [mol]
	LitresSTP float64 // H2 + O2 mixture [L, STP]
	// LitresPerKJ is the gas per kilojoule of input; its ceiling at
	// 1.481 V (thermoneutral, no heat from outside) is FaradayCeiling.
	LitresPerKJ float64
	// Efficiency is the higher heating value of the hydrogen made over the
	// electrical input (ΔH·n/E): ≤ 1 for any cell that takes no heat from
	// its surroundings, and ≤ ΔH/ΔG = 1.205 for one that does.
	Efficiency float64
	// VoltsPerElectron is the electrical energy per electron of
	// electrolysis charge, E/q [V]: ≥ 1.229 V for any real cell.
	VoltsPerElectron float64
}

// NewYield computes the yield of a run that passed electrolysis charge q
// with electrical input energy e.
func NewYield(q, e float64) Yield {
	n := H2Moles(q)
	y := Yield{ChargeC: q, EnergyJ: e, H2Mol: n, LitresSTP: GasLitresSTP(n)}
	if e > 0 {
		y.LitresPerKJ = y.LitresSTP / (e / 1e3)
		y.Efficiency = EnthalpyH2O * n / e
		y.VoltsPerElectron = e / q
	} else {
		y.LitresPerKJ, y.Efficiency, y.VoltsPerElectron = math.NaN(), math.NaN(), math.NaN()
	}
	return y
}

// LitresPerKJAt is the gas per kilojoule of a cell that runs at voltage v
// with all its current electrolytic [L/kJ].
func LitresPerKJAt(v float64) float64 { return GasLitresSTP(H2Moles(1e3 / v)) }

// FaradayCeiling is the most gas per kilojoule electrolysis can give with
// no heat drawn from the surroundings (1.481 V per electron pair): 0.1764
// L/kJ of H2 + O2 at STP. With heat supplied, the absolute limit is at
// 1.229 V, 0.2126 L/kJ.
func FaradayCeiling() float64 { return LitresPerKJAt(ThermoneutralVoltage()) }

// GibbsCeiling is the absolute limit at the reversible voltage [L/kJ].
func GibbsCeiling() float64 { return LitresPerKJAt(ReversibleVoltage()) }

// CombustionHHV is the heat [J] returned by burning n moles of hydrogen to
// liquid water (higher heating value).
func CombustionHHV(nH2 float64) float64 { return EnthalpyH2O * nH2 }

// CombustionLHV is the heat [J] when the water leaves as vapour.
func CombustionLHV(nH2 float64) float64 { return LowerHeatingH2 * nH2 }
