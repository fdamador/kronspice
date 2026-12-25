// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package squeeze

import "math"

// Base is the study's declared short tube (examples/plasma_flux): sizes, bank and seed field are Claude's
// choices, not the user's. 20 kJ is one second of the ship's 20 kW.
func Base(g Gas) Tube {
	return Tube{Gas: g, Fill: 10 * Torr, R0: .05, Rw: .07, Len: .1, B0: .5, C: 100e-6, V0: 20e3, Le: 50e-9, Re: 3e-3,
		T0: 12000, Skin: .1, Gamma: 5. / 3, Gap: .1, MaxCR: 10}
}

// AsShock turns the tube's drive into the spark's heat, delivered over the
// bank's first half-swing. 1.2 is declared for ionizing argon, 5/3 is the
// most any gas can give.
func (t Tube) AsShock() Tube {
	t.Drive, t.Feed = Shock, math.Pi*math.Sqrt(t.Le*t.C)
	if t.Gas.Name == "argon" {
		t.Gamma = 1.2
	}
	return t
}

// Stretch makes the tube k times longer with every voltage k times higher at
// the same current, so the squeeze is the same slice by slice.
func (t Tube) Stretch(k float64) Tube {
	t.Len, t.V0, t.C, t.Le, t.Re = t.Len*k, t.V0*k, t.C/k, t.Le*k, t.Re*k
	return t
}

const RhoCu = 1.72e-8 // copper [Ω·m]

// CoreL is the pickup's own one-turn inductance, taken as long.
func (t Tube) CoreL(a float64) float64 { return Mu0 * math.Pi * a * a / t.Len }

// SeedCoil is the energy of the seed coil's field over the whole bore out to
// 1 cm beyond the return rods [J]. It is counted as spent each shot.
func (t Tube) SeedCoil() float64 {
	r := t.Rw + .01
	return t.B0 * t.B0 / (2 * Mu0) * math.Pi * r * r * t.Len
}

// Spent is what a shot takes from the ship's supply if nothing is recovered.
func (t Tube) Spent() float64 { return t.Bank() + t.SeedCoil() }

// Left is what is still in the bank and its circuit when the pickup is done.
func (t Tube) Left(r Result) float64 {
	return .5*t.C*r.End[sV]*r.End[sV] + .5*r.End[sLam]*r.End[sLam]/t.L(r.End[sR])
}

// What a run's energy had become by its end [J]: heat in the shell, light,
// heat in the leads and in the pickup's copper.
func (r Result) Heat() float64     { return r.End[sU] }
func (r Result) Light() float64    { return r.End[eRad] }
func (r Result) LeadHeat() float64 { return r.End[eRe] }
func (r Result) CoreHeat() float64 { return r.End[eCu] }
