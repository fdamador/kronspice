// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import "math"

// Design is one build of FDA's three-stage machine (design diagram in
// viz/design_diagram.png; equations in doc/magnet-motor-kron.md). Every
// value is declared here; the GA moves the ones marked "gene".
type Design struct {
	// Drive motor: Hoffmann's single-phase squirrel-cage motor (Rev. Mod.
	// Phys. 21, 535, 1949; the same values as examples/hoffmann_motor),
	// with an auxiliary winding at 90° through a run capacitor so that it
	// starts and runs by itself.
	Ls, M, Lr  float64 // stator self, stator–rotor mutual, rotor self [H]
	Rs, Rr     float64 // main winding, rotor coil [Ω]
	A, Ra      float64 // aux turns ratio, aux winding resistance [Ω]
	Crun       float64 // run capacitor [F] (gene)
	Vrms, F    float64 // mains [V rms], [Hz]
	Jmotor, Bf float64 // motor rotor inertia [kg·m²], friction [N·m·s]

	// Generator A: 12 NdFeB magnets on a steel rotor, 12 soft-steel teeth
	// each with a pickup coil, coils in series into the load.
	RA, LA float64 // rotor radius, stack length [m]
	Tm     float64 // magnet thickness [m]
	GA     float64 // air gap [m] (gene)
	Nc     float64 // turns per coil (gene)
	RL     float64 // load resistor [Ω] (gene)
	Ecog   float64 // cogging energy factor (slot opening), declared

	// Stage B: two facing rings of 12 magnets, like poles together at
	// θ = PhiB (FDA: bigger magnets, adjustable spacing).
	RB, LB, TB float64 // ring radius, stack length, magnet thickness [m] (genes)
	GB         float64 // spacing between the rings [m] (gene)
	PhiB       float64 // angle of B relative to A on the shaft [rad] (gene)
	BOn        bool    // stage B fitted
	// Cam: the spacing moved with the shaft angle by a cam on the same
	// axle, g(θ) = GB + CamDg·cos 6(θ − CamPsi) (opening as like poles
	// approach is FDA's "adjustable spacing" made automatic).
	CamDg, CamPsi float64

	// Materials, coil build and rotor build (declared; every one is a row
	// of the design file, design.csv).
	Br, MuRec            float64 // magnet remanence [T], recoil permeability (NdFeB N42)
	RhoMag, RhoFe, RhoCu float64 // magnet, steel densities [kg/m³]; copper resistivity [Ω·m]
	ToothFr              float64 // tooth face ÷ pole pitch
	Lc12Fr               float64 // coil inductance swing with tooth alignment ÷ mean
	SlotArea, SlotFill   float64 // slot area for one coil [m²], copper fill factor
	EndTurn              float64 // mean turn length ÷ 2(tooth width + stack length)
	BackIronFr           float64 // steel back-iron ring thickness ÷ magnet thickness
	ShaftR               float64 // shaft (hub) radius [m]
	Spokes               float64 // steel spokes per rotor, hub to back-iron (0 = none)
	SpokeW, SpokeT       float64 // spoke width (tangential), thickness (axial) [m]
}

// Fixed constants. The pole count is FDA's design (12 magnets, 12 teeth,
// 12 coils) and sets the circuit's topology, so it is not a file row.
const (
	Mu0   = 4e-7 * math.Pi
	Poles = 12    // magnets per ring
	PP    = 6     // pole pairs
	Im    = 100.0 // Amperian current of every magnet winding [A] (scales its mutuals; any value)
	Lm0   = 0.1   // magnet winding self-inductance [H] (the current is held; only keeps L(θ) positive definite)
	Rp    = 1e7   // across each magnet winding, so its node has a DC path [Ω]
)

// Default is the design of the diagram, before any evolution.
func Default() Design {
	return Design{
		Ls: 0.25, M: 0.23, Lr: 0.25, Rs: 2, Rr: 3,
		A: 1, Ra: 4, Crun: 20e-6, Vrms: 120, F: 60, Jmotor: 1e-3, Bf: 1e-4,
		RA: 0.04, LA: 0.03, Tm: 0.005, GA: 1e-3, Nc: 30, RL: 1000, Ecog: 0.01,
		RB: 0.04, LB: 0.03, TB: 0.005, GB: 0.010, PhiB: 0, BOn: true,
		Br: 1.30, MuRec: 1.05, RhoMag: 7500, RhoFe: 7850, RhoCu: 1.72e-8,
		ToothFr: 0.8, Lc12Fr: 0.1, SlotArea: 60e-6, SlotFill: 0.4, EndTurn: 1.2,
		BackIronFr: 1, ShaftR: 0.008, Spokes: 0, SpokeW: 0.01, SpokeT: 0.005,
	}
}

// Bgap is A's air-gap flux density: magnet and gap in series.
func (d Design) Bgap() float64 { return d.Br * d.Tm / (d.Tm + d.MuRec*d.GA) }

// ToothArea is one tooth face [m²].
func (d Design) ToothArea() float64 { return 2 * math.Pi * d.RA / Poles * d.ToothFr * d.LA }

// PsiA is the peak flux linkage of one coil [Wb·turn].
func (d Design) PsiA() float64 { return d.Nc * d.Bgap() * d.ToothArea() }

// Lc0 is one coil's mean inductance: N² × the permeance of the magnet
// plus gap path under the tooth.
func (d Design) Lc0() float64 {
	return d.Nc * d.Nc * Mu0 * d.ToothArea() / (d.GA + d.Tm/d.MuRec)
}

// Lc12 is the swing of the coil inductance with tooth alignment (declared
// fraction Lc12Fr of Lc0, 10 % by default).
func (d Design) Lc12() float64 { return d.Lc12Fr * d.Lc0() }

// Rc is one coil's resistance: N turns of mean length EndTurn·2(w + L)
// (+20 % by default), sharing the slot's copper area SlotArea·SlotFill.
func (d Design) Rc() float64 {
	w := 2 * math.Pi * d.RA / Poles * d.ToothFr
	turn := d.EndTurn * 2 * (w + d.LA)
	return d.RhoCu * d.Nc * turn / (d.SlotArea * d.SlotFill / d.Nc)
}

// Wcog is A's cogging energy amplitude [J]: the gap's magnetic energy
// times the declared slot-opening factor.
func (d Design) Wcog() float64 {
	bg := d.Bgap()
	return d.Ecog * bg * bg / (2 * Mu0) * 2 * math.Pi * d.RA * d.LA * d.GA
}

// WB is stage B's interaction energy amplitude [J] at its fundamental
// pole harmonic (two facing magnetized sheets; each harmonic of wave
// number k decays as e^(−k·distance); Furlani 2001 §4.4).
func (d Design) WB() float64 { return d.WBAt(d.GB) }

// WBAt is WB at spacing g.
func (d Design) WBAt(g float64) float64 {
	if !d.BOn {
		return 0
	}
	k := PP / d.RB
	m1 := 4 / math.Pi * d.Br / Mu0
	area := 2 * math.Pi * d.RB * d.LB
	a := 1 - math.Exp(-k*d.TB)
	return area * Mu0 * m1 * m1 / (2 * k) * a * a * math.Exp(-k*g)
}

// Gap is B's spacing at shaft angle θ.
func (d Design) Gap(th float64) float64 { return d.GB + d.CamDg*math.Cos(PP*(th-d.CamPsi)) }

// UB is stage B's interaction energy at shaft angle θ [J]: maximum (like
// poles face) at θ = PhiB.
func (d Design) UB(th float64) float64 { return d.WBAt(d.Gap(th)) * math.Cos(PP*(th-d.PhiB)) }

// ring returns the inertia of a magnet ring of outer radius r, magnet
// thickness t and length l on a steel back-iron ring BackIronFr·t thick,
// carried by Spokes steel bars from the shaft to the back iron [kg·m²].
// (Thin-ring formulas at the mean radius of each part.)
func (d Design) ring(r, t, l float64) float64 {
	tf := d.BackIronFr * t
	rm, rf := r-t/2, r-t-tf/2
	mag := d.RhoMag * 2 * math.Pi * rm * t * l * rm * rm
	fe := d.RhoFe * 2 * math.Pi * rf * tf * l * rf * rf
	r0, r1 := d.ShaftR, r-t-tf
	sp := 0.0
	if d.Spokes > 0 && r1 > r0 {
		sp = d.Spokes * d.RhoFe * d.SpokeW * d.SpokeT * (r1*r1*r1 - r0*r0*r0) / 3
	}
	return mag + fe + sp
}

// J is the inertia of everything on the shaft [kg·m²].
func (d Design) J() float64 {
	j := d.Jmotor + d.ring(d.RA, d.Tm, d.LA)
	if d.BOn {
		j += d.ring(d.RB, d.TB, d.LB)
	}
	return j
}
