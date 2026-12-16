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
}

// Material and geometry constants (declared).
const (
	Br      = 1.30 // NdFeB N42 remanence [T]
	MuRec   = 1.05 // recoil permeability
	Mu0     = 4e-7 * math.Pi
	RhoMag  = 7500.0 // NdFeB density [kg/m³]
	RhoFe   = 7850.0 // steel [kg/m³]
	RhoCu   = 1.72e-8
	Poles   = 12          // magnets per ring
	PP      = 6           // pole pairs
	ToothFr = 0.8         // tooth face / pole pitch
	SlotCu  = 60e-6 * 0.4 // copper area per slot [m²] (60 mm², fill 0.4)
	Im      = 100.0       // Amperian current of every magnet winding [A] (scales its mutuals; any value)
	Lm0     = 0.1         // magnet winding self-inductance [H] (the current is held; only keeps L(θ) positive definite)
	Rp      = 1e7         // across each magnet winding, so its node has a DC path [Ω]
)

// Default is the design of the diagram, before any evolution.
func Default() Design {
	return Design{
		Ls: 0.25, M: 0.23, Lr: 0.25, Rs: 2, Rr: 3,
		A: 1, Ra: 4, Crun: 20e-6, Vrms: 120, F: 60, Jmotor: 1e-3, Bf: 1e-4,
		RA: 0.04, LA: 0.03, Tm: 0.005, GA: 1e-3, Nc: 30, RL: 1000, Ecog: 0.01,
		RB: 0.04, LB: 0.03, TB: 0.005, GB: 0.010, PhiB: 0, BOn: true,
	}
}

// Bgap is A's air-gap flux density: magnet and gap in series.
func (d Design) Bgap() float64 { return Br * d.Tm / (d.Tm + MuRec*d.GA) }

// ToothArea is one tooth face [m²].
func (d Design) ToothArea() float64 { return 2 * math.Pi * d.RA / Poles * ToothFr * d.LA }

// PsiA is the peak flux linkage of one coil [Wb·turn].
func (d Design) PsiA() float64 { return d.Nc * d.Bgap() * d.ToothArea() }

// Lc0 is one coil's mean inductance: N² × the permeance of the magnet
// plus gap path under the tooth.
func (d Design) Lc0() float64 {
	return d.Nc * d.Nc * Mu0 * d.ToothArea() / (d.GA + d.Tm/MuRec)
}

// Lc12 is the swing of the coil inductance with tooth alignment (declared
// 10 % of Lc0).
func (d Design) Lc12() float64 { return 0.1 * d.Lc0() }

// Rc is one coil's resistance: N turns of mean length 2(w + L) + 20 %, in
// a slot of fixed copper area.
func (d Design) Rc() float64 {
	w := 2 * math.Pi * d.RA / Poles * ToothFr
	turn := 1.2 * 2 * (w + d.LA)
	return RhoCu * d.Nc * turn / (SlotCu / d.Nc)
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
	m1 := 4 / math.Pi * Br / Mu0
	area := 2 * math.Pi * d.RB * d.LB
	a := 1 - math.Exp(-k*d.TB)
	return area * Mu0 * m1 * m1 / (2 * k) * a * a * math.Exp(-k*g)
}

// Gap is B's spacing at shaft angle θ.
func (d Design) Gap(th float64) float64 { return d.GB + d.CamDg*math.Cos(PP*(th-d.CamPsi)) }

// UB is stage B's interaction energy at shaft angle θ [J]: maximum (like
// poles face) at θ = PhiB.
func (d Design) UB(th float64) float64 { return d.WBAt(d.Gap(th)) * math.Cos(PP*(th-d.PhiB)) }

// ring returns the inertia of a magnet ring of radius r, thickness t and
// length l on a steel back-iron ring as thick as the magnets (spokes
// neglected) [kg·m²].
func ring(r, t, l float64) float64 {
	rm, rf := r-t/2, r-3*t/2
	mag := RhoMag * 2 * math.Pi * rm * t * l * rm * rm
	fe := RhoFe * 2 * math.Pi * rf * t * l * rf * rf
	return mag + fe
}

// J is the inertia of everything on the shaft [kg·m²].
func (d Design) J() float64 {
	j := d.Jmotor + ring(d.RA, d.Tm, d.LA)
	if d.BOn {
		j += ring(d.RB, d.TB, d.LB)
	}
	return j
}
