// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
	"strings"
)

// State is one sinusoidal steady state; phasors are peak values.
type State struct {
	D            Design
	V, I         map[string]complex128 // node voltages, element currents n+ → n−
	Drive        drives
	Residual     float64 // ledger residual (direct solves only)
	Inflow, Diss float64 // ledger rows (direct solves only) [W]
}

// combine is the superposition a·x + b·y of two states of one circuit.
func combine(d Design, x *State, a complex128, y *State, b complex128) *State {
	s := &State{D: d, V: map[string]complex128{}, I: map[string]complex128{},
		Drive: drives{a*x.Drive.h + b*y.Drive.h, a*x.Drive.a + b*y.Drive.a, a*x.Drive.b + b*y.Drive.b}}
	for k, v := range x.V {
		s.V[k] = a*v + b*y.V[k]
	}
	for k, v := range x.I {
		s.I[k] = a*v + b*y.I[k]
	}
	return s
}

const rt2 = math.Sqrt2

// Volts, Amps and Watts at the load (rms, rms, mean).
func (s *State) Volts() float64 { return cmplx.Abs(s.V["out"]) / rt2 }
func (s *State) Amps() float64  { return s.Volts() / s.D.RL }
func (s *State) Watts() float64 { return s.Volts() * s.Amps() }

func power(v, i complex128) float64 { return real(v*cmplx.Conj(i)) / 2 }

// PH and PL are the powers delivered by the HV drive and by the two
// half-bridges [W].
func (s *State) PH() float64 { return -power(s.Drive.h, s.cur("VH")) }
func (s *State) PL() float64 {
	return -power(s.Drive.a, s.cur("VA")) - power(s.Drive.b, s.cur("VB"))
}

func (s *State) cur(name string) complex128 {
	if v, ok := s.I[name]; ok {
		return v
	}
	return s.I[strings.ToLower(name)]
}

// coilAmps is the largest rms current in any section of a coil.
func (s *State) coilAmps(coil string) float64 {
	m := 0.0
	for k, v := range s.I {
		if len(k) == 5 && strings.EqualFold(k[:2], "L"+coil) {
			m = math.Max(m, cmplx.Abs(v)/rt2)
		}
	}
	return m
}

// VTop is the peak voltage of the HV coil; Field the peak electric field at
// the output coil's surface, between coaxial cylinders, at whichever end of
// the output coil it is larger [V/m].
func (s *State) VTop() float64 { return cmplx.Abs(s.V["top"]) }
func (s *State) Field() float64 {
	v := math.Max(s.VTop(), cmplx.Abs(s.V["top"]-s.V["out"]))
	return v / (RO * math.Log(s.D.RP()/RO))
}

// ZTop is the impedance the Tesla secondary sees looking into the HV coil.
func (s *State) ZTop() complex128 { return s.V["top"] / s.cur("VAMP") }

// The whole arrangement is immersed in vacuum-degassed transformer oil, with
// no air left in the windings (user, 2026-12-30). Declared oil values:
// permittivity 2.2, loss factor 1e-3, and a rated peak field of 8 kV/mm,
// about a third of the 25 kV/mm that degassed oil holds in a standard
// 2.5 mm test gap at mains frequency (long gaps and RF hold less). One
// trapped bubble would see 2.2 times the field at an eighth of the strength,
// which is why the air has to come out.
const (
	EpsOil   = 2.2
	TanDelta = 1e-3
	EOil     = 8e6   // [V/m]
	EAir     = 1.5e6 // half the 3 kV/mm of air
)

func (d Design) eps() float64 {
	if d.Air {
		return 1
	}
	return EpsOil
}

// ERated is the rated peak field of the medium [V/m].
func (d Design) ERated() float64 {
	if d.Air {
		return EAir
	}
	return EOil
}

// CGap is the capacitance between the output coil and the HV coil.
func (d Design) CGap() float64 { return d.eps() * coax(RO, d.RP(), Height) }

// VRated is the HV coil's peak voltage at the rated field for this gap.
func (d Design) VRated() float64 { return d.ERated() * RO * math.Log(d.RP()/RO) }

// MaxInjected is the peak current that can cross the gap at the rated field:
// ωC·V = ω·ε·(2πR_O·H)·E. The gap cancels.
func (d Design) MaxInjected() float64 { return 2 * math.Pi * d.F * d.CGap() * d.VRated() }

// Pair is the response to each drive alone at 1 V: the HV drive (half-
// bridges held at 0 V) and the half-bridges (HV drive held at 0 V).
type Pair struct {
	D    Design
	H, L *State
}

// At is the state for the design's own drive amplitudes and phase.
func (p *Pair) At(d Design) *State {
	return combine(d, p.H, d.drives().h, p.L, complex(d.VB, 0))
}

// BestPhase is the HV drive's phase that brings the two load currents into
// step [deg].
func (p *Pair) BestPhase() float64 {
	return math.Mod((cmplx.Phase(p.L.V["out"])-cmplx.Phase(p.H.V["out"]))*180/math.Pi+720, 360)
}

// Source is what the load sees: impedance and each drive's open-circuit
// voltage and short-circuit current per volt of drive.
type Source struct {
	Z          complex128
	VocH, VocL complex128
	IscH, IscL complex128
}

// Thevenin measures the source at the load terminals by opening and
// shorting them (CLAUDE.md §3c, open-circuit voltage and short-circuit
// current at every pair).
func (d Design) Thevenin(st *Stack) (Source, error) {
	const open, short = 1e9, 1e-4
	var s Source
	o, c := d, d
	o.RL, c.RL = open, short
	n, err := d.Net(st)
	if err != nil {
		return s, err
	}
	po, err := n.units(o)
	if err != nil {
		return s, err
	}
	pc, err := n.units(c)
	if err != nil {
		return s, err
	}
	s.VocH, s.VocL = po.H.V["out"], po.L.V["out"]
	s.IscH, s.IscL = pc.H.V["out"]/short, pc.L.V["out"]/short
	s.Z = s.VocL/s.IscL - short
	return s, nil
}
