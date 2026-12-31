// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"

	"github.com/fdamador/kronspice/em"
)

// Fixed construction (declared). The coils are coaxial and equally long,
// from the axis outwards: series bifilar coils A and B, the output coil,
// the parallel bifilar high-voltage coil, a grounded can.
const (
	Height  = 0.200 // winding length of every coil in the stack [m]
	Slices  = 5     // axial slices; one section per strand and slice
	RA      = 25e-3 // series bifilar coil A, radius [m]
	RB      = 30e-3 // series bifilar coil B, over A [m]
	RO      = 45e-3 // output coil [m]
	CanOver = 2.0   // grounded surroundings at CanOver × the HV coil's radius

	WireS   = 3.0e-3 // series bifilar conductor [m]
	WireO   = 1.5e-3 // output coil conductor [m]
	Ribbon  = 0.8    // HV coil: ribbon width over the spacing of neighbouring ribbons
	RibbonT = 0.2e-3 // HV ribbon thickness [m]

	// Tesla secondary: its own former, away from the stack (no magnetic
	// coupling to it), base grounded, primary round the base.
	SecR     = 50e-3
	SecWire  = 0.5e-3
	SecPitch = 0.55e-3
	SecTurns = 700
	PriR     = 70e-3
	PriWire  = 3.0e-3
	PriPitch = 6.0e-3
	PriTurns = 8

	RhoCu     = 1.72e-8 // copper at 20 °C [Ω·m]
	Proximity = 2.0     // AC resistance over the isolated-wire skin value (declared, 1.5–3 for close windings)
)

// HVWinding is the connection of the high-voltage top-load coil.
type HVWinding int

const (
	ParallelSame    HVWinding = iota // two strands wound the same way, joined at both ends (standard parallel bifilar)
	ParallelOpposed                  // two strands wound opposite ways, joined at the top, bottom ends open
	OpposedClosed                    // opposed strands joined at both ends: a closed loop for the coils' flux
)

func (w HVWinding) String() string {
	return [...]string{"parallel, same direction", "parallel, opposed, bottom open", "parallel, opposed, bottom joined"}[w]
}

// filament is one coaxial circular turn; a is the equivalent wire radius.
type filament struct{ r, z, a float64 }

// section is the part of one strand inside one axial slice. Its inductor
// runs between the strand's nodes at the slice's top and bottom.
type section struct {
	coil   string // "A", "B", "O", "P"
	strand int
	slice  int
	sign   float64 // sense of circulation for a current flowing downwards
	turns  []filament
	r      float64 // resistance at 1 Hz-independent DC [Ω]
	width  float64 // conductor dimension that sets the skin factor [m]
}

func (s section) name() string {
	return s.coil + string(rune('1'+s.strand)) + "_" + string(rune('0'+s.slice))
}

// strandTurns lays n turns of strand k out of m interleaved strands evenly
// over the height, and shares them among the slices.
func strandTurns(r, a float64, n, k, m int) [][]filament {
	out := make([][]filament, Slices)
	for t := 0; t < n; t++ {
		u := (float64(m*t+k) + 0.5) / float64(m*n)
		s := min(int(u*Slices), Slices-1)
		out[s] = append(out[s], filament{r, u * Height, a})
	}
	return out
}

// mutual is the inductance between two sets of turns for currents
// circulating the same way: Maxwell's coaxial circles (Treatise art. 701);
// a turn with itself is μ0 r (ln(8r/a) − 2) (Rosa & Grover 1912).
func mutual(p, q []filament) float64 {
	m := 0.0
	for _, x := range p {
		for _, y := range q {
			if x.r == y.r && x.z == y.z {
				m += em.Mu0 * x.r * (math.Log(8*x.r/x.a) - 2)
			} else {
				m += em.MutualCircles(x.r, y.r, math.Abs(x.z-y.z))
			}
		}
	}
	return m
}

// skin is the resistance factor for a round wire of diameter d at f:
// max(1, d/4δ) (Terman 1943) times the declared proximity factor.
func skin(d, f float64) float64 {
	delta := math.Sqrt(RhoCu / (math.Pi * f * em.Mu0))
	return Proximity * math.Max(1, d/(4*delta))
}

// coax is the capacitance of a length h between coaxial cylinders.
func coax(a, b, h float64) float64 { return 2 * math.Pi * em.Eps0 * h / math.Log(b/a) }

// Stack is the geometry-derived network of the four nested coils.
type Stack struct {
	Sec []section
	M   [][]float64 // section inductances, all positive (circulation the same way) [H]
}

// NewStack builds the sections and their inductance matrix.
func NewStack(d Design) *Stack {
	st := &Stack{}
	add := func(coil string, r, a, area, width float64, n, m int, sign func(k int) float64) {
		for k := 0; k < m; k++ {
			for s, ts := range strandTurns(r, a, n, k, m) {
				st.Sec = append(st.Sec, section{coil: coil, strand: k, slice: s, sign: sign(k), turns: ts,
					r: RhoCu * float64(len(ts)) * 2 * math.Pi * r / area, width: width})
			}
		}
	}
	same := func(int) float64 { return 1 }
	areaS, areaO := math.Pi*WireS*WireS/4, math.Pi*WireO*WireO/4
	add("A", RA, WireS/2, areaS, WireS, d.NS/2, 2, same)
	add("B", RB, WireS/2, areaS, WireS, d.NS/2, 2, same)
	add("O", RO, WireO/2, areaO, WireO, d.NO, 1, same)
	w := Ribbon * Height / float64(2*d.NP)
	// A thin strip of width w has the external inductance of a round wire of
	// radius w/4 (Grover 1946); its thickness is about one skin depth.
	add("P", d.RP(), w/4, w*RibbonT, RibbonT, d.NP, 2, func(k int) float64 {
		if k == 1 && d.HV != ParallelSame {
			return -1
		}
		return 1
	})
	n := len(st.Sec)
	st.M = make([][]float64, n)
	for i := range st.M {
		st.M[i] = make([]float64, n)
	}
	for i := range st.Sec {
		for j := i; j < n; j++ {
			m := mutual(st.Sec[i].turns, st.Sec[j].turns)
			st.M[i][j], st.M[j][i] = m, m
		}
	}
	return st
}

// helix is a plain solenoid (the Tesla transformer's windings).
func helix(r, wire, pitch, z0 float64, n int) []filament {
	out := make([]filament, n)
	for i := range out {
		out[i] = filament{r, z0 + float64(i)*pitch, wire / 2}
	}
	return out
}

// tesla holds the Tesla transformer's lumped values. The secondary is long
// but its wire (220 m) is about λ/7 at the drive frequency (λ in oil), so it is lumped as its
// low-frequency inductance and Medhurst's self-capacitance (the pair
// Medhurst measured for grounded solenoids).
type tesla struct {
	Ls, Lp, M, Cs, RsDC, RpDC float64 // Cs in vacuum
}

var teslaCoil = newTesla(SecTurns, SecPitch)

// newTesla is the transformer with n secondary turns at a pitch.
func newTesla(n int, pitch float64) tesla {
	s := helix(SecR, SecWire, pitch, 0, n)
	N := float64(n)
	p := helix(PriR, PriWire, PriPitch, 0, PriTurns)
	var t tesla
	// Uniform helix: every pair at offset d occurs n − d times.
	t.Ls = N * em.Mu0 * SecR * (math.Log(16*SecR/SecWire) - 2)
	for d := 1; d < n; d++ {
		t.Ls += 2 * float64(n-d) * em.MutualCircles(SecR, SecR, float64(d)*pitch)
	}
	t.Lp, t.M = mutual(p, p), mutual(p, s)
	D := 2 * SecR
	x := N * pitch / D
	t.Cs = 1e-10 * D * (0.1126*x + 0.08 + 0.27/math.Sqrt(x)) // Medhurst 1947, Knight's fit
	t.RsDC = RhoCu * N * 2 * math.Pi * SecR / (math.Pi * SecWire * SecWire / 4)
	t.RpDC = RhoCu * PriTurns * 2 * math.Pi * PriR / (math.Pi * PriWire * PriWire / 4)
	return t
}
