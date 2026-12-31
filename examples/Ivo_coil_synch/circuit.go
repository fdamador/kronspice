// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"math/cmplx"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
)

// Source resistances (declared): bridge switches and wiring [Ω].
const (
	RsrcH = 0.5
	RsrcL = 0.02
)

// Design is one machine. F, CS and RL can be set by Tune and Match.
type Design struct {
	NO  int     // output coil turns
	NS  int     // turns of each series bifilar coil (both strands together, even)
	NP  int     // HV coil turns per strand
	Gap float64 // radial distance output coil → HV coil [m]
	HV  HVWinding
	Air bool    // comparison only: everything in air instead of degassed oil
	RL  float64 // load [Ω]
	CO  float64 // capacitor across the load; 0 = none, as drawn [F]
	F   float64 // common drive frequency [Hz]
	CS  float64 // series capacitor of each half-bridge [F]

	VH    float64 // HV drive, peak fundamental at the Tesla primary [V]
	VB    float64 // low-voltage drive, peak fundamental of each half-bridge [V]
	Phase float64 // phase of the HV drive relative to half-bridge A [deg]
	Anti  bool    // half-bridge B in antiphase to A
	Hold  bool    // Operate keeps F (half-bridges alone: no HV resonance to follow)

	// Coupling switches used to separate the two mechanisms.
	NoHVElectric, NoHVMagnetic, NoSElectric bool
}

// RP is the HV coil's radius.
func (d Design) RP() float64 { return RO + d.Gap }

// sources turns drives into the element values of the three sources.
type drives struct{ h, a, b complex128 }

func (d Design) drives() drives {
	b := complex(d.VB, 0)
	if d.Anti {
		b = -b
	}
	return drives{cmplx.Rect(d.VH, d.Phase*math.Pi/180), complex(d.VB, 0), b}
}

// strand nodes: coil, strand, height index 0 (bottom) … Slices (top).
func (d Design) node(coil string, strand, k int) string {
	switch {
	case coil == "O" && k == 0:
		return "0"
	case coil == "O" && k == Slices:
		return "out"
	case coil == "P" && k == Slices:
		return "top"
	case coil == "P" && k == 0 && d.HV != ParallelOpposed:
		return "pbot"
	case (coil == "A" || coil == "B") && strand == 0 && k == Slices:
		return "in" + coil
	case (coil == "A" || coil == "B") && strand == 0 && k == 0,
		(coil == "A" || coil == "B") && strand == 1 && k == Slices:
		return "j" + coil // end of strand 1 joined to the start of strand 2
	case (coil == "A" || coil == "B") && k == 0:
		return "0"
	}
	return fmt.Sprintf("%s%d_%d", coil, strand+1, k)
}

// build makes the coils, couplings and load; src adds the three supplies to
// nodes hs, sa, sb (behind their source resistances).
func (d Design) build(st *Stack, title string, src func(b *circuit.Builder)) (*circuit.Circuit, error) {
	b := circuit.NewBuilder(title)
	src(b)

	// Tesla transformer: untuned primary, secondary with self-capacitance.
	t := teslaCoil
	b.Inductor("LPRI", "hs", "hp", t.Lp)
	b.Resistor("RPRI", "hp", "0", t.RpDC*skin(PriWire, d.F))
	b.Inductor("LSEC", "sec", "ss", t.Ls)
	b.Resistor("RSEC", "ss", "0", t.RsDC*skin(SecWire, d.F))
	b.Capacitor("CSEC", "sec", "0", d.eps()*t.Cs)
	b.Mutual("KT", "LPRI", "LSEC", t.M/math.Sqrt(t.Lp*t.Ls))
	b.VoltageSource("VAMP", "sec", "top", 0) // ammeter: current into the HV coil

	// Series capacitors of the half-bridges.
	b.Capacitor("CSA", "sa", "inA", d.CS)
	b.Capacitor("CSB", "sb", "inB", d.CS)

	// Sections: reference current chosen so every circulation is positive
	// and every K is positive (the dot convention).
	for _, s := range st.Sec {
		hi, lo := d.node(s.coil, s.strand, s.slice+1), d.node(s.coil, s.strand, s.slice)
		if s.sign < 0 {
			hi, lo = lo, hi
		}
		mid := "m" + s.name()
		b.Inductor("L"+s.name(), hi, mid, st.M[st.idx(s)][st.idx(s)])
		b.Resistor("R"+s.name(), mid, lo, s.r*skin(s.width, d.F))
	}
	k := 0
	for i := range st.Sec {
		for j := i + 1; j < len(st.Sec); j++ {
			p, q := st.Sec[i], st.Sec[j]
			if d.NoHVMagnetic && (p.coil == "P") != (q.coil == "P") {
				continue
			}
			b.Mutual(fmt.Sprintf("K%d", k), "L"+p.name(), "L"+q.name(), st.M[i][j]/math.Sqrt(st.M[i][i]*st.M[j][j]))
			k++
		}
	}

	// Capacitances between nested coils, slice by slice, shared between the
	// strands and split half to each end of the slice.
	h := Height / Slices
	nc := 0
	addC := func(n1, n2 string, c float64) {
		if n1 != n2 && c > 0 {
			b.Capacitor(fmt.Sprintf("C%d", nc), n1, n2, c)
			if !d.Air { // dielectric loss as a conductance ωC·tan δ at the drive frequency
				b.Resistor(fmt.Sprintf("G%d", nc), n1, n2, 1/(2*math.Pi*d.F*c*TanDelta))
			}
			nc++
		}
	}
	between := func(p string, np int, q string, nq int, c float64) {
		c /= float64(np * nq)
		for s := 0; s < Slices; s++ {
			for i := 0; i < np; i++ {
				for e := 0; e < 2; e++ {
					if q == "" {
						addC(d.node(p, i, s+e), "0", c/2)
						continue
					}
					for j := 0; j < nq; j++ {
						addC(d.node(p, i, s+e), d.node(q, j, s+e), c/2)
					}
				}
			}
		}
	}
	between("A", 2, "B", 2, d.eps()*coax(RA, RB, h))
	if !d.NoSElectric {
		between("B", 2, "O", 1, d.eps()*coax(RB, RO, h))
	}
	if !d.NoHVElectric {
		between("O", 1, "P", 2, d.CGap()/Slices)
	}
	if !d.NoHVElectric && !d.NoSElectric {
		// What the output coil lets through as a shield between the two.
		between("B", 2, "P", 2, d.CLeak()/Slices)
	}
	between("P", 2, "", 1, d.eps()*coax(d.RP(), CanOver*d.RP(), h))
	// Between the two strands of a series bifilar coil: two-wire formula,
	// one neighbour gap per turn.
	for _, c := range []struct {
		n string
		r float64
	}{{"A", RA}, {"B", RB}} {
		pitch := Height / float64(d.NS)
		ct := math.Pi * em.Eps0 * d.eps() * 2 * math.Pi * c.r / math.Acosh(math.Max(pitch/WireS, 1.05))
		for s := 0; s < Slices; s++ {
			for e := 0; e < 2; e++ {
				addC(d.node(c.n, 0, s+e), d.node(c.n, 1, s+e), ct*float64(d.NS)/Slices/2)
			}
		}
	}
	b.Resistor("RLOAD", "out", "0", d.RL)
	if d.CO > 0 {
		b.Capacitor("CO", "out", "0", d.CO)
	}
	return b.Build()
}

func (st *Stack) idx(s section) int {
	for i, q := range st.Sec {
		if q.coil == s.coil && q.strand == s.strand && q.slice == s.slice {
			return i
		}
	}
	return -1
}

// BuildAC is the machine with sinusoidal drives (the bridges' fundamentals).
func (d Design) BuildAC(st *Stack, v drives) (*circuit.Circuit, error) {
	return d.build(st, "Ivo_coil_synch: Tesla HV coil and series bifilar coils on one output coil", func(b *circuit.Builder) {
		add := func(name, n string, x complex128) {
			b.Add(circuit.Element{Name: name, Kind: circuit.VoltageSource, ACMag: cmplx.Abs(x), ACPhase: cmplx.Phase(x) * 180 / math.Pi}, n, "0")
		}
		add("VH", "eh", v.h)
		add("VA", "ea", v.a)
		add("VB", "eb", v.b)
		b.Resistor("RSH", "eh", "hs", RsrcH)
		b.Resistor("RSA", "ea", "sa", RsrcL)
		b.Resistor("RSB", "eb", "sb", RsrcL)
	})
}

// solve runs kronspice's AC analysis at one frequency.
func (d Design) solve(st *Stack, v drives) (*State, error) {
	c, err := d.BuildAC(st, v)
	if err != nil {
		return nil, err
	}
	r, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 1, FStart: d.F, FStop: d.F}, analysis.Options{})
	if err != nil {
		return nil, err
	}
	s := &State{D: d, V: map[string]complex128{}, I: map[string]complex128{}, Drive: v}
	for i, n := range r.NodeNames {
		if i > 0 {
			s.V[n] = r.V[i][0]
		}
	}
	for i, n := range r.ElementNames {
		s.I[n] = r.I[i][0]
	}
	s.Residual = r.Ledger.MaxRelativeResidual
	s.Inflow, s.Diss = r.Ledger.Inflow[0], r.Ledger.Dissipation[0]
	return s, nil
}
