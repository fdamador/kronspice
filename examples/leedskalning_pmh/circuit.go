// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/output"
)

const (
	mu0  = 4e-7 * math.Pi
	inch = 0.0254
	// nRef is the turn count every magnetic element is referred to, so that
	// their "voltages" and "currents" have the size of the coil's.
	nRef = 3000.0
)

// Steel is a Jiles–Atherton parameter set.
type Steel struct{ Ms, A, K, C, Alpha float64 }

// Mild is the set of Jiles & Atherton 1986 (J. Magn. Magn. Mater. 61, 48)
// used by the core element's own tests. The booklet says only "iron or soft
// steel"; the pinning constant K is swept in main.go.
var Mild = Steel{1.6e6, 1100, 400, 0.2, 1.6e-3}

// Holder is Leedskalnin's perpetual motion holder. From the booklet: U of
// 1.5 in round bar, prongs 12 in, 3 in between them; two 6 in spools of 1500
// turns of AWG 16; bar 1.5 in square, 6 in long; 6–8 V blue-bead radio bulb.
// The rest is declared here.
type Holder struct {
	Au, Lu float64 // U: section and mean path
	Ak, Lk float64 // bar: section and path between prong centres
	N      float64 // turns of each coil
	RC     float64 // each coil, Ω
	Open   bool    // coils joined once, the battery across the two wires left; else a closed loop
	PL     float64 // leakage permeance between the prongs, H
	Sigma  float64 // steel conductivity, S/m
	Solid  bool    // solid bar (eddy currents in it too); laminated otherwise
	U, Bar Steel
	G0     float64 // gap left in each joint when the bar lies even, m
	GOpen  float64 // each gap with the bar pulled off, m
	Speed  float64 // pull-off speed, m/s
	VB, RB float64 // battery
	RL     float64 // bulb, Ω (fixed in the circuit; the twin heats it)
}

// CoilOhms is the resistance of one spool: n turns wound in layers on a
// spool of the given inner diameter and length.
func CoilOhms(n, inner, length, bare, covered float64) float64 {
	layers := n * covered / length
	mean := inner + layers*covered*math.Sqrt(3)/2 // nested layers
	return n * math.Pi * mean * 1.724e-8 / (math.Pi / 4 * bare * bare)
}

// Turns is the turn count that the current at the battery's terminals goes
// round the iron.
func (h Holder) Turns() float64 {
	if h.Open {
		return 2 * h.N
	}
	return h.N
}

// Ohms is the coils' resistance between the battery's terminals.
func (h Holder) Ohms() float64 {
	if h.Open {
		return 2 * h.RC
	}
	return h.RC / 2
}

// AsBuilt is the booklet's holder with the declared values.
func AsBuilt() Holder {
	d := 1.5 * inch
	centre := 3*inch + d
	leg := 12 * inch
	return Holder{
		Au: math.Pi / 4 * d * d, Lu: 2*leg + math.Pi/2*centre,
		Ak: d * d, Lk: centre,
		N: 1500, RC: CoilOhms(1500, 1.6*inch, 6*inch, 1.291e-3, 1.45e-3),
		// two parallel round bars, πμ0/acosh(s/d) per metre; the MMF between
		// the prongs falls from the open ends to the bend, so half the length
		PL:    math.Pi * mu0 / math.Acosh(centre/d) * leg / 2,
		Sigma: 6e6, U: Mild, Bar: Mild,
		G0: 25e-6, GOpen: 0.1, Speed: 1,
		VB: 9, RB: 1.7, RL: 12, // small alkaline 9 V battery across the two joints of the coils
	}
}

// REddy is the resistance that a solid bar's eddy currents put across nRef
// turns. A round bar's slowest flux mode decays with τ = μσr²/2.405², and one
// turn has L = μπr²/l, so R = L/τ = π·2.405²/(σl), whatever μ is.
func (h Holder) REddy(l float64) float64 {
	return nRef * nRef * math.Pi * 2.4048 * 2.4048 / (h.Sigma * l)
}

// Script is the order of the experiment: when the battery and the bulb are
// on, and when the bar is pulled off or put back.
type Script struct {
	Battery, Bulb [][2]float64
	Moves         []Move
	Stop          float64
}

// Move starts at T; Off pulls the bar away, else it is put back.
type Move struct {
	T   float64
	Off bool
}

// Gap returns each joint's gap at time t.
func (h Holder) Gap(s Script, t float64) float64 {
	g := h.G0
	for _, m := range s.Moves {
		if t < m.T {
			break
		}
		x := math.Min(h.Speed*(t-m.T), h.GOpen-h.G0)
		if m.Off {
			g = h.G0 + x
		} else {
			g = h.GOpen - x
		}
	}
	return g
}

// Scale is g0/gap(t) as PWL points, dense where the gap changes by a factor.
func (h Holder) Scale(s Script) []float64 {
	const n = 160
	p := []float64{0, h.G0 / h.Gap(Script{}, 0)}
	T := (h.GOpen - h.G0) / h.Speed
	for _, m := range s.Moves {
		for k := 0; k <= n; k++ {
			g := h.G0 * math.Pow(h.GOpen/h.G0, float64(k)/n)
			t := (g - h.G0) / h.Speed
			if !m.Off {
				g = h.G0 * math.Pow(h.GOpen/h.G0, 1-float64(k)/n)
				t = (h.GOpen - g) / h.Speed
			}
			p = append(p, m.T+math.Min(t, T), h.G0/g)
		}
	}
	return p
}

func gate(on [][2]float64) circuit.Waveform {
	const e = 1e-4
	a := []float64{0, 0}
	for _, w := range on {
		a = append(a, w[0], 0, w[0]+e, 1, w[1], 1, w[1]+e, 0)
	}
	return circuit.Waveform{Kind: circuit.WavePWL, Args: a}
}

func (s Steel) params(area, length float64) map[string]float64 {
	return map[string]float64{"ms": s.Ms, "a": s.A, "k": s.K, "c": s.C, "alpha": s.Alpha, "area": area, "len": length}
}

// Circuit builds the holder. The magnetic side is the dual network: an nRef
// winding's voltage is the rate of change of flux and its current is the
// magnetomotive force (÷ nRef). Parts carrying the same flux are in
// parallel; parts whose fluxes add are in series. A gap or a leakage path of
// permeance P is an inductor nRef²·P, and pulling the bar off is that
// inductor falling as 1/gap, with the hand's work on its mechanical port.
//
// The spools are wound alike and joined in series in a closed loop, the end
// of each to the start of the other. The battery, and later the bulb, sits
// across the two joints c and 0. Its current climbs one coil and descends the
// other, so both drive the flux the same way round the iron.
func (h Holder) Circuit(s Script) (*circuit.Circuit, error) {
	b := circuit.NewBuilder("Leedskalnin's perpetual motion holder")
	b.VoltageSource("VB", "b", "0", h.VB)
	b.Resistor("RB", "b", "b1", h.RB)
	b.Model("SW", "SW", map[string]float64{"ron": 1e-3, "roff": 1e8, "vt": 0.5, "vh": 0.1})
	b.VoltageWave("VG1", "g1", "0", gate(s.Battery))
	b.VoltageWave("VG2", "g2", "0", gate(s.Bulb))
	b.VSwitch("SBAT", "b1", "c", "g1", "0", "SW")
	b.VSwitch("SBULB", "c", "l", "g2", "0", "SW")
	b.Resistor("RBULB", "l", "0", h.RL)
	c2 := "c"
	if h.Open {
		c2 = "j"
	}
	b.Resistor("RCOIL1", "c", "a1", h.RC)
	b.Resistor("RCOIL2", c2, "a2", h.RC)
	u := h.U.params(h.Au, h.Lu)
	u["n1"], u["n2"], u["n3"] = h.N, h.N, nRef
	end1 := "0"
	if h.Open {
		end1 = "j"
	}
	b.Core("UBAR", []string{"a1", end1, "a2", "0", "m", "0"}, u)
	b.Resistor("REDDY", "m", "0", h.REddy(h.Lu))
	b.Inductor("LLEAK", "m", "x", nRef*nRef*h.PL)
	k := h.Bar.params(h.Ak, h.Lk)
	k["n1"] = nRef
	b.Core("UKEEP", []string{"x", "0"}, k)
	if h.Solid {
		b.Resistor("REDDYK", "x", "0", h.REddy(h.Lk))
	}
	b.VaryingInductor("LGAP", "x", "0", nRef*nRef*mu0*h.Au/(2*h.G0), circuit.Waveform{Kind: circuit.WavePWL, Args: h.Scale(s)})
	return b.BuildTransient()
}

// Run is a transient with its flux and force.
type Run struct {
	H    Holder
	S    Script
	W    *output.Waveforms
	B    []float64 // flux density in the U, T
	BBar []float64 // flux through the joints ÷ the U's section, T
}

// Simulate runs the script in kronspice.
func (h Holder) Simulate(ctx context.Context, s Script, maxStep float64) (*Run, error) {
	c, err := h.Circuit(s)
	if err != nil {
		return nil, err
	}
	w, err := analysis.Tran(c, analysis.TranSpec{Step: maxStep, Stop: s.Stop, MaxStep: maxStep, UIC: true},
		analysis.TranOptions{Options: analysis.Options{Context: ctx, RelTol: 1e-5, AbsTol: 1e-10, VnTol: 1e-9, ITL4: 60},
			ChgTol: 1e-9, MinStep: 1e-13, MaxSteps: 5_000_000})
	if err != nil {
		return nil, err
	}
	r := &Run{H: h, S: s, W: w}
	// The gap and the leakage are linear, so their currents give the fluxes
	// without integrating a voltage.
	ig, _ := w.ElementCurrent("LGAP")
	il, _ := w.ElementCurrent("LLEAK")
	sc := h.Scale(s)
	for i, t := range w.Time {
		jo := nRef * mu0 * h.Au / (2 * h.G0) * pwl(sc, t) * ig[i]
		r.BBar = append(r.BBar, jo/h.Au)
		r.B = append(r.B, (jo+nRef*h.PL*il[i])/h.Au)
	}
	return r, nil
}

func pwl(p []float64, t float64) float64 {
	lo, hi := 0, len(p)/2-1
	if t >= p[2*hi] {
		return p[2*hi+1]
	}
	for hi-lo > 1 {
		if m := (lo + hi) / 2; p[2*m] <= t {
			lo = m
		} else {
			hi = m
		}
	}
	return p[2*lo+1] + (p[2*hi+1]-p[2*lo+1])*(t-p[2*lo])/(p[2*hi]-p[2*lo])
}

// At interpolates a series at time t.
func (r *Run) At(y []float64, t float64) float64 { return output.Interp(r.W.Time, y, t) }

// Force is the pull holding the bar at time t, both joints: Φ²/(μ0·A).
func (r *Run) Force(t float64) float64 {
	b := r.At(r.BBar, t)
	return b * b * r.H.Au / mu0
}

func (r *Run) integral(y []float64, a, b float64) float64 {
	s, t := 0.0, r.W.Time
	for k := 1; k < len(t); k++ {
		lo, hi := math.Max(t[k-1], a), math.Min(t[k], b)
		if hi <= lo {
			continue
		}
		s += (hi - lo) * (output.Interp(t[k-1:k+1], y[k-1:k+1], lo) + output.Interp(t[k-1:k+1], y[k-1:k+1], hi)) / 2
	}
	return s
}

func (r *Run) of(kind [][]float64, name string) []float64 {
	for i, n := range r.W.ElementNames {
		if n == name {
			return kind[i]
		}
	}
	return make([]float64, len(r.W.Time))
}

// Heat is the energy a resistor turns to heat between a and b.
func (r *Run) Heat(name string, a, b float64) float64 { return r.integral(r.of(r.W.P, name), a, b) }

// Peak is the largest |current| of an element between a and b.
func (r *Run) Peak(name string, a, b float64) float64 {
	m := 0.0
	for i, x := range r.of(r.W.I, name) {
		if r.W.Time[i] >= a && r.W.Time[i] <= b {
			m = math.Max(m, math.Abs(x))
		}
	}
	return m
}

// Loop is the current circulating in the closed loop of coils at t: half the
// difference of the two coil currents.
func (r *Run) Loop(t float64) float64 {
	return (r.At(r.of(r.W.I, "RCOIL1"), t) - r.At(r.of(r.W.I, "RCOIL2"), t)) / 2
}

// Books are the energies between two times. Inflows come from the ledger's
// element rows; nothing is inferred from a remainder.
type Books struct {
	Battery, Hand                  float64 // in (hand: net of what the bar gives back)
	Bulb, Coil, Eddy, Iron, Switch float64 // heat
	Stored                         float64 // change of stored field energy
	Residual                       float64 // in − heat − stored
}

// Books adds up the energy between a and b.
func (r *Run) Books(a, b float64) Books {
	l := r.W.Ledger
	k := Books{
		Battery: -r.Heat("VB", a, b) - r.Heat("VG1", a, b) - r.Heat("VG2", a, b),
		Bulb:    r.Heat("RBULB", a, b), Coil: r.Heat("RCOIL1", a, b) + r.Heat("RCOIL2", a, b),
		Eddy:   r.Heat("REDDY", a, b) + r.Heat("REDDYK", a, b),
		Switch: r.Heat("SBAT", a, b) + r.Heat("SBULB", a, b) + r.Heat("RB", a, b),
		Stored: r.At(l.StoredEnergy, b) - r.At(l.StoredEnergy, a),
	}
	k.Hand = r.integral(l.Inflow, a, b) - r.integral(l.Outflow, a, b) - k.Battery
	k.Iron = r.integral(l.Dissipation, a, b) - k.Bulb - k.Coil - k.Eddy - k.Switch
	k.Residual = k.Battery + k.Hand - k.Bulb - k.Coil - k.Eddy - k.Iron - k.Switch - k.Stored
	return k
}
