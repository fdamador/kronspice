// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
	"github.com/fdamador/kronspice/netlist"

	"github.com/fdamador/kronspice/examples/flux_squeeze_ship/squeeze"
)

// Ring is the ship's Tesla coil rung by the pickup's capacitor. The coil is
// the ship study's quarter wave (75.7 kHz, 19.06 kΩ, Q 200), here with evenly
// spaced turns; the primary is that study's 4 turns, 0.95 m across. The
// capacitor is a transformed one: its charge at V volts holds the shot's
// energy. A spark gap closes the primary and opens again at Quench.
type Ring struct {
	Energy float64 // in the capacitor at the start [J]
	Turns  int     // of the primary
	Globe  float64 // resistance at the coil's top [Ω]; 0: globe dark, top open
	Quench float64 // [s]; 0: the gap never opens
	Tune   float64 // primary's frequency over the coil's (0: 1)
	N      int     // ladder sections
	Inner  *Inner  // conducting column on the coil's axis; nil: none
}

const (
	priR, priD, priZ, priTube = .475, .1, .13, .01
	secTurns                  = 1139
	secQ                      = 200
)

// Primary returns the primary's inductance and its mutual with each section.
func (r Ring) Primary() (lp float64, ms []float64) {
	for i := range r.Turns {
		for j := range r.Turns {
			if i == j {
				lp += squeeze.Mu0 * priR * (math.Log(8*priR/priTube) - 2)
			} else {
				lp += em.MutualCircles(priR, priR, math.Abs(float64(i-j))*priD)
			}
		}
	}
	dz := squeeze.Ship.Len / float64(r.N)
	for k := range r.N {
		s := 0.
		for q := range 6 {
			z := (float64(k) + (float64(q)+.5)/6) * dz
			for i := range r.Turns {
				s += secTurns / squeeze.Ship.Len * dz / 6 * em.MutualCircles(squeeze.Ship.A, priR, math.Abs(z-priZ-float64(i)*priD))
			}
		}
		ms = append(ms, s)
	}
	return
}

// Netlist is the circuit; the capacitor and its voltage come back with it.
func (r Ring) Netlist() (s string, cp, v0 float64) {
	lp, ms := r.Primary()
	tune := r.Tune
	if tune == 0 {
		tune = 1
	}
	w := 2 * math.Pi * squeeze.Ship.F
	if r.Inner != nil {
		w *= r.Inner.Freq()
	}
	cp = 1 / (w * w * tune * tune * lp)
	v0 = math.Sqrt(2 * r.Energy / cp)
	L, C := squeeze.Ship.Z0/(4*squeeze.Ship.F), 1/(4*squeeze.Ship.F*squeeze.Ship.Z0)
	s = fmt.Sprintf("* flux ship: pickup capacitor into the Tesla coil\nCP p1 0 %.9g IC=%.9g\nRP p1 p2 0.01\nLP p2 p3 %.9g\n", cp, v0, lp)
	if r.Quench > 0 {
		s += fmt.Sprintf("SG p3 0 g 0 GAP\nVG g 0 PWL(0 1 %.9g 1 %.9g 0)\n.model GAP SW(VT=0.5 VH=0.1 RON=0.02 ROFF=1e6)\n", r.Quench, r.Quench+1e-8)
	} else {
		s += "RG p3 0 0.02\n"
	}
	for k := range r.N {
		l, c := L/float64(r.N), C/float64(r.N)
		rs := w * l / secQ
		if p := r.Inner; p != nil {
			rs = 2*math.Pi*squeeze.Ship.F*l/secQ + p.Res*l
			l *= p.L
			c += p.C / float64(r.N)
		}
		if k == r.N-1 {
			c /= 2
		}
		a, b := fmt.Sprintf("n%d", k), fmt.Sprintf("n%d", k+1)
		if k == 0 {
			a = "0"
		}
		s += fmt.Sprintf("R%d %s m%d %.9g\nL%d m%d %s %.9g\nC%d %s 0 %.9g\n", k, a, k, rs, k, k, b, l, k, b, c)
		s += fmt.Sprintf("K%d LP L%d %.9g\n", k, k, ms[k]/math.Sqrt(lp*l))
	}
	if r.Globe > 0 {
		s += fmt.Sprintf("RT n%d 0 %.9g\n", r.N, r.Globe)
	}
	return s, cp, v0
}

func (r Ring) Build() (*circuit.Circuit, error) {
	s, _, _ := r.Netlist()
	d, err := netlist.ParseString(s + ".end\n")
	if err != nil {
		return nil, err
	}
	return circuit.FromDeck(d)
}

// Rung is what a run gives.
type Rung struct {
	T, Top    []float64 // top voltage against time
	Flow      []float64 // V·I at mid-height, up positive [W]
	Peak, At  float64   // largest top voltage [V] and its time [s]
	Up, Down  float64   // energy that flowed up and down past mid-height [J]
	Globe     float64   // energy into the globe [J]
	Cp, V0    float64
	Unbooked  float64
	PrimaryPk float64 // [A]
}

func (r Ring) Run(stop float64) (o Rung, err error) {
	c, err := r.Build()
	if err != nil {
		return
	}
	_, o.Cp, o.V0 = r.Netlist()
	h := 1 / squeeze.Ship.F / 80
	w, err := analysis.Tran(c, analysis.TranSpec{Step: h, Stop: stop, MaxStep: h, UIC: true}, analysis.TranOptions{})
	if err != nil {
		return
	}
	v, _ := w.NodeVoltage(fmt.Sprintf("n%d", r.N))
	vm, _ := w.NodeVoltage(fmt.Sprintf("n%d", r.N/2))
	im, ok := w.ElementCurrent(fmt.Sprintf("L%d", r.N/2))
	ip, ok2 := w.ElementCurrent("LP")
	if !ok || !ok2 {
		return o, fmt.Errorf("ring: no coil current")
	}
	o.T, o.Top = w.Time, v
	for i := range v {
		if a := math.Abs(v[i]); a > o.Peak {
			o.Peak, o.At = a, w.Time[i]
		}
		o.PrimaryPk = math.Max(o.PrimaryPk, math.Abs(ip[i]))
		p := vm[i] * im[i]
		o.Flow = append(o.Flow, p)
		if i > 0 {
			dt := w.Time[i] - w.Time[i-1]
			if p > 0 {
				o.Up += p * dt
			} else {
				o.Down -= p * dt
			}
			if r.Globe > 0 {
				o.Globe += v[i] * v[i] / r.Globe * dt
			}
		}
	}
	o.Unbooked = math.Abs(w.Ledger.IntegrationMismatch) / r.Energy
	return
}
