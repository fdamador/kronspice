// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

// Paper is the worked example of LA-5890-MS (printed p. 4): a generator
// inductance falling as L0(1 − t/τ) into a load L1 through a source
// inductance l0 and a resistance R.
type Paper struct{ L0, Lsrc, L1, R, Tau, I0 float64 }

var fowler = Paper{L0: 1e-6, Lsrc: 2e-9, L1: 10e-9, R: 10e-3, Tau: 10e-6, I0: 5e5}

// Exact is the paper's eqs. 9–12: current ratio and load-energy ratio over
// the starting energy ½(L0+l0+L1)I0².
func (p Paper) Exact() (gain, energy float64) {
	r := (p.L0 + p.Lsrc + p.L1) / (p.Lsrc + p.L1)
	gain = math.Pow(r, 1-p.R*p.Tau/p.L0)
	return gain, p.L1 * gain * gain / (p.L0 + p.Lsrc + p.L1)
}

// Circuit is the example for the engine. The generator's inductance stops
// at 1e-6 of L0, since the engine wants it positive.
func (p Paper) Circuit() (*circuit.Circuit, error) {
	b := circuit.NewBuilder("Flux compression generator, LA-5890-MS p. 4")
	b.Add(circuit.Element{Name: "LG", Kind: circuit.NonlinearInductor, Value: p.L0, IC: p.I0, HasIC: true,
		Scale: circuit.Waveform{Kind: circuit.WavePWL, Args: []float64{0, 1, p.Tau, 1e-6}}}, "0", "a")
	b.InductorIC("LS", "a", "b", p.Lsrc, p.I0).InductorIC("LOAD", "b", "c", p.L1, p.I0).Resistor("R", "c", "0", p.R)
	return b.BuildTransient()
}

// Run returns the engine's current gain, load-energy gain and the energy
// left unbooked, as a share of the energy gained.
func (p Paper) Run() (gain, energy, unbooked float64, err error) {
	c, err := p.Circuit()
	if err != nil {
		return
	}
	wf, err := analysis.Tran(c, analysis.TranSpec{Step: p.Tau / 4000, Stop: p.Tau, MaxStep: p.Tau / 4000, UIC: true},
		analysis.TranOptions{Options: analysis.Options{RelTol: 1e-6}})
	if err != nil {
		return
	}
	i, _ := wf.ElementCurrent("LOAD")
	gain = i[len(i)-1] / p.I0
	energy = p.L1 * gain * gain / (p.L0 + p.Lsrc + p.L1)
	return gain, energy, math.Abs(wf.Ledger.IntegrationMismatch) / (0.5 * p.L1 * gain * gain * p.I0 * p.I0), nil
}
