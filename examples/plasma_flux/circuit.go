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

// thin picks up to n points of a run up to its peak field.
func (r Result) thin(n int) []Point {
	k := 0
	for k < len(r.Points)-1 && r.Points[k].T < r.Peak.T {
		k++
	}
	ps := r.Points[:k+1]
	if len(ps) <= n {
		return ps
	}
	out := make([]Point, 0, n)
	for j := 0; j < n; j++ {
		out = append(out, ps[j*(len(ps)-1)/(n-1)])
	}
	return out
}

// Twin is the squeeze as Kron would draw it: two windings whose
// inductances both depend on one moving coordinate, the shell radius R.
// Axial mesh: bank, leads, L(R) and the shell's resistance. Circling mesh:
// the shell as a one-turn coil L2 = µ0πR²/l whose current holds the trapped
// field. The path R(t) and the two resistive voltages come from the run;
// kronspice solves the currents.
func (t Tube) Twin(ps []Point) (*circuit.Circuit, error) {
	b := circuit.NewBuilder("Spark-driven plasma flux compression")
	L0, L20 := t.L(t.R0)-t.Le, mu0*math.Pi*t.R0*t.R0/t.Len
	var s1, s2, v1, v2 []float64
	last := -1.
	for _, p := range ps {
		if p.T <= last {
			continue
		}
		last = p.T
		s1 = append(s1, p.T, (t.L(p.R)-t.Le)/L0)
		s2 = append(s2, p.T, p.R*p.R/(t.R0*t.R0))
		v1 = append(v1, p.T, p.I*p.Rp)
		v2 = append(v2, p.T, 2*math.Pi*p.R*p.Eta/p.Delta*(p.B-t.B0)/mu0)
	}
	w := func(a []float64) circuit.Waveform { return circuit.Waveform{Kind: circuit.WavePWL, Args: a} }
	b.CapacitorIC("CBANK", "a", "0", t.C, t.V0).InductorIC("LLEAD", "a", "b", t.Le, 0).Resistor("RLEAD", "b", "c", t.Re)
	b.VaryingInductor("LAXIAL", "c", "d", L0, w(s1)).VoltageWave("VSHELL", "d", "0", w(v1))
	b.Add(circuit.Element{Name: "LCIRC", Kind: circuit.NonlinearInductor, Value: L20, IC: t.B0 * t.Len / mu0, HasIC: true, Scale: w(s2)}, "0", "e")
	b.VoltageWave("VLEAK", "e", "0", w(v2))
	return b.BuildTransient()
}

// RunTwin returns the engine's bank current and trapped field at the peak.
func (t Tube) RunTwin(r Result) (I, B float64, err error) {
	c, err := t.Twin(r.thin(1 << 30))
	if err != nil {
		return
	}
	T := r.Peak.T
	wf, err := analysis.Tran(c, analysis.TranSpec{Step: T / 4000, Stop: T, MaxStep: T / 4000, UIC: true},
		analysis.TranOptions{Options: analysis.Options{RelTol: 1e-6}})
	if err != nil {
		return
	}
	i1, _ := wf.ElementCurrent("LAXIAL")
	i2, _ := wf.ElementCurrent("LCIRC")
	return i1[len(i1)-1], i2[len(i2)-1] * mu0 / t.Len, nil
}
