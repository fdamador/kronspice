// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math/cmplx"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

// The question: coil 1 puts out 1000 V at 1 mA, coil 3 puts out 10 V at
// 100 A; can coil 2 see 1010 V at 100.001 A? Each source is modelled so
// that it delivers exactly those values into its matched load (EMF 2V
// behind V/I) and no source can give more. Amplitudes are rms values.
type joined struct {
	Name    string
	RL      float64
	V, I, P float64 // at coil 2's load
	PMax    float64 // both sources' rated output together
}

func question() ([]joined, error) {
	const v1, i1, v3, i3 = 1000.0, 1e-3, 10.0, 100.0
	run := func(name string, rl float64, build func(b *circuit.Builder)) (joined, error) {
		b := circuit.NewBuilder(name)
		b.Add(circuit.Element{Name: "E1", Kind: circuit.VoltageSource, ACMag: 2 * v1}, "e1", "x1")
		b.Add(circuit.Element{Name: "E3", Kind: circuit.VoltageSource, ACMag: 2 * v3}, "e3", "0")
		b.Resistor("R1", "e1", "c1", v1/i1)
		b.Resistor("R3", "e3", "c3", v3/i3)
		build(b)
		b.Resistor("RL", "out", "0", rl)
		c, err := b.Build()
		if err != nil {
			return joined{}, err
		}
		r, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 1, FStart: 1e5, FStop: 1e5}, analysis.Options{})
		if err != nil {
			return joined{}, err
		}
		o, _ := r.NodeVoltage("out")
		v := cmplx.Abs(o[0])
		return joined{name, rl, v, v / rl, v * v / rl, v1*i1 + v3*i3}, nil
	}
	series := func(b *circuit.Builder) { b.VoltageSource("W1", "x1", "c3", 0).VoltageSource("W2", "c1", "out", 0) }
	parallel := func(b *circuit.Builder) {
		b.VoltageSource("W1", "x1", "0", 0).VoltageSource("W2", "c1", "out", 0).VoltageSource("W3", "c3", "out", 0)
	}
	// Coils on one core with turns n1 : n3 : n2, ideal coupling.
	core := func(n1, n3, n2 float64) func(b *circuit.Builder) {
		return func(b *circuit.Builder) {
			const l = 10.0 // [H] per 1000² turns²: magnetizing current negligible
			b.VoltageSource("W1", "x1", "0", 0)
			b.Inductor("L1", "c1", "0", l*n1*n1/1e6*100)
			b.Inductor("L3", "c3", "0", l*n3*n3/1e6*100)
			b.Inductor("L2", "out", "0", l*n2*n2/1e6*100)
			b.Mutual("K13", "L1", "L3", 1)
			b.Mutual("K12", "L1", "L2", 1)
			b.Mutual("K23", "L3", "L2", 1)
		}
	}
	var out []joined
	for _, q := range []struct {
		n  string
		rl float64
		b  func(*circuit.Builder)
	}{
		{"wired in series, the load that would take 1010 V, 100 A", 1010 / 100.001, series},
		{"wired in series, no load (volts only)", 1e12, series},
		{"wired in parallel, shorted (amps only)", 1e-6, parallel},
		{"on one core, coil 2 wound for 1000 V", 999.0, core(1000, 10, 1000)},
		{"on one core, coil 2 wound for 100 V", 9.99, core(1000, 10, 100)},
		{"on one core, coil 2 wound for 10 V", 0.0999, core(1000, 10, 10)},
	} {
		j, err := run(q.n, q.rl, q.b)
		if err != nil {
			return nil, fmt.Errorf("%s: %w", q.n, err)
		}
		out = append(out, j)
	}
	return out, nil
}
