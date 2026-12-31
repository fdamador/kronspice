// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"encoding/json"
	"errors"
	"math"
	"math/cmplx"
	"os"
	"path/filepath"
	"strings"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

// Port is the KVA machine as the control panel (viz/ivo_coil_synch.html)
// uses it, for one gap, retuned: coil 1 is the HV coil's top terminal (the
// Tesla secondary across it, its primary's drive held at 0 V), coil 3 both
// series bifilar coils behind their capacitors, coil 2 the output with CO.
// For a current i1 into coil 1, i2 into coil 2 and a voltage v3 on coil 3,
//
//	(v1, v2, i3) = H·(i1, i2, v3),
//
// all phasors, i3 flowing into coil 3.
type Port struct {
	Gap, F, CGap, VRated float64
	H                    [3][3]complex128
}

const openLoad = 1e12 // [Ω]

func (d Design) Port() (Port, error) {
	st, _, _, err := d.Operate()
	if err != nil {
		return Port{}, err
	}
	p := Port{Gap: d.Gap, F: d.F, CGap: d.CGap(), VRated: d.VRated()}
	n, err := d.Net(st)
	if err != nil {
		return p, err
	}
	e, k := n.matrices(openLoad, d.CS)
	a := make([][]complex128, len(e))
	for i := range a {
		a[i] = make([]complex128, len(e))
		for j := range a[i] {
			a[i][j] = complex(k[i][j], 2*math.Pi*d.F*e[i][j])
		}
	}
	f, err := factor(a)
	if err != nil {
		return p, err
	}
	x := make([]complex128, len(e))
	for c := 0; c < 3; c++ {
		v := drives{}
		if c == 2 {
			v.a, v.b = 1, 1
		}
		b := n.rhs(v)
		if c < 2 {
			b[n.at[[]string{"top", "out"}[c]]] = 1
		}
		f.solve(b, x)
		p.H[0][c], p.H[1][c] = x[n.at["top"]], x[n.at["out"]]
		p.H[2][c] = (v.a - x[n.at["sa"]] + v.b - x[n.at["sb"]]) / RsrcL
	}
	return p, nil
}

// Feed is a source set to deliver V at I into its matched load: an EMF 2V
// behind V/I, rms, with a phase in degrees.
type Feed struct{ V, I, Phase float64 }

func (f Feed) emf() complex128 { return cmplx.Rect(2*f.V, f.Phase*math.Pi/180) }
func (f Feed) r() float64      { return f.V / f.I }

// Out solves the port equations with both sources and a load: coil 2's
// voltage. The panel's JavaScript does the same.
func (p Port) Out(c1, c3 Feed, rl float64) (complex128, error) {
	r1, r3, gl := complex(c1.r(), 0), complex(c3.r(), 0), complex(1/rl, 0)
	h := p.H
	// i1 = (E1 − v1)/r1, i2 = −v2/RL, v3 = E3 − r3·i3; unknowns v1, v2, i3.
	a := make([][]complex128, 3)
	b := make([]complex128, 3)
	for i := range a {
		a[i] = []complex128{h[i][0] / r1, h[i][1] * gl, h[i][2] * r3}
		a[i][i]++
		b[i] = h[i][0]*c1.emf()/r1 + h[i][2]*c3.emf()
	}
	f, err := factor(a)
	if err != nil {
		return 0, err
	}
	x := make([]complex128, 3)
	f.solve(b, x)
	return x[1], nil
}

// direct is the same case as one kronspice circuit (TestPanel). d must have
// been through Operate.
func (d Design) direct(c1, c3 Feed, rl float64) (complex128, error) {
	d.RL = rl
	ckt, err := d.build(NewStack(d), "Ivo_coil_synch control panel", func(b *circuit.Builder) {
		ac := func(name, n string, x complex128) {
			b.Add(circuit.Element{Name: name, Kind: circuit.VoltageSource, ACMag: cmplx.Abs(x), ACPhase: cmplx.Phase(x) * 180 / math.Pi}, n, "0")
		}
		ac("E1", "e1", c1.emf())
		ac("E3", "e3", c3.emf())
		b.Resistor("R1", "e1", "top", c1.r())
		b.Resistor("R3", "e3", "e4", c3.r())
		b.Resistor("RSA", "e4", "sa", RsrcL)
		b.Resistor("RSB", "e4", "sb", RsrcL)
		b.Resistor("RSH", "hs", "0", RsrcH)
	})
	if err != nil {
		return 0, err
	}
	r, err := analysis.AC(ckt, analysis.ACSpec{Variation: "lin", Points: 1, FStart: d.F, FStop: d.F}, analysis.Options{})
	if err != nil {
		return 0, err
	}
	v, ok := r.NodeVoltage("out")
	if !ok {
		return 0, errors.New("no node out")
	}
	return v[0], nil
}

// panel writes the machine's port data into viz/ivo_coil_synch.html, between
// the marks in viz/panel_template.html.
func panel(dir string) error {
	if dir == "" {
		return errors.New("panel: give the example's viz directory with -data")
	}
	type row struct {
		Gap  float64     `json:"gap"`
		F    float64     `json:"f"`
		C    float64     `json:"c"`
		VMax float64     `json:"vmax"`
		H    [18]float64 `json:"h"`
	}
	var rows []row
	for g := 5; g <= 80; g++ {
		d := KVA()
		d.Gap = float64(g) * 1e-3
		p, err := d.Port()
		if err != nil {
			return err
		}
		r := row{Gap: float64(g), F: p.F, C: p.CGap, VMax: p.VRated}
		for i := 0; i < 9; i++ {
			z := p.H[i/3][i%3]
			r.H[2*i], r.H[2*i+1] = real(z), imag(z)
		}
		rows = append(rows, r)
	}
	q, err := Matched()
	if err != nil {
		return err
	}
	m, err := q.PortM()
	if err != nil {
		return err
	}
	n := q.Net()
	st, err := n.At(q.F, q.RL)
	if err != nil {
		return err
	}
	// The most coil 3 may take: its current at the rated conductor heat.
	run := n.Drive(st, 0, 1, q.RL)
	one := struct {
		row
		I3Max float64 `json:"i3max"`
	}{row{F: m.F}, n.Terminals(st, run).I3 * math.Sqrt(HeatMax/run.Heat)}
	for i := 0; i < 9; i++ {
		one.H[2*i], one.H[2*i+1] = real(m.H[i/3][i%3]), imag(m.H[i/3][i%3])
	}
	js, err := json.Marshal(rows)
	if err != nil {
		return err
	}
	jm, err := json.Marshal(one)
	if err != nil {
		return err
	}
	red, err := n.Reduce()
	if err != nil {
		return err
	}
	jr, err := json.Marshal(red.panel())
	if err != nil {
		return err
	}
	t, err := os.ReadFile(filepath.Join(dir, "panel_template.html"))
	if err != nil {
		return err
	}
	const mark, mark2, mark3 = "/*PORTS*/[]", "/*MATCHED*/null", "/*SIGNALS*/null"
	for _, m := range []string{mark, mark2, mark3} {
		if strings.Count(string(t), m) != 1 {
			return errors.New("panel: template mark missing")
		}
	}
	return os.WriteFile(filepath.Join(dir, "ivo_coil_synch.html"), []byte(strings.NewReplacer(mark, string(js), mark2, string(jm), mark3, string(jr)).Replace(string(t))), 0o644)
}
