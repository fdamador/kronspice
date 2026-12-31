// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"errors"
	"math"
	"math/cmplx"
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
)

// Both rules: one resonant frequency for the three coils, and every wire a
// quarter wave long.
func TestMatched(t *testing.T) {
	t.Parallel()
	q, err := Matched()
	if err != nil {
		t.Fatal(err)
	}
	f, err := q.Own()
	if err != nil {
		t.Fatal(err)
	}
	for i, w := range q.Wire() {
		near(t, "own resonance", f[i], q.F, 1e-8)
		near(t, "wire length", w, q.Lambda4(), 0.02)
	}
	n := q.Net()
	s, err := n.At(q.F, q.RL)
	if err != nil {
		t.Fatal(err)
	}
	r := n.Most(s, q.RL, -1)
	h := cmplx.Rect(r.VH, r.Phase*math.Pi/180)
	a, b := n.Drive(s, h, 0, q.RL), n.Drive(s, 0, r.VB, q.RL)
	near(t, "volts add in step", r.Volts, a.Volts+b.Volts, 1e-9)
	if r.Use > 1+1e-9 || r.Watts < 400 || r.Watts >= r.PH+r.PL {
		t.Errorf("run %+v", r)
	}
	if _, err := (&Quarter{F: 0.9 * MinFreq}).F, (&Quarter{F: 0.9 * MinFreq}).Cut(); !errors.Is(err, errTooLow) {
		t.Error("a frequency below 33 kHz was accepted")
	}
}

// The matched machine's own solver against kronspice's AC analysis.
func TestQuarterTwin(t *testing.T) {
	t.Parallel()
	q, err := Matched()
	if err != nil {
		t.Fatal(err)
	}
	s, err := q.Net().At(q.F, q.RL)
	if err != nil {
		t.Fatal(err)
	}
	k, err := q.Kronspice(200i, 150)
	if err != nil {
		t.Fatal(err)
	}
	same := func(name string, got, a, b complex128) {
		if want := 200i*a + 150*b; cmplx.Abs(got-want) > 1e-7*cmplx.Abs(want) {
			t.Errorf("%s: kronspice %v, solver %v", name, got, want)
		}
	}
	same("load", k.V["out"], s[0].V["out"], s[1].V["out"])
	same("HV drive", k.Ih, s[0].Ih, s[1].Ih)
	same("half-bridges", k.Ia, s[0].Ia, s[1].Ia)
	if k.Residual > 1e-9 {
		t.Errorf("ledger residual %g", k.Residual)
	}
}

// A coil alone, held at one end, against Medhurst's measured self-capacitance
// (Knight's fit) with Nagaoka's inductance, for coils longer than wide. 5 %:
// the table is empirical and good to a few percent.
func TestOwnResonance(t *testing.T) {
	t.Parallel()
	for _, c := range [][2]float64{{45e-3, 98}, {60e-3, 30}, {30e-3, 20}} {
		q := &Quarter{F: 1e7, Rb: c[0] / 2, Ro: c[0], Rp: 4 * c[0], N1: 3, N2: c[1], N3: 3, N: 12, bare: 2}
		f, err := q.ownOf(2, 1e5)
		if err != nil {
			t.Fatal(err)
		}
		p := Height / c[1]
		l := em.Nagaoka(c[0], Height, c[1]) + em.Mu0*c[0]*c[1]*math.Log(p/(math.Pi*wireOf(p, WireO)))
		x := Height / (2 * c[0])
		cm := EpsOil * 1e-10 * 2 * c[0] * (0.1126*x + 0.08 + 0.27/math.Sqrt(x))
		near(t, "resonance against Medhurst", f, 1/(2*math.Pi*math.Sqrt(l*cm)), 0.05)
	}
}

// Leaving out the small negative branch capacitances hardly moves the cut.
func TestNegativeCapacitance(t *testing.T) {
	t.Parallel()
	q, err := Matched()
	if err != nil {
		t.Fatal(err)
	}
	c := *q
	c.keepNeg = true
	if err := c.Cut(); err != nil {
		t.Fatal(err)
	}
	near(t, "turns 1", c.N1, q.N1, 0.01)
	near(t, "turns 2", c.N2, q.N2, 0.01)
	near(t, "turns 3", c.N3, q.N3, 0.015)
}

// The control panel's matched mode against the whole circuit.
func TestPanelMatched(t *testing.T) {
	t.Parallel()
	q, err := Matched()
	if err != nil {
		t.Fatal(err)
	}
	p, err := q.PortM()
	if err != nil {
		t.Fatal(err)
	}
	c1, c3 := Feed{80, 8, 30}, Feed{180, 2.5, -10}
	got, err := p.Out(c1, c3, 1000)
	if err != nil {
		t.Fatal(err)
	}
	v, _, err := q.portRun(func(b *circuit.Builder, ac func(string, circuit.Kind, string, complex128)) {
		ac("E1", circuit.VoltageSource, "e1", c1.emf())
		ac("E3", circuit.VoltageSource, "e3", c3.emf())
		b.Resistor("RS1", "e1", "sec", c1.r())
		b.Resistor("RS3", "e3", "e4", c3.r())
	}, 1000)
	if err != nil {
		t.Fatal(err)
	}
	if want := v("out"); cmplx.Abs(got-want) > 1e-6*cmplx.Abs(want) {
		t.Errorf("panel %v, kronspice %v", got, want)
	}
}
