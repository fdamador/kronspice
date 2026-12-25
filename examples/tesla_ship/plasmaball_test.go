// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// The reflected impedance has the right limits: eddy power π·σω²B²a⁵/15 in a
// poor conductor, a superconducting sphere's moment −(3/2)·V·H in a good one.
func TestBallReflected(t *testing.T) {
	p := DefaultPlasmaBall(67.8e3)
	w := 2 * math.Pi * p.F
	h := 1 / math.Sqrt(p.CoilLen*p.CoilLen+4*p.CoilR*p.CoilR)
	b := pcMu0 * h
	want := 2 * math.Pi * argonSigma(5000) * w * w * b * b * math.Pow(p.A, 5) / 15
	if got := real(p.Reflected(5000)); math.Abs(got/want-1) > 1e-3 {
		t.Errorf("poor conductor: R %.5g, want %.5g", got, want)
	}
	p.A = 100 // 100 m: the skin is thin
	want = -1.5 * w * pcMu0 * h * h * p.vol()
	if got := imag(p.Reflected(12000)); math.Abs(got/want-1) > 2e-3 {
		t.Errorf("good conductor: X %.5g, want %.5g", got, want)
	}
}

// At its working point the ball is matched, the column's power balance closes,
// and nothing flows down.
func TestPlasmaBallMatched(t *testing.T) {
	c := DefaultPlasmaColumn()
	p, err := c.At(c.Ball.T0)
	if err != nil {
		t.Fatal(err)
	}
	if p.Refl > 0.015 || p.Down > 1e-3*p.Mean {
		t.Errorf("reflected %.3g, downward %.3g of the mean", p.Refl, p.Down/p.Mean)
	}
	rc, rp, _ := c.Ball.branch(c.Ball.T0)
	load := p.Ball * (1 + rc/rp)
	if p.In < load || p.In > 1.02*load {
		t.Errorf("power in %.5g, load %.5g W/V²", p.In, load)
	}
	c.Direct = true
	if p, err = c.At(c.Ball.T0); err != nil || p.Refl < 0.95 || p.Lo > -0.8*p.Hi {
		t.Errorf("wired straight on: reflected %.3g, flow %.3g to %.3g (%v)", p.Refl, p.Lo, p.Hi, err)
	}
}

// The ball settles where it absorbs what it loses, and goes out if lit too cold.
func TestPlasmaBallThermal(t *testing.T) {
	c := DefaultPlasmaColumn()
	tab, err := c.Table()
	if err != nil {
		t.Fatal(err)
	}
	calm := func(float64) float64 { return 1 }
	r := c.Thermal(tab, ballSeed, 0.15, calm, false)
	n := len(r.T) - 1
	w, l := c.Ball.Losses(r.T[n])
	if math.Abs(r.Ball[n]/(w+l)-1) > 1e-3 || math.Abs(r.T[n]-c.Ball.T0) > 50 {
		t.Errorf("settles at %.0f K taking %.5g W, losing %.5g", r.T[n], r.Ball[n], w+l)
	}
	th := c.Threshold(tab)
	if r = c.Thermal(tab, th-100, 0.3, calm, false); r.T[len(r.T)-1] > th {
		t.Errorf("lit at %.0f K it should go out, reached %.0f K", th-100, r.T[len(r.T)-1])
	}
}

// The quartz layers in place of the 24 plates leave the matched ball matched,
// whatever the switches.
func TestPlasmaBallOnQuartz(t *testing.T) {
	c := DefaultPlasmaColumn()
	q := DefaultLayeredColumn()
	ref, err := c.At(c.Ball.T0)
	if err != nil {
		t.Fatal(err)
	}
	for _, on := range [][]string{nil, {"S-15"}} {
		c.CFloor = q.CFloor(LayerSetting{On: on})
		p, err := c.At(c.Ball.T0)
		if err != nil {
			t.Fatal(err)
		}
		if p.Refl > 0.015 || math.Abs(p.Mean/ref.Mean-1) > 0.1 || p.Down > 1e-3*p.Mean {
			t.Errorf("switches %v: reflected %.3g, mean %.5g (24 plates %.5g), down %.3g", on, p.Refl, p.Mean, ref.Mean, p.Down)
		}
	}
}
