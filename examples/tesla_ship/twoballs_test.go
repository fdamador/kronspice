// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
	"testing"
)

// Either direction is one-way, and the change-over reverses the flow once the
// new ball is lit.
func TestTwoBallsSwap(t *testing.T) {
	b, err := NewTwoBalls(20e3)
	if err != nil {
		t.Fatal(err)
	}
	u, d := b.TabUp.at(b.Up.Ball.T0), b.TabDown.at(b.Up.Ball.T0)
	if u.Mean <= 0 || d.Mean >= 0 || math.Abs(u.Mean/d.Mean+1) > 0.01 {
		t.Errorf("mean flow up %.4g, down %.4g W/V²", u.Mean, d.Mean)
	}
	if u.Down > 1e-3*u.Mean || d.Down > -1e-3*d.Mean {
		t.Errorf("flow against the direction: %.3g, %.3g", u.Down, d.Down)
	}
	r := b.Swap()
	n := len(r.Time) - 1
	i := int((swapBack - 0.01) / 0.0005)
	if len(r.Lit) != 2 || r.Mean[i] > -19e3 || r.Mean[n] < 19e3 {
		t.Errorf("lit %v, flow %.4g then %.4g W", r.Lit, r.Mean[i], r.Mean[n])
	}
	if got, want := r.Lit[0]-swapHold, b.Up.Ball.IgniteTime(igniterW, ballSeed); math.Abs(got/want-1) > 0.02 {
		t.Errorf("igniter %.4g s, by itself %.4g s", got, want)
	}
}

// Two lit balls: the reduced solution equals kronspice's of the whole circuit,
// and an open top at the quarter wave is nearly a short at the foot.
func TestSharedLoad(t *testing.T) {
	b, err := NewTwoBalls(10e3)
	if err != nil {
		t.Fatal(err)
	}
	_, _, z0, _ := b.Up.Line()
	c := b.Up
	c.FootT = 7200
	p, err := c.At(7600)
	if err != nil {
		t.Fatal(err)
	}
	s := b.share([2]float64{7600, 7200}, 2, z0)
	if math.Abs(s.Ball[0]/p.Ball-1) > 1e-6 || math.Abs(s.Mean/p.Mean-1) > 1e-6 || math.Abs(s.In/p.In-1) > 1e-6 {
		t.Errorf("top ball %.8g, mean %.8g, in %.8g; kronspice %.8g, %.8g, %.8g", s.Ball[0], s.Mean, s.In, p.Ball, p.Mean, p.In)
	}
	h := b.Share([2]float64{7000, 7000}, 2*b.Up.VFwd, z0/2, 0.4)
	if math.Abs(h.Mean/10e3-1) > 0.02 {
		t.Errorf("shared: %.5g W up the column", h.Mean)
	}
	z, _, _, _ := b.Up.openFoot()
	want := z0 * math.Pi / (4 * c.Q) // lossy quarter wave
	if math.Abs(real(z)/want-1) > 0.05 || cmplx.Abs(z) > z0/50 {
		t.Errorf("open column %.4g Ω at the foot, want %.4g in phase", z, want)
	}
}
