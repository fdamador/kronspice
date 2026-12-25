// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// The wide floor keeps the coil's natural impedance and both directions; its
// large capacitance leaves the switches almost no tuning.
func TestWideFloor(t *testing.T) {
	w, old := WideFloor(), DefaultLayeredColumn()
	_, _, z, _ := w.Line()
	_, _, z0, _ := old.Line()
	if math.Abs(z/z0-1) > 1e-9 {
		t.Errorf("Z0 %.6g Ω, want %.6g", z, z0)
	}
	c := w.CFloor(LayerSetting{})
	if want := quartzEps * pcEps0 * math.Pi * 5.9 * 5.9 * (1/0.01 + 1/0.0243 + 1/0.05); math.Abs(c/want-1) > 1e-12 {
		t.Errorf("floor %.6g F, want %.6g", c, want)
	}
	s := LayerSetting{On: []string{"S-15"}}
	f := w.Tuned(w.CFloor(s))
	sp, err := w.Sweep(s, 0.99*f, 1.01*f, 801)
	if err != nil {
		t.Fatal(err)
	}
	if got := sp.F[sp.Peak(0, 1e9)]; math.Abs(got/f-1) > 5e-4 {
		t.Errorf("S-15 alone peaks at %.6g Hz, formula %.6g", got, f)
	}
	if r := f/w.Freq() - 1; r > 0.01 {
		t.Errorf("tuning range %.3g", r)
	}
	b, err := twoBallsOn(w, 20e3)
	if err != nil {
		t.Fatal(err)
	}
	u, d := b.TabUp.at(b.Up.Ball.T0), b.TabDown.at(b.Up.Ball.T0)
	if u.Mean <= 0 || d.Mean >= 0 || u.Down > 1e-3*u.Mean || d.Down > -1e-3*d.Mean {
		t.Errorf("up %.4g (back %.3g), down %.4g (back %.3g)", u.Mean, u.Down, d.Mean, d.Down)
	}
}
