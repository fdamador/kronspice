// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

func TestMegavolt(t *testing.T) {
	m := NewMVColumn()
	p, err := m.At(1e6, 0)
	if err != nil {
		t.Fatal(err)
	}
	// circuit against the quarter-wave formulas
	if e := p.In/m.Power(1e6) - 1; math.Abs(e) > 0.02 {
		t.Errorf("power %.4g W, formula %.4g", p.In, m.Power(1e6))
	}
	if e := p.Foot*m.Z0()/1e6 - 1; math.Abs(e) > 0.02 {
		t.Errorf("foot current %.4g A", p.Foot)
	}
	if e := m.Open(m.Power(1e6))/1e6 - 1; math.Abs(e) > 1e-12 {
		t.Error("Open and Power disagree")
	}
	l, err := m.At(1e6, m.Z0())
	if err != nil {
		t.Fatal(err)
	}
	if l.Lo < -0.01*l.Hi || p.Foot <= 0 {
		t.Errorf("matched globe: flow %.3g to %.3g W", l.Lo, l.Hi)
	}
	// build-up 1 − e^{−πft/Q}, up to the forced wave's start
	tt, v, book, err := m.Rise(p, 6e-3)
	if err != nil {
		t.Fatal(err)
	}
	for i := range tt {
		want := 1e6 * (1 - math.Exp(-math.Pi*p.F*tt[i]/m.Q))
		if math.Abs(v[i]-want) > 0.03*1e6 {
			t.Fatalf("at %.3g ms: %.4g V, formula %.4g", tt[i]*1e3, v[i], want)
		}
	}
	if book > 1e-3 {
		t.Errorf("books %.2g", book)
	}
}

func TestMegavoltFields(t *testing.T) {
	// sphere and plane: far away the bare sphere; for a gap g ≪ r, V/g
	if e := spherePlane(1000, 1) - 1; math.Abs(e) > 1e-2 {
		t.Errorf("far sphere: %.4g off", e)
	}
	if f := spherePlane(1.01, 1); math.Abs(f*0.01-1) > 0.02 {
		t.Errorf("near sphere: %.4g of V/gap", f*0.01)
	}
	// the smallest sleeve is the minimum over the winding's radius
	r := widest(1e6, 1.5e6)
	for _, a := range []float64{0.9, 1.1} {
		if x := a * r / math.E; mvWire*1e6/(x*math.Log(r/x)) < 1.5e6 {
			t.Error("not the smallest")
		}
	}
	if d := airDensity(18e3); math.Abs(d/0.0993-1) > 0.01 { // 0.1216 kg/m³
		t.Errorf("air at 18 km: %.4g", d)
	}
}
