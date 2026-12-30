// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

func near(t *testing.T, what string, got, want, rel float64) {
	t.Helper()
	if !(math.Abs(got-want) <= rel*math.Abs(want)) {
		t.Errorf("%s = %.9g, want %.9g within %.1g", what, got, want, rel)
	}
}

// Three branches in delta store the short's potential, at every angle.
func TestDeltaIsRound(t *testing.T) {
	h := NewHat(MHiggs, VEV())
	for i := 0; i < 24; i++ {
		th := float64(i) * math.Pi / 12
		for _, r := range []float64{0.3, 1, 1.4} {
			near(t, "U", sumU(h, r*h.V, th), h.U(r*h.V*math.Cos(th), r*h.V*math.Sin(th), -1), 1e-12)
		}
	}
	if twoAxis(h) < 0.1 {
		t.Error("two branches should not be round")
	}
}

// The same reactors ring at mu in the bowl and at sqrt2*mu in the valley.
func TestBowlAndValleyTones(t *testing.T) {
	h := NewHat(MHiggs, VEV())
	T := 2 * math.Pi / h.Wh
	b, err := h.Run(false, 0, Start{X: 0.01 * h.V}, 8*T, T/400)
	if err != nil {
		t.Fatal(err)
	}
	near(t, "bowl", Tone(b.T, b.X, 0), MHiggs*1e3/math.Sqrt2, 1e-4)
	for _, e := range []float64{0.01, 0.3} {
		r, err := h.Run(true, 0, Start{X: (1 + e) * h.V}, 12*T, T/800)
		if err != nil {
			t.Fatal(err)
		}
		near(t, "ring", Tone(r.T, r.X, h.V), h.ExactRing(e), 5e-5)
	}
	// Small-swing law: -(3/4)(A/v)^2.
	near(t, "law", 1-h.ExactRing(0.01)/(MHiggs*1e3), 0.75e-4, 0.02)
}

// A nudge picks the direction; the drop becomes heat.
func TestFall(t *testing.T) {
	h := NewHat(MHiggs, VEV())
	T := 2 * math.Pi / h.Wh
	r, err := h.Run(true, 2/(h.Wh*h.C), Start{X: 1e-3 * h.V * math.Cos(2), Y: 1e-3 * h.V * math.Sin(2)}, 25*T, T/200)
	if err != nil {
		t.Fatal(err)
	}
	n := len(r.T) - 1
	near(t, "radius", math.Hypot(r.X[n], r.Y[n]), h.V, 1e-6)
	near(t, "angle", math.Atan2(r.Y[n], r.X[n]), 2, 1e-6)
	near(t, "heat", r.W.Ledger.EnergyDissipated, h.U(r.X[0], r.Y[0], -1)-h.U(r.X[n], r.Y[n], -1), 1e-3)
}

// The passive hat: no model-supplied energy, both tones as computed.
func TestJunctionHat(t *testing.T) {
	j := Junction{C: 1e-12, Ic: 1e-6, L: 1.2 * 2.067833848e-15 / (2 * math.Pi * 1e-6)}
	th := math.Pi / 6
	if _, u := j.Valley(0); u < func() float64 { _, u := j.Valley(th); return u }() {
		th = 0
	}
	r, _ := j.Valley(th)
	fa, fl := j.Tones(r, th)
	c, s := math.Cos(th), math.Sin(th)
	x, err := j.Run(0, Start{X: r*c - 0.002*r*s, Y: r*s + 0.002*r*c}, 4/fl, 1/fl/2000)
	if err != nil {
		t.Fatal(err)
	}
	along := make([]float64, len(x.T))
	for i := range along {
		along[i] = -x.X[i]*s + x.Y[i]*c
	}
	near(t, "along", Tone(x.T, along, 0), fl, 1e-3)
	if fl > 0.2*fa || x.W.Ledger.EnergyModelSupplied != 0 {
		t.Errorf("along/across %.3f, model-supplied %g", fl/fa, x.W.Ledger.EnergyModelSupplied)
	}
}

// Free waves have no mass; joined they share one.
func TestFreeMotionAbsorbed(t *testing.T) {
	c := Chain{N: 8, L: 1e-3, C0: 1e-9, M: 5e5}
	u := c.M / (2 * math.Pi)
	for w := Goldstone; w <= Transverse; w++ {
		ckt, err := c.Build(w)
		if err != nil {
			t.Fatal(err)
		}
		r, err := Resonances(ckt, "a0", 0.05*u, 4.5*u, 2000)
		if err != nil {
			t.Fatal(err)
		}
		first := 1
		if w == Transverse {
			first = 0
		}
		if len(r) != c.N-first {
			t.Fatalf("%s: %d resonances", w, len(r))
		}
		for i, f := range r {
			near(t, w.String(), f, c.Exact(w, i+first), 1e-7)
		}
	}
}

func TestElectroweak(t *testing.T) {
	e := Predict(AlphaInv, VEV(), MZmeas)
	near(t, "W", e.MW, MWmeas, 0.01)
	for _, q := range []struct {
		node string
		m    float64
	}{{"w1", e.MW}, {"w3", MZmeas}} {
		c, err := e.Build(q.node)
		if err != nil {
			t.Fatal(err)
		}
		r, err := Resonances(c, q.node, 1e3, 2e5, 200)
		if err != nil || len(r) != 1 {
			t.Fatal(r, err)
		}
		near(t, q.node, r[0], q.m*1e3, 1e-8)
	}
}

// The atom's size and binding follow the electron's mass; the short's
// overlay (0.192 MeV, 0.141 nm) is right.
func TestAtom(t *testing.T) {
	for _, m := range []float64{1, 0.192 / MeMeV} {
		e, r := Atom{M: m, H: 0.02, Box: 60}.Ground()
		near(t, "E", e, -m/2, 3e-4)
		near(t, "r", r, 1.5/m, 3e-4)
	}
	near(t, "overlay", A0nm*MeMeV/0.192, 0.141, 0.002)
	a := Atom{M: 0.5, H: 0.2, Box: 30}
	c, err := a.Circuit()
	if err != nil {
		t.Fatal(err)
	}
	e, _ := a.Ground()
	near(t, "circuit", c, e, 1e-9)
}

// A wound sheet opens a void that was not put in; an unwound one does not.
func TestWoundFieldOpensVoid(t *testing.T) {
	s := Sheet{H: NewHat(MHiggs, VEV()), N: 12, Xi: 2, Wind: 1}
	f, err := s.Settle(8, 40)
	if err != nil {
		t.Fatal(err)
	}
	near(t, "winding", s.Winding(f, 0), 1, 1e-9)
	g := s.Relax(4000)
	for i := range f.X {
		for j := range f.X {
			if d := math.Hypot(f.X[i][j]-g.X[i][j], f.Y[i][j]-g.Y[i][j]); d > 1e-6 {
				t.Fatalf("cell %d, %d: circuit and descent differ by %.2g v", i, j, d)
			}
		}
	}
	_, r := Radial(0.002, 9)
	near(t, "middle", math.Hypot(f.X[6][6], f.Y[6][6]), r[177], 0.02) // r = 0.354 ξ
	near(t, "heat", f.Heat, s.Energy(s.Start())-s.Energy(f), 0.03)
	s.N, s.Wind = 6, 0
	if f, err = s.Settle(4, 40); err != nil {
		t.Fatal(err)
	}
	near(t, "unwound", math.Hypot(f.X[3][3], f.Y[3][3]), 1, 1e-6)
}
