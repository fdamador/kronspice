// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/em"
)

// A perfect pad (skin depth → 0, no shield) is an image ring: the mean force
// is ½·I²·dL/dh with ΔL = −M(a, a, 2h).
func TestPadCoilImageForce(t *testing.T) {
	c := PadCoil{R: 1.2, Width: 1e-9, F: 1e13}
	for _, h := range []float64{0.1, 0.3} {
		const d = 1e-5
		want := -(em.MutualCircles(1.2, 1.2, 2*(h+d)) - em.MutualCircles(1.2, 1.2, 2*(h-d))) / (4 * d)
		if got := c.At(h).Force; math.Abs(got/want-1) > 2e-3 {
			t.Errorf("h %.1f: force %.6g, image %.6g N/A²", h, got, want)
		}
	}
}

// What the coil gives up is what pad and shield take: the reflected
// resistance from the total reflection equals the two plates' shares.
func TestPadCoilPower(t *testing.T) {
	c := PadCoil{R: 1.1, Width: 0.4, F: 60, Shield: 5e-3}
	h, w := 0.13, 2*math.Pi*60.
	p := c.At(h)
	var total float64
	const n, kmax = 1200, 16 / 0.13
	for i := 1; i <= n; i++ {
		k := float64(i) * kmax / n
		rp, _ := plate(k, w, padThick)
		rs, _ := plate(k, w, c.Shield)
		x, y := rp*complex(math.Exp(-2*k*h), 0), rs*complex(math.Exp(-2*k*shieldUp), 0)
		s := c.source(k)
		q := kmax / n * (2 + 2*float64(i%2)) / 3
		if i == n {
			q = kmax / n / 3
		}
		total -= q * w * math.Pi * pcMu0 * s * s * imag((x+y+2*x*y)/(1-x*y))
	}
	if math.Abs(total/(p.RPad+p.RShld)-1) > 1e-9 {
		t.Errorf("reflected %.6g Ω, plates %.6g Ω", total, p.RPad+p.RShld)
	}
	// field and circuit forms of the lift: F = ½·dL/dh at constant current,
	// exact only without loss; here the reactance must fall with height's image
	if p.X >= 0 || c.At(h+0.01).X <= p.X {
		t.Error("the pad must lower the inductance, less so higher up")
	}
}

// Every weight closes, lift equals weight and the coil's books balance.
func TestCraftCloses(t *testing.T) {
	c := Craft{Coil: PadCoil{R: 1.1, Width: 0.45, F: 25, J: 9e6, Shield: 6e-3}, FanWide: 2, Battery: 2800, Clear: craftClear}
	s, err := c.Measure(analysis.Options{})
	if err != nil {
		t.Fatal(err)
	}
	if l := s.NI * s.NI * s.Pad.Force; math.Abs(l/(s.Mass*gEarth)-1) > 1e-6 {
		t.Errorf("lift %.6g N, weight %.6g N", l, s.Mass*gEarth)
	}
	sum := fixedKg() + c.Battery + s.KgCoil + s.KgShield + s.KgCap + s.KgFans + s.KgWater
	if math.Abs(sum/s.Mass-1) > 1e-8 || math.Abs(s.Residual) > 1e-9 {
		t.Errorf("parts %.3f kg, craft %.3f kg; residual %.2g", sum, s.Mass, s.Residual)
	}
	// momentum: thrust = ρ·A·v², air power = ½·T·v
	if air := s.Mass * gEarth * s.FanAir / 2; math.Abs(air/(s.FanPower*fanEff)-1) > 1e-6 {
		t.Errorf("air takes %.6g W, fans give %.6g W", air, s.FanPower*fanEff)
	}
	if s.Bounce <= 0 {
		t.Error("no vertical spring")
	}
}

// The real primary drives the ball at its power with one-way E×B above it.
func TestPrimaryDrive(t *testing.T) {
	c := DefaultCraftColumn()
	q, err := c.Drive(Primary{Turns: 17, R: 0.3, Bottom: 0.2, Len: 1.2, Tube: 0.02})
	if err != nil {
		t.Fatal(err)
	}
	rc, rp, _ := c.Ball.branch(c.Ball.T0)
	if w := q.Ball * (1 + rc/rp); math.Abs(w/c.Ball.Power-1) > 1e-6 {
		t.Errorf("ball and coil take %.6g W", w)
	}
	if math.Abs(q.Residual) > 1e-8 || q.Reverse > 0.01 || math.Abs(q.VTop/c.VFwd-1) > 0.02 {
		t.Errorf("residual %.2g, reverse %.3g, top %.4g V", q.Residual, q.Reverse, q.VTop)
	}
	if got := c.SecondaryTurns(); got < 1200 || got > 1250 {
		t.Errorf("%.0f secondary turns", got)
	}
}

func TestCraftEvolves(t *testing.T) {
	a, err := EvolveCraft(24, 12, 1, nil)
	if err != nil {
		t.Fatal(err)
	}
	b, _ := EvolveCraft(24, 12, 1, nil)
	if len(a) != len(b) || len(a) > 0 && a[0] != b[0] {
		t.Error("not deterministic")
	}
}
