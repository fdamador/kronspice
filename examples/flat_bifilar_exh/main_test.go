// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
	"testing"

	"github.com/fdamador/kronspice/em"
)

func small(b, o bool, load float64) *Coil {
	return NewCoil(Config{Bifilar: b, Outer: o, Pitch: 0.3, Load: load})
}

// Poynting's theorem, cylinder by cylinder: the rate of change of the
// energy inside, plus the E×H flow out, less the source and plus the heat
// inside is zero; and the mean flow through every cylinder is the heat and
// the load beyond it.
func TestPoyntingByRadius(t *testing.T) {
	for k := 0; k < 8; k++ {
		c := small(k&1 == 0, k&2 == 0, float64(k/4)*700)
		p, err := c.AC(200e3)
		if err != nil {
			t.Fatal(err)
		}
		if math.Abs(p.Mismatch) > 1e-9 {
			t.Errorf("%s: source and heat differ by %g", c.Name(), p.Mismatch)
		}
		s := NewShells(c)
		w := 2 * math.Pi * p.F
		const h = 1e-4
		a, b, m := s.Instant(p, 0.7-h), s.Instant(p, 0.7+h), s.Instant(p, 0.7)
		big := 0.0
		for g := range s.R {
			big = math.Max(big, math.Abs(flow(m, g)))
		}
		mean := s.Mean(p)
		for g := range s.R {
			dw := (b.Wm[g] + b.We[g] - a.Wm[g] - a.We[g]) / (2 * h) * w
			if r := dw + flow(m, g) - m.Supply[g]; math.Abs(r) > 1e-5*big {
				t.Errorf("%s r=%.3f: dW/dt %g, P %g, supply %g, residual %g of %g", c.Name(), s.R[g], dw, flow(m, g), m.Supply[g], r, big)
			}
			if r := flow(mean, g) - mean.Supply[g]; math.Abs(r) > 1e-5*big {
				t.Errorf("%s r=%.3f: mean flow %g, supply %g", c.Name(), s.R[g], flow(mean, g), mean.Supply[g])
			}
		}
	}
}

// The ring matrices against known formulas.
func TestCoil(t *testing.T) {
	c := NewCoil(Config{Bifilar: true, Pitch: 0.05})
	if c.N() != 90 {
		t.Fatalf("%d turns", c.N())
	}
	// Wheeler's flat spiral, L = a²N²/(8a + 11c) µH, inches; free space.
	a, w := (c.R[0]+OuterR)/2/0.0254, (OuterR-c.R[0])/0.0254
	wheeler := a * a * 8100 / (8*a + 11*w) * 1e-6
	free := 0.0
	for i := range c.R {
		for j := range c.R {
			d := 0.0
			if i == j {
				d = WireRadius
			}
			free += em.MutualCircles(c.R[i], c.R[j], d)
		}
	}
	if math.Abs(free/wheeler-1) > 0.05 {
		t.Errorf("L %g, Wheeler %g", free, wheeler)
	}
	for i := range c.C {
		s := 0.0
		for j, v := range c.C[i] {
			s += v
			if i != j && v >= 0 {
				t.Fatalf("C[%d][%d] = %g", i, j, v)
			}
		}
		if s <= 0 {
			t.Fatalf("turn %d: capacitance to ground %g", i, s)
		}
	}
	// 10 AWG: 3.277 mΩ/m at 20 °C; the skin-effect series joins the asymptote.
	if r := OhmsPerMetre(0); math.Abs(r/3.277e-3-1) > 0.03 {
		t.Errorf("%g Ω/m", r)
	}
	fx := 225 * material15()
	if a, b := OhmsPerMetre(fx*0.9999), OhmsPerMetre(fx*1.0001); math.Abs(a/b-1) > 1e-3 {
		t.Errorf("skin effect jumps from %g to %g", a, b)
	}
}

// material15 is the frequency at which a = δ.
func material15() float64 {
	return OhmsPerMetre(0) * math.Pi * WireRadius * WireRadius / (math.Pi * em.Mu0 * WireRadius * WireRadius)
}

// The force from the image rings equals Maxwell's stress on the ground
// plane.
func TestForceTwin(t *testing.T) {
	c := small(true, false, 0)
	p, err := c.AC(150e3)
	if err != nil {
		t.Fatal(err)
	}
	im := NewImages(c)
	J, _ := parts(p.J)
	Q, _ := parts(p.Q)
	m1, e1 := im.Force(J, Q)
	m2, e2 := c.StressForce(J, Q)
	if m1 <= 0 || e1 >= 0 || math.Abs(m2/m1-1) > 5e-3 || math.Abs(e2/e1-1) > 5e-3 {
		t.Errorf("magnetic %g and %g, electric %g and %g", m1, m2, e1, e2)
	}
}

// A pulse: kronspice and the once-factored integrator agree, both ledgers
// close, and Poynting's theorem holds at every radius.
func TestPulse(t *testing.T) {
	for _, load := range []float64{0, 700} {
		b := NewBench(Config{Bifilar: true, Pitch: 0.3, Load: load})
		p := Pulse{Name: "t", Width: 2e-6, Edge: 1e-6, Stop: 5e-6, Samples: 1000, Frames: 1000}
		w := b.C.Linear(p)
		k, err := b.C.Spice(p)
		if err != nil {
			t.Fatal(err)
		}
		for name, x := range map[string]*Wave{"linear": w, "kronspice": k} {
			if r := math.Abs(x.EIn-x.EOut-x.EHeat-x.ES) / x.EIn; r > 1e-3 {
				t.Errorf("%s ledger open by %g", name, r)
			}
		}
		far := b.C.Pos[b.C.N()-1]
		big, bad, j := 0.0, 0.0, 0
		for i, x := range k.T {
			for j+1 < len(w.T)-1 && w.T[j+1] < x {
				j++
			}
			v := w.V[far][j] + (w.V[far][j+1]-w.V[far][j])*(x-w.T[j])/(w.T[j+1]-w.T[j])
			big = math.Max(big, math.Abs(v))
			bad = math.Max(bad, math.Abs(v-k.V[far][i]))
		}
		if bad > 0.01*big {
			t.Errorf("far end differs by %g V of %g V", bad, big)
		}
		if r := b.Evaluate(p, w).Residual(); r > 0.01 {
			t.Errorf("Poynting residual %g", r)
		}
	}
}

// E×H itself, evaluated on a cylinder point by point with H_φ from the
// Ampère–Maxwell law, against the flow from the shell integrals.
func TestPoyntingVector(t *testing.T) {
	for _, outer := range []bool{false, true} {
		c := small(true, outer, 700)
		p, err := c.AC(150e3)
		if err != nil {
			t.Fatal(err)
		}
		s := NewShells(c)
		g := s.Mid
		r := s.R[g]
		// midpoint rule in u, z = w·sinh(u), from the ground to 200 m
		const w, n = 0.1, 400
		lo, hi := math.Asinh(-c.H/w), math.Asinh(200/w)
		var z, dz []float64
		for k := 0; k < n; k++ {
			u := lo + (float64(k)+0.5)*(hi-lo)/n
			z, dz = append(z, w*math.Sinh(u)), append(dz, w*math.Cosh(u)*(hi-lo)/n)
		}
		J, dJ, Q, dQ, I := p.at(0.9)
		const sub = 1000
		m := c.Fields(J, dJ, Q, dQ, I, r/sub, sub, 1, z)
		sum := 0.0
		for k := range z {
			sum += m.Sr[k][0] * 2 * math.Pi * r * dz[k]
		}
		x := s.Instant(p, 0.9)
		want := x.P.Ind[g] + x.P.Chg[g] // the ring-averaged field
		if math.Abs(sum/want-1) > 5e-3 {
			t.Errorf("outer %v: ∫S_r dA = %g, shells %g", outer, sum, want)
		}
	}
}

// The branch equations against kronspice, all wirings, open and loaded.
func TestTwins(t *testing.T) {
	for k := 0; k < 8; k++ {
		c := small(k&1 == 0, k&2 == 0, float64(k/4)*700)
		for _, f := range []float64{20e3, 200e3, 900e3} {
			a, err := c.AC(f)
			if err != nil {
				t.Fatal(err)
			}
			b, err := c.Spice1(f)
			if err != nil {
				t.Fatal(err)
			}
			for i := range a.V {
				if d := cmplx.Abs(a.V[i] - b.V[i]); d > 1e-8*(1+cmplx.Abs(a.V[i])) {
					t.Fatalf("%s %g Hz turn %d: %v and %v", c.Name(), f, i, a.V[i], b.V[i])
				}
			}
		}
	}
}
