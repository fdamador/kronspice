// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"math"
	"math/cmplx"
	"testing"
)

// The envelope settles on the AC solution, also off the design frequency and
// with the machine drifted.
func TestQPlantSettles(t *testing.T) {
	t.Parallel()
	q, err := Matched()
	if err != nil {
		t.Fatal(err)
	}
	n := q.Net()
	const x, rl = 0.003, 800.0
	dr := Drift{0.99, 0.995}
	p := &qplant{n: n, h: 25e-9}
	if err := p.set(rl, dr); err != nil {
		t.Fatal(err)
	}
	h, a := cmplx.Rect(200, 0.7), complex(150, 0)
	var clk complex128
	for i := 1; i <= 8000; i++ { // 200 µs
		clk = cmplx.Rect(1, 2*math.Pi*x*q.F*float64(i)*p.h)
		p.step(h*clk, a*clk)
	}
	s, err := n.AtDrift(q.F*(1+x), rl, dr)
	if err != nil {
		t.Fatal(err)
	}
	for _, k := range []string{"out", q.node(0, q.N), q.node(5, q.N)} {
		want := h*s[0].V[k] + a*s[1].V[k]
		if d := cmplx.Abs(p.v(k)*cmplx.Conj(clk)-want) / cmplx.Abs(want); d > 1e-3 {
			t.Errorf("%s: envelope and AC solution differ by %.1e", k, d)
		}
	}
}

// All the controller has is two signals; it must hold the load voltage and
// keep both sources in step there through every disturbance.
func TestTwoSignals(t *testing.T) {
	t.Parallel()
	q, err := Matched()
	if err != nil {
		t.Fatal(err)
	}
	// 8° between equal sources costs 0.25 % of the voltage.
	for _, c := range []struct {
		n          string
		loops      bool
		noise      float64
		dev, angle float64
	}{{"closed", true, 0, 1, 8}, {"noise", true, 0.01, 2, 8}, {"voltage only", false, 0, 0, 0}} {
		t.Run(c.n, func(t *testing.T) {
			t.Parallel()
			sc := QFull()
			sc.Loops, sc.Noise = c.loops, c.noise
			r, err := QControl(context.Background(), q, QGains, sc)
			if err != nil {
				t.Fatal(err)
			}
			for _, w := range qWindows {
				v, dev, _, e, f, _ := qStat(r, qSet, w.lo, w.hi)
				if c.loops && (dev > c.dev || e > c.angle) {
					t.Errorf("%s: %.1f V (off by %.2f %%), sources %.1f° apart", w.n, v, dev, e)
				}
				if f < MinFreq {
					t.Errorf("%s: %.0f Hz", w.n, f)
				}
			}
			if v, _, _, _, _, _ := qStat(r, qSet, 35.4e-3, 36e-3); !c.loops && v > 0.8*qSet {
				t.Errorf("without the frequency loop the drifted feed should leave the load short: %.0f V", v)
			}
			for _, s := range r {
				if s.U > 1 {
					t.Fatalf("drive above its %.0f V at %.2f ms", LimBus, s.T*1e3)
				}
			}
		})
	}
}

// Half the integration step gives the same run.
func TestQStep(t *testing.T) {
	t.Parallel()
	q, err := Matched()
	if err != nil {
		t.Fatal(err)
	}
	var z [2]QSample
	for i, h := range []float64{qStep, qStep / 5} {
		r, err := QControl(context.Background(), q, QGains, QScenario{Stop: 5e-3, Set: qSet, VLoop: true, Loops: true, Step: h, Events: []QEvent{{T: 2e-3, RL: 700}}})
		if err != nil {
			t.Fatal(err)
		}
		z[i] = r[len(r)-1]
	}
	t.Logf("%+v\n%+v", z[0], z[1])
	near(t, "volts", z[0].V, z[1].V, 1e-3)
	near(t, "frequency", z[0].F, z[1].F, 1e-5)
	if d := math.Abs(z[0].Phi - z[1].Phi); d > 0.5 {
		t.Errorf("lead differs by %.2f°", d)
	}
}
