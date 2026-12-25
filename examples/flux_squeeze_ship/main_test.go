// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/internal/export"

	"github.com/fdamador/kronspice/examples/flux_squeeze_ship/squeeze"
)

func near(t *testing.T, what string, got, want, rel float64) {
	t.Helper()
	if !(math.Abs(got-want) <= rel*math.Abs(want)) {
		t.Errorf("%s: got %.6g, want %.6g within %.2g", what, got, want, rel)
	}
}

// The chosen design: the pickup inside the squeeze gives about 7 % of the
// shot, its books close, and the engine's circuit of it agrees.
func TestPickup(t *testing.T) {
	u := Flux()
	r := u.Run()
	near(t, "pickup energy", r.Core, 77.9, 0.02)
	if r.Closed > 1e-4 || r.CR > maxSqueeze {
		t.Errorf("books %.2g, squeeze %.3g", r.Closed, r.CR)
	}
	e, err := u.RunCoreTwin(r)
	if err != nil {
		t.Fatal(err)
	}
	near(t, "engine's pickup", e, r.Core, 5e-3)
	h := u
	h.StepFrac = .002
	near(t, "half the step", h.Run().Core, r.Core, 2e-3)
	u.Core = squeeze.Core{}
	if o := u.Run(); o.Core != 0 {
		t.Errorf("no pickup gives %.3g J", o.Core)
	}
}

// A winding outside the tube has nothing to gain: the flux stays inside.
func TestOutside(t *testing.T) {
	if g, n := OuterBest(); n < 100 || g > .005 {
		t.Errorf("%d cases, best %.3g of the bank", n, g)
	}
}

// The pulse into the Tesla coil: over a megavolt with the globe dark, all one
// way into a matched globe, and no more energy out than in.
func TestRing(t *testing.T) {
	d := Ring{Energy: 60, Turns: 4, N: 20, Tune: .95}
	o, err := d.Run(1e-4)
	if err != nil {
		t.Fatal(err)
	}
	near(t, "top voltage", o.Peak, 1.195e6, .01)
	d.N = 40
	if q, err := d.Run(1e-4); err != nil {
		t.Fatal(err)
	} else {
		near(t, "twice the sections", q.Peak, o.Peak, .05)
	}
	l, err := Ring{Energy: 60, Turns: 4, N: 20, Globe: squeeze.Ship.Z0}.Run(1e-3)
	if err != nil {
		t.Fatal(err)
	}
	if l.Globe > 60 || l.Globe < 50 || l.Down > 1e-3*l.Up {
		t.Errorf("globe %.3g J, up %.3g, down %.3g", l.Globe, l.Up, l.Down)
	}
}

// A column inside the
// coil adds the coaxial capacitance and slows it, and a pinch in helium
// squeezes like hydrogen of the same mass.
func TestColumnInside(t *testing.T) {
	p := NewInner(.0525, 0, 0)
	near(t, "coaxial capacitance", p.C, 178.2e-12, 1e-3)
	near(t, "slower coil", p.Freq(), 1/math.Sqrt(1+p.C*4*squeeze.Ship.F*squeeze.Ship.Z0), 1e-9)
	// twenty times the length, voltage and energy: the same squeeze
	a1, b1 := Flux().Run(), FullColumn(squeeze.Hydrogen, 1).Run()
	near(t, "full height", b1.Core, marxStages*a1.Core, 1e-6)
	h := FullColumn(squeeze.Helium, marxTubes).Run()
	near(t, "helium, 20 generators", h.CR, 4.5, .25)
	if h.Closed > 1e-4 {
		t.Errorf("books %.2g", h.Closed)
	}
}

// The Marx generators stage by stage: the gaps break in order up the
// stack within tens of ns, the erected twin carries the ideal run's current,
// the books close, and the gap losses fed back as a resistance converge.
func TestMarx(t *testing.T) {
	u := FullColumn(squeeze.Helium, marxTubes)
	r := u.Run()
	m := RingMarx(u)
	s, err := m.Shot(u, 3)
	if err != nil {
		t.Fatal(err)
	}
	x := s.Marx
	if x.Erect <= 0 || x.Erect > 30e-9 {
		t.Errorf("erection %.3g s, want 0 < t ≤ 30 ns", x.Erect)
	}
	// every self-breaking gap breaks after the trigger; the stack erects
	// from both ends (the load pulls the top gaps over too)
	for k := 1; k < len(x.Fire); k++ {
		if !(x.Fire[k] > 0) || x.Fire[k] > x.Erect {
			t.Errorf("gap %d breaks at %.3g s", k+1, x.Fire[k])
		}
	}
	if !(x.Fire[1] < x.Fire[2] && x.Fire[len(x.Fire)-1] < x.Fire[len(x.Fire)-2]) {
		t.Errorf("breaking order %v: want it to start at both ends", x.Fire)
	}
	if math.Abs(x.Residual) > 1e-5 {
		t.Errorf("Marx books %.2g of the bank", x.Residual)
	}
	if g := x.Gaps / x.Bank; g < .05 || g > .25 {
		t.Errorf("gap loss %.3g of the bank, want 5–25 %%", g)
	}
	// first pass: the erected twin is the ideal run's own circuit
	m0, err := m.Run(u, r)
	if err != nil {
		t.Fatal(err)
	}
	near(t, "erected twin = tube run", m0.PeakE, r.PeakI/marxTubes, 2e-3)
	n := len(s.Re)
	near(t, "gap resistance converged", s.Re[n-1], s.Re[n-2], 5e-3)
	if !(s.Result.Core < r.Core) {
		t.Errorf("core %.4g J with the gaps, not below the erected %.4g J", s.Result.Core, r.Core)
	}
}

func TestExport(t *testing.T) {
	export.Test(t, "export",
		export.Item{Name: "flux_ship_pickup", Build: func() (*circuit.Circuit, error) {
			u := Flux()
			return u.CoreTwin(u.Run().Thin(120))
		}, Control: []string{".tran 0.2n 0.7u 0 0.2n uic"}},
		export.Item{Name: "flux_ship_coil", Build: Ring{Energy: 77.9, Turns: 4, N: 20, Tune: .95}.Build, Control: []string{".tran 0.16u 0.1m 0 0.16u uic"}},
		// the studied variant: helium tube in the coil, 20 Marx generators
		export.Item{Name: "flux_ship_marx_pickup", Build: func() (*circuit.Circuit, error) {
			u := FullColumn(squeeze.Helium, marxTubes)
			return u.CoreTwin(u.Run().Thin(120))
		}, Control: []string{".tran 0.2n 0.5u 0 0.2n uic"}},
		export.Item{Name: "flux_ship_marx_coil", Build: func() (*circuit.Circuit, error) {
			u := FullColumn(squeeze.Helium, marxTubes)
			p := NewInner(u.Rw, u.R0, 1e3)
			return Ring{Energy: u.Run().Core, Turns: 4, N: 20, Inner: p, Globe: p.Match()}.Build()
		}, Control: []string{".tran 0.16u 0.2m 0 0.16u uic"}},
		// one of the 20 Marx generators stage by stage into its share of the tube
		export.Item{Name: "flux_ship_marx_full", Build: func() (*circuit.Circuit, error) {
			u := FullColumn(squeeze.Helium, marxTubes)
			r := u.Run()
			return RingMarx(u).Circuit(u, r, 11.2e-9)
		}, Control: []string{".tran 0.05n 0.5u 0 0.05n uic"}})
}

// TestCharge checks the charging-limited spacing between generators
// (charge.go): the RC ladder's 99 % time against its slowest time constant,
// half the drawn energy stored (resistive charging), and the supply limit.
func TestCharge(t *testing.T) {
	m := RingMarx(FullColumn(squeeze.Helium, marxTubes))
	r, err := m.Charge(m.Vs, 1e3, 2.5)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(r.T99/(4.6*r.LadderTau)-1) > 0.05 {
		t.Errorf("99 %% time %.3g s, ladder 4.6τ %.3g s", r.T99, 4.6*r.LadderTau)
	}
	w := 0.5 * float64(m.Stages) * m.Cs * m.Vs * m.Vs
	if math.Abs(r.Stored/w-0.99*0.99*1.0) > 0.02 || math.Abs(r.Drawn/(2*r.Stored)-1) > 0.03 {
		t.Errorf("stored %.4g J of %.4g, drawn %.4g J (expect twice stored)", r.Stored, w, r.Drawn)
	}
	if dt := w / 20e3; math.Abs(dt-0.054) > 1e-3 {
		t.Errorf("supply-limited spacing %.4g s, want 54 ms", dt)
	}
}

// TestTravelModes checks the two travelling modes (charge.go): mode 1 is the
// single-can shot of the column table on a 119 ms cycle, mode 2 the 20-can
// shot on the 1.145 s cycle that the column's shot rate uses.
func TestTravelModes(t *testing.T) {
	ms, err := TravelModes(20e3)
	if err != nil {
		t.Fatal(err)
	}
	one := FullColumn(squeeze.Helium, 1)
	one.C /= marxTubes
	all := FullColumn(squeeze.Helium, marxTubes)
	near(t, "mode 1 cycle", ms[0].Cycle, one.Spent()/20e3, 1e-12)
	near(t, "mode 2 cycle", ms[1].Cycle, all.Spent()/20e3, 1e-12)
	near(t, "mode 1 current", ms[0].PeakI, one.Run().PeakI, 1e-9)
	near(t, "mode 2 current", ms[1].PeakI, all.Run().PeakI, 1e-9)
	if ms[1].Flow() < 1e3*ms[0].Flow() {
		t.Errorf("globe flow: mode 2 %.3g W should far exceed mode 1 %.3g W", ms[1].Flow(), ms[0].Flow())
	}
}
