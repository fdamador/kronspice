// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/internal/export"
)

func near(t *testing.T, what string, got, want, rel float64) {
	t.Helper()
	if !(math.Abs(got-want) <= rel*math.Abs(want)) {
		t.Errorf("%s: got %.6g, want %.6g within %.2g", what, got, want, rel)
	}
}

// The paper prints ×54 in current (p. 4) and 3.7 MJ from 126.5 kJ.
func TestPaperExample(t *testing.T) {
	g, e := fowler.Exact()
	near(t, "current gain", g, 54, 0.01)
	near(t, "load energy", e*126.5e3, 3.7e6, 0.02)
	kg, ke, un, err := fowler.Run()
	if err != nil {
		t.Fatal(err)
	}
	near(t, "kronspice current gain", kg, g, 1e-3)
	near(t, "kronspice energy gain", ke, e, 2e-3)
	if un > 1e-3 {
		t.Errorf("unbooked energy %.2g", un)
	}
}

// Saha: hydrogen follows x²/(1−x) = S/n; the ship study's argon has
// 7.0 kS/m at 15,000 K and 1 atm. Spitzer across the field is about half of
// that along it, which the ship study uses.
func TestGas(t *testing.T) {
	T, n := 12000., 1e23
	s := math.Pow(2*math.Pi*mE*kB*T/(hP*hP), 1.5) * math.Exp(-13.598*qE/(kB*T)) / n
	x := (-s + math.Sqrt(s*s+4*s)) / 2
	z, _ := hydrogen.saha(T, n)
	near(t, "hydrogen ionization", z, x, 1e-3)
	near(t, "table", hydrogen.Saha(T, n*hydrogen.Mass), z, 2e-2)
	near(t, "temperature round trip", argon.Temp(argon.Energy(2e4, .01), .01), 2e4, 1e-2)
	z, _ = argon.saha(15000, 101325/(kB*15000)/1.2)
	sig := 1 / argon.Eta(15000, 101325/((1+z)*kB*15000)*argon.Mass)
	if sig < 2.5e3 || sig > 8e3 {
		t.Errorf("argon at 15,000 K: %.3g S/m", sig)
	}
}

func TestSqueeze(t *testing.T) {
	for _, g := range []Gas{argon, hydrogen} {
		for _, u := range []Tube{Base(g), Base(g).AsShock()} {
			r := u.Run()
			if r.Residual > 1e-6 {
				t.Errorf("%s drive %d: books open by %.2g", g.Name, u.Drive, r.Residual)
			}
		}
	}
	// no resistance: B·R² kept
	id := Base(hydrogen)
	id.Ideal, id.MaxCR = true, 0
	r := id.Run()
	near(t, "flux", r.Peak.B*r.Peak.R*r.Peak.R, id.B0*id.R0*id.R0, 1e-9)
	// the moving shell overshoots the standing balance
	if b, _ := Balance(r.PeakI, id.B0, id.R0); r.Peak.B < b {
		t.Errorf("peak %.3g T below balance %.3g T", r.Peak.B, b)
	}
	// time step
	h := Base(hydrogen)
	a := h.Run().Peak.B
	h.StepFrac = .002
	near(t, "half step", h.Run().Peak.B, a, 0.01)
}

// Length alone does not raise the field: fifty times longer with fifty times
// the voltage and energy is the same squeeze.
func TestLengthScaling(t *testing.T) {
	a, b := Base(hydrogen).Run(), Base(hydrogen).Stretch(50).Run()
	near(t, "peak field", b.Peak.B, a.Peak.B, 1e-6)
	near(t, "field energy", b.Field, 50*a.Field, 1e-6)
	l := Base(hydrogen)
	l.Len = 5
	if r := l.Run(); r.Peak.B > a.Peak.B/4 {
		t.Errorf("same bank on 5 m still gives %.3g T", r.Peak.B)
	}
}

func TestTwin(t *testing.T) {
	u := Base(hydrogen)
	r := u.Run()
	I, B, err := u.RunTwin(r)
	if err != nil {
		t.Fatal(err)
	}
	near(t, "current", I, r.Peak.I, 3e-3)
	near(t, "field", B, r.Peak.B, 5e-3)
}

// Bessel series against tabled values, and the two limits of a plasma column
// in a coil: no effect when it does not conduct, (b/A)² of L gone when it
// conducts perfectly.
func TestColumn(t *testing.T) {
	j0, j1 := bessel(2)
	near(t, "J0(2)", real(j0), 0.2238907791, 1e-9)
	near(t, "J1(2)", real(j1), 0.5767248078, 1e-9)
	near(t, "weak", 1+ship.Load(.05, 1).Shift, 1, 1e-6)
	near(t, "strong", ship.Load(.05, 2e5).Shift, 1/math.Sqrt(1-.04)-1, 0.1)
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
	u.Core = Core{}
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
	l, err := Ring{Energy: 60, Turns: 4, N: 20, Globe: ship.Z0}.Run(1e-3)
	if err != nil {
		t.Fatal(err)
	}
	if l.Globe > 60 || l.Globe < 50 || l.Down > 1e-3*l.Up {
		t.Errorf("globe %.3g J, up %.3g, down %.3g", l.Globe, l.Up, l.Down)
	}
}

// Helium: stage balance against the two Saha equations; a column inside the
// coil adds the coaxial capacitance and slows it, and a pinch in helium
// squeezes like hydrogen of the same mass.
func TestColumnInside(t *testing.T) {
	T, n := 25000., 1e23
	z, _ := helium.saha(T, n)
	s := func(g, chi float64) float64 {
		return 2 * g * math.Pow(2*math.Pi*mE*kB*T/(hP*hP), 1.5) * math.Exp(-chi*qE/(kB*T)) / (z * n)
	}
	a, b := s(2, 24.587), s(.5, 54.418)
	near(t, "helium charge", z, a*(1+2*b)/(1+a*(1+b)), 1e-6)
	p := NewInner(.0525, 0, 0)
	near(t, "coaxial capacitance", p.C, 178.2e-12, 1e-3)
	near(t, "slower coil", p.Freq(), 1/math.Sqrt(1+p.C*4*ship.F*ship.Z0), 1e-9)
	// twenty times the length, voltage and energy: the same squeeze
	a1, b1 := Flux().Run(), FullColumn(hydrogen, 1).Run()
	near(t, "full height", b1.Core, marxStages*a1.Core, 1e-6)
	h := FullColumn(helium, marxTubes).Run()
	near(t, "helium, 20 generators", h.CR, 4.5, .25)
	if h.Closed > 1e-4 {
		t.Errorf("books %.2g", h.Closed)
	}
}

func TestExport(t *testing.T) {
	export.Test(t, "export",
		export.Item{Name: "la5890_example", Build: fowler.Circuit, Control: []string{".tran 2.5n 10u 0 2.5n uic"}},
		export.Item{Name: "flux_ship_pickup", Build: func() (*circuit.Circuit, error) {
			u := Flux()
			return u.CoreTwin(u.Run().thin(120))
		}, Control: []string{".tran 0.2n 0.7u 0 0.2n uic"}},
		export.Item{Name: "flux_ship_coil", Build: Ring{Energy: 77.9, Turns: 4, N: 20, Tune: .95}.Build, Control: []string{".tran 0.16u 0.1m 0 0.16u uic"}},
		export.Item{Name: "plasma_squeeze_hydrogen", Build: func() (*circuit.Circuit, error) {
			u := Base(hydrogen)
			return u.Twin(u.Run().thin(120))
		}, Control: []string{".tran 1n 2.1u 0 1n uic"}})
}
