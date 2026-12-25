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
		}, Control: []string{".tran 0.16u 0.2m 0 0.16u uic"}})
}
