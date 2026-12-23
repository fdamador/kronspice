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

func TestExport(t *testing.T) {
	export.Test(t, "export",
		export.Item{Name: "la5890_example", Build: fowler.Circuit, Control: []string{".tran 2.5n 10u 0 2.5n uic"}},
		export.Item{Name: "plasma_squeeze_hydrogen", Build: func() (*circuit.Circuit, error) {
			u := Base(hydrogen)
			return u.Twin(u.Run().thin(120))
		}, Control: []string{".tran 1n 2.1u 0 1n uic"}})
}
