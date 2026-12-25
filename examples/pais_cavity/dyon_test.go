// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"errors"
	"math"
	"testing"

	"github.com/fdamador/kronspice/em"
)

var hypo = em.Hypothetical{MagneticCharge: true}

func rel(a, b float64) float64 { return math.Abs(a-b) / math.Max(math.Abs(a), math.Abs(b)) }

// The coil: centre field as declared, filaments against the closed form,
// far field that of the dipole Pole·L; the hull's capacitance in the thin
// disc (8ε0A) and sphere (4πε0A) limits.
func TestDyonShip(t *testing.T) {
	s := DefaultShip
	c := s.Coil
	if rel(c.OnAxis(0), 20) > 1e-12 {
		t.Errorf("centre field %g T", c.OnAxis(0))
	}
	b := 0.0
	for _, l := range c.Loops(0, 1, 720) {
		b += l.B([3]float64{0, 0, 1.3})[2]
	}
	if rel(b, c.OnAxis(1.3)) > 2e-4 {
		t.Errorf("filaments %g T, sheet %g T", b, c.OnAxis(1.3))
	}
	if z := 100.0; rel(c.OnAxis(z), mu0*c.Moment()/(2*math.Pi*z*z*z)) > 1e-4 {
		t.Error("far field is not the dipole's")
	}
	if d := (Ship{A: 2, B: 1e-6, V: 1}); rel(d.Q(), 8*eps0*2) > 1e-5 {
		t.Errorf("thin disc C = %g F", d.Q())
	}
	if d := (Ship{A: 2, B: 2 * (1 - 1e-8), V: 1}); rel(d.Q(), 4*math.Pi*eps0*2) > 1e-5 {
		t.Errorf("sphere C = %g F", d.Q())
	}
}

// Magnetic charge is refused unless the hypothetical mode is on.
func TestDyonGate(t *testing.T) {
	if _, _, err := OnShip(em.Hypothetical{}, 0, 1, [3]float64{}, [3]float64{}, [3]float64{}); !errors.Is(err, em.ErrHypotheticalDisabled) {
		t.Errorf("OnShip: %v", err)
	}
	if _, err := DefaultRing.Pass(em.Hypothetical{}, DefaultShip, true); !errors.Is(err, em.ErrHypotheticalDisabled) {
		t.Errorf("Pass: %v", err)
	}
}

// The on-board magnet cannot push the ship: its force on q_m and the
// field of q_m on its windings cancel to round-off (momentum ledger).
func TestDyonOnBoard(t *testing.T) {
	led, f, _ := OnBoard(DefaultShip)
	if err := led.Check(1e-9); err != nil {
		t.Error(err)
	}
	if rel(math.Abs(f[2]), DefaultShip.Coil.Pole()*20) > 2e-4 {
		t.Errorf("internal force %g N, q_m·B0 = %g N", f[2], DefaultShip.Coil.Pole()*20)
	}
}

// The pad: coil–coil repulsion from ∂M/∂z equals the direct ∮I dl×B and
// tends to the dipole law 3μ0m²/(2πd⁴); the single pole obeys Earnshaw.
func TestDyonPad(t *testing.T) {
	s := DefaultShip
	c := s.Coil
	c.N = 10
	d := 2.0
	pad := c.Loops(0, -1, 120)
	f := 0.0
	for _, l := range c.Loops(d, 1, 120) {
		f += l.ForceIn(func(p [3]float64) (o [3]float64) {
			for _, g := range pad {
				b := g.B(p)
				for k := range b {
					o[k] += b[k]
				}
			}
			return
		})[2]
	}
	if rel(f, c.OpposedForce(d)) > 2e-3 {
		t.Errorf("∮I dl×B %g N, ∂M/∂z %g N", f, c.OpposedForce(d))
	}
	m := s.Coil.Moment()
	if rel(s.Coil.OpposedForce(20), 3*mu0*m*m/(2*math.Pi*math.Pow(20, 4))) > 5e-3 {
		t.Error("far force is not the dipole law")
	}
	kx, kz := PadStiffness(s, 2.7)
	if kz <= 0 || kx >= 0 || math.Abs(2*kx+kz) > 1e-3*kz {
		t.Errorf("stiffness kx %g, kz %g", kx, kz)
	}
}

// A closed orbit in the Earth's curl-free field returns q_m's energy: no
// net gain, though the instantaneous power is large.
func TestDyonOrbit(t *testing.T) {
	_, peak, swing, net, _, err := Orbit(hypo, DefaultShip.Q(), DefaultShip.Qm(), 400e3, 0.9)
	if err != nil {
		t.Fatal(err)
	}
	if peak < 1e5 || math.Abs(net) > 1e-10*swing {
		t.Errorf("peak %g W, swing %g J, net %g J", peak, swing, net)
	}
}

// The ring test: a superconducting ring keeps −μ0q_m/L after the single
// pole and nothing after the real magnet; the item-7 power on q_m is minus
// the power entering the circuit; the tug's work is heat plus ½LI².
func TestDyonRing(t *testing.T) {
	s := DefaultShip
	r := DefaultRing
	r.Ohm = 1e-9
	one, err := r.Pass(hypo, s, true)
	if err != nil {
		t.Fatal(err)
	}
	two, err := r.Pass(em.Hypothetical{}, s, false)
	if err != nil {
		t.Fatal(err)
	}
	// The run covers ±60 m: the flux left is μ0|q_m|·z/√(z² + R²).
	want := -mu0 * s.Qm() / r.Inductance() * r.From / math.Hypot(r.From, r.R)
	if rel(one.End, want) > 1e-3 {
		t.Errorf("single pole leaves %g A, want %g A", one.End, want)
	}
	if math.Abs(two.End) > 1e-3*two.Peak {
		t.Errorf("real magnet leaves %g A of a %g A peak", two.End, two.Peak)
	}
	if one.PowerErr > 2e-4 {
		t.Errorf("item-7 power and circuit power differ by %g", one.PowerErr)
	}
	for _, x := range []*RingRun{one, two} {
		if x.LedgerImbalance > 1e-4 || x.Wave.Ledger.MaxRelativeResidual > 1e-9 {
			t.Errorf("ledger: mismatch %g, residual %g", x.LedgerImbalance, x.Wave.Ledger.MaxRelativeResidual)
		}
	}
}
