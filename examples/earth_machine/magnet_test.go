// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// Without a seed the machine at zero current never starts.
func TestMagnetNoSeed(t *testing.T) {
	tr := withMagnets(0, 0).RunRK4(200, 0.01)
	for k := range tr.T {
		if tr.I1[k] != 0 || tr.I2[k] != 0 {
			t.Fatalf("current %g, %g at t = %g with no magnet", tr.I1[k], tr.I2[k], tr.T[k])
		}
	}
}

// The NdFeB flux by Amperian loops matches the exact on-axis field and
// closes (falls toward 0 far out).
func TestNdFeBFlux(t *testing.T) {
	m := MagnetCylinder{A: 0.025, H: 0.010, Br: 1.32, Gap: 0.002}
	r := 1e-4
	if b := m.Flux(r) / (math.Pi * r * r); math.Abs(b/m.AxisField()-1) > 1e-3 {
		t.Errorf("axis field from flux %g, exact %g", b, m.AxisField())
	}
	// Far out the return flux cancels as a dipole's, Φ ∝ 1/r.
	if f := m.Flux(20) / m.Flux(m.A); f > 2e-3 {
		t.Errorf("flux at 20 m is %g of the flux at the magnet's edge", f)
	}
	if r := m.Flux(20) / m.Flux(10); math.Abs(r-0.5) > 0.01 {
		t.Errorf("Φ(20 m)/Φ(10 m) = %g, dipole 0.5", r)
	}
}

// Kron's tensors with magnet branches equal the direct equations, the
// magnets' rows do no work, and the coupling moves power only.
func TestMagnetKronTwin(t *testing.T) {
	for _, q := range []Params{
		withMagnets(0.1, 0.1),
		withMagnets(0.3, -0.3),
		func() Params { p := withMagnets(1, 1); p.MagOff, p.MagTau = 2, 1; return p }(),
		func() Params { p := withMagnets(0.2, 0.2); p.MagCoRotate, p.MagJ = true, 0.5; return p }(),
	} {
		k := q.Kron()
		for j := 0; j < 40; j++ {
			x := float64(j)
			s := [4]float64{2 * math.Sin(1.3*x), 2 * math.Cos(0.7*x), 3 * math.Sin(0.4*x+1), 3 * math.Cos(0.9*x)}
			a, b := k.Rate(0.37*x, s), q.rhs(0.37*x, s)
			for i := range a {
				if math.Abs(a[i]-b[i]) > 1e-12*(1+math.Abs(b[i])) {
					t.Fatalf("Kron %v, direct %v", a, b)
				}
			}
			if p := k.MagnetPower(s); p != 0 {
				t.Fatalf("magnet power %g", p)
			}
			if p := k.CouplingPower(s); math.Abs(p) > 1e-12 {
				t.Fatalf("coupling power %g", p)
			}
		}
	}
}

// The circuit follows RK4, its ledger closes, the magnets supply nothing,
// and a co-rotating magnet acts only through its inertia.
func TestMagnetCircuit(t *testing.T) {
	p := withMagnets(0.1, 0.1)
	tr, mis, em, err := p.magnetRun(100, 0.01)
	if err != nil {
		t.Fatal(err)
	}
	rk := p.RunRK4(10, 0.01)
	for k := 1; k < len(tr.T) && tr.T[k] <= 10; k++ {
		if d := math.Abs(tr.I1[k] - rk.I1[int(math.Round(tr.T[k]/0.01))]); d > 2e-2 {
			t.Fatalf("circuit vs RK4 at t = %g: %g", tr.T[k], d)
		}
	}
	in, _, _, res := p.Books(tr)
	if math.Abs(res) > 1e-4*in || math.Abs(mis) > 1e-4*in {
		t.Errorf("ledger residual %g, mismatch %g of %g in", res, mis, in)
	}
	if math.Abs(em) > 1e-12 {
		t.Errorf("magnets supplied %g J", em)
	}
	q := p
	q.MagCoRotate = true
	trC, _, _, err := q.magnetRun(100, 0.01)
	if err != nil {
		t.Fatal(err)
	}
	q.MagJ = 0.5
	trJ, _, _, err := q.magnetRun(100, 0.01)
	if err != nil {
		t.Fatal(err)
	}
	r := p
	r.C = 1.5
	trH, _, _, err := r.magnetRun(100, 0.01)
	if err != nil {
		t.Fatal(err)
	}
	for k := range tr.T {
		if tr.I1[k] != trC.I1[k] || trJ.I1[k] != trH.I1[k] {
			t.Fatalf("t = %g: stationary %g vs co-rotating %g; J 0.5 co-rotating %g vs C 1.5 %g",
				tr.T[k], tr.I1[k], trC.I1[k], trJ.I1[k], trH.I1[k])
		}
	}
}

// Magnets left on drain A = ω1 − ω2 and lock the polarity; a starter
// magnet withdrawn early leaves the reversals.
func TestMagnetDrainsA(t *testing.T) {
	s := withMagnets(0.1, 0.1).magStat(2000, 0.01, 50)
	if s.rev != 0 || math.Abs(s.aEnd) > 1e-3 || s.polarity != 1 {
		t.Errorf("permanent magnets: %d reversals, A %g, polarity %g", s.rev, s.aEnd, s.polarity)
	}
	p := withMagnets(0.1, 0.1)
	p.MagOff, p.MagTau = 5, 1
	s = p.magStat(2000, 0.01, 55)
	if s.rev < 50 || s.aSkip < 0.5 {
		t.Errorf("starter withdrawn at t = 5: %d reversals, A %g", s.rev, s.aSkip)
	}
}
