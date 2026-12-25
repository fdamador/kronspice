// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
	"testing"
)

// The winding's Biot–Savart sum splits as the text says: solenoid field inside,
// and outside a circling field equal to that of a straight wire with the
// winding's current.
func TestTeslaHelixB(t *testing.T) {
	c := DefaultTeslaColumn()
	const i = 50.0
	in, _, _ := c.B(i, 1)
	ax, ci := c.HelixB(i, 0.05, 2.5)
	if want := in * 2.5 / math.Hypot(2.5, c.A); math.Abs(ax/want-1) > 2e-3 {
		t.Errorf("inside %.5g T, want %.5g", ax, want)
	}
	if math.Abs(ci) > 1e-3*pcMu0*i/(2*math.Pi*c.A) {
		t.Errorf("circling field inside %.3g T", ci)
	}
	_, ci = c.HelixB(i, 0.5, 2.5)
	if want := pcMu0 * i / (2 * math.Pi * 0.5) * 2.5 / math.Hypot(2.5, 0.5); math.Abs(ci/want-1) > 5e-3 {
		t.Errorf("circling outside %.5g T, want %.5g", ci, want)
	}
}

// Half way up the skirt the solved field is the coaxial one; the plates carry
// no net power through any level surface above them.
func TestTeslaFieldPlates(t *testing.T) {
	g := DefaultTeslaField(0.02)
	m, err := g.SolveField()
	if err != nil {
		t.Fatal(err)
	}
	j, i := m.row(1.2), int(math.Round(1/g.H))
	er, _ := m.E(m.Col, i, j)
	if want := g.VPeak / math.Log(g.Hull/g.A); math.Abs(cmplx.Abs(er)/want-1) > 0.03 {
		t.Errorf("E at 1 m %.4g V/m, coax %.4g", cmplx.Abs(er), want)
	}
	want := g.VPeak * m.IPeak / 2
	for _, z := range []float64{0.5, 1.2, 4} {
		if p, _ := m.Up(m.Col, z); math.Abs(p/want-1) > 1e-9 {
			t.Errorf("column's flow at %.1f m %.6g W, want %.6g", z, p, want)
		}
		if p, s := m.Up(m.Plates, z); math.Abs(p)+s > 1e-9*want {
			t.Errorf("plates carry %.3g ± %.3g W at %.1f m", p, s, z)
		}
	}
	p, _ := m.E(m.Plates, i, m.row(0))
	c, _ := m.E(m.Col, i, m.row(0))
	if cmplx.Abs(p) > 1e-2*cmplx.Abs(c) {
		t.Errorf("plates' field at the foot's height %.3g of the column's %.3g V/m", cmplx.Abs(p), cmplx.Abs(c))
	}
}
