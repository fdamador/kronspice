// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"math/cmplx"
	"testing"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
)

// A loop over a wide perfect conductor sees its mirror image, turned round.
func TestSolidRingsMakeTheImage(t *testing.T) {
	const h = 0.5
	src := ring{0.25, h, 0.26, h}
	g := strips(0.01, 0, 8, 0, 160)
	n := len(g)
	a, b := cmat(n, n), cmat(n, 1)
	for i := range n {
		for j := range n {
			a[i][j] = complex(mutual(g[i], g[j], i == j), 0)
		}
		b[i][0] = complex(-mutual(g[i], src, false), 0)
	}
	if err := csolve(a, b); err != nil {
		t.Fatal(err)
	}
	for _, r := range []float64{0.3, 1, 2} { // flux through a ring just above the metal
		probe := ring{r, 0.2, r + 0.01, 0.2}
		got := mutual(probe, src, false)
		for i := range n {
			got += real(b[i][0]) * mutual(probe, g[i], false)
		}
		want := em.MutualCircles(r+0.005, 0.255, h-0.2) - em.MutualCircles(r+0.005, 0.255, h+0.2)
		if e := got/want - 1; math.Abs(e) > 0.01 {
			t.Errorf("r = %g: %.4g H, image %.4g (%.2g)", r, got, want, e)
		}
	}
}

// The whole arrangement as one kronspice circuit: every ring an inductor, every
// pair a K element.
func TestSpiralFloorTwin(t *testing.T) {
	s, err := newSpiralFloor(footHeight, 24, 8) // coarser cells would be wider than the quartz allows
	if err != nil {
		t.Fatal(err)
	}
	for _, turns := range []float64{4, -12} {
		c := SpiralCase{Turns: turns, Use: all3(), Plate: all3(), Mode: "up", Bare: true}
		r, err := s.Solve(c)
		if err != nil {
			t.Fatal(err)
		}
		foot, pl, cell := spiralTwin(t, s, c)
		if e := cmplx.Abs(foot-r.Foot) / cmplx.Abs(foot); e > 1e-6 {
			t.Errorf("%g turns: foot current off by %.2g", turns, e)
		}
		if e := math.Abs(cmplx.Abs(pl)-r.Plates) / r.Plates; e > 1e-5 {
			t.Errorf("%g turns: plates %.6g V, kronspice %.6g (%.2g)", turns, r.Plates, cmplx.Abs(pl), e)
		}
		for i := range cell {
			if e := cmplx.Abs(cell[i]-r.Cell[i]) / cmplx.Abs(r.Foot); e > 1e-5 {
				t.Errorf("%g turns: cell %d off by %.2g of the foot current", turns, i, e)
			}
		}
	}
}

func spiralTwin(t *testing.T, s *SpiralFloor, c SpiralCase) (foot, plates complex128, cell []complex128) {
	f := s.Freq()
	w := 2 * math.Pi * f
	l1, c1, z0, _ := s.Line()
	l2, c2, _, _ := s.above().Line()
	dz := s.Len / float64(s.N)
	b := circuit.NewBuilder("spiral floor")
	type wind struct {
		name string
		g    ring
		n, l float64
		coil bool
	}
	var ws []wind
	cp := func(name, x, y string, v float64) {
		if v > 0 {
			b.Capacitor(name, x, y, v)
		}
	}
	for k := range s.N {
		l, cc := l1, c1
		if (float64(k)+0.5)*dz > s.Deck {
			l, cc = l2, c2
		}
		g, n := s.sectionRing(k)
		x, m, y := fmt.Sprintf("n%d", k), fmt.Sprintf("m%d", k), fmt.Sprintf("n%d", k+1)
		b.Resistor(fmt.Sprintf("RW%d", k), x, m, w*l/s.Q*dz)
		b.Inductor(fmt.Sprintf("LW%d", k), m, y, l*dz)
		cp(fmt.Sprintf("CA%d", k), x, "0", cc*dz/2)
		cp(fmt.Sprintf("CB%d", k), y, "0", cc*dz/2)
		ws = append(ws, wind{fmt.Sprintf("LW%d", k), g, n, l * dz, true})
	}
	node := func(p, j int) string {
		switch {
		case p == 3 || p == 1 && j == s.M:
			return "0"
		case p != 1 && j == 0:
			return "pl"
		}
		return fmt.Sprintf("p%dx%d", p, j)
	}
	dr := s.cells[0].width()
	rs := surfaceR(w)
	dn := -c.Turns / float64(s.M)
	for p := range 3 {
		q := s.Layers[p]
		for j := range s.M {
			g := s.cells[j]
			g.z1, g.z2 = s.zp[p], s.zp[p]
			l := dn * dn * mutual(g, g, true)
			name := fmt.Sprintf("LP%dx%d", p, j)
			tan := 2 * math.Pi * g.mid() * dn / dr
			b.Resistor("R"+name, node(p, j), "q"+name, rs*dr/(2*math.Pi*g.mid())*(1+tan*tan))
			// K must be positive, so a winding the other way is turned round
			if dn > 0 {
				b.Inductor(name, "q"+name, node(p, j+1), l)
			} else {
				b.Inductor(name, node(p, j+1), "q"+name, l)
			}
			ws = append(ws, wind{name, g, math.Abs(dn), l, false})
		}
		for j := 0; j <= s.M; j++ {
			r := armStart + float64(j)*dr
			ra, rb := math.Max(r-dr/2, armStart), math.Min(r+dr/2, floorRadius-rimGap)
			if j == 0 {
				ra = 0
			}
			if x, y := node(p, j), node(p+1, j); x != y {
				cp(fmt.Sprintf("CP%dx%d", p, j), x, y, quartzEps*pcEps0*math.Pi*(rb*rb-ra*ra)/q.Thick)
			}
		}
	}
	for i, g := range s.solid(false) {
		name := fmt.Sprintf("LS%d", i)
		l := mutual(g, g, true)
		b.Inductor(name, "s"+name, "0", l)
		b.Resistor("R"+name, "s"+name, "0", rs*2*math.Pi*g.mid()/g.width())
		ws = append(ws, wind{name, g, 1, l, false})
	}
	for i := range ws {
		for j := range i {
			if ws[i].coil && ws[j].coil {
				continue // inside the design line
			}
			m := ws[i].n * ws[j].n * mutual(ws[i].g, ws[j].g, false)
			b.Mutual(fmt.Sprintf("K%dx%d", i, j), ws[i].name, ws[j].name, m/math.Sqrt(ws[i].l*ws[j].l))
		}
	}
	vf := math.Sqrt(2 * z0 * s.Ball.Power)
	b.Add(circuit.Element{Name: "V1", Kind: circuit.VoltageSource, ACMag: 2 * vf}, "e", "pl")
	b.Resistor("RS", "e", "n0", z0)
	rc, rp, l := s.Ball.branch(s.Ball.T0)
	top := fmt.Sprintf("n%d", s.N)
	b.Capacitor("CT", top, "0", s.Ball.C)
	b.Inductor("LT", top, "tb", l)
	b.Resistor("RT", "tb", "0", rc+rp)
	ck, err := b.Build()
	if err != nil {
		t.Fatal(err)
	}
	res, err := analysis.AC(ck, analysis.ACSpec{Variation: "lin", Points: 1, FStart: f, FStop: f}, analysis.Options{})
	if err != nil {
		t.Fatal(err)
	}
	cur := func(n string) complex128 {
		x, ok := res.ElementCurrent(n)
		if !ok {
			t.Fatalf("no current in %s", n)
		}
		return x[0]
	}
	v, _ := res.NodeVoltage("pl")
	for q := range 3 * s.M {
		cell = append(cell, cur(fmt.Sprintf("LP%dx%d", q/s.M, q%s.M))*complex(math.Copysign(1, dn), 0))
	}
	return cur("LW0"), v[0], cell
}

func TestSpiralFloor(t *testing.T) {
	a, err := NewSpiralFloor(footHeight, 24)
	if err != nil {
		t.Fatal(err)
	}
	b, err := NewSpiralFloor(footHeight, 48)
	if err != nil {
		t.Fatal(err)
	}
	for _, n := range []float64{0, 3, -3} {
		for _, m := range []string{"up", "down"} {
			c := SpiralCase{Turns: n, Use: all3(), Plate: all3(), Mode: m}
			x, err := a.Solve(c)
			if err != nil {
				t.Fatal(err)
			}
			y, err := b.Solve(c)
			if err != nil {
				t.Fatal(err)
			}
			for _, r := range []SpiralResult{x, y} {
				bk := r.In - r.Load - r.Winding - r.Radial
				for _, e := range r.Eddy {
					bk -= e
				}
				if math.Abs(bk) > 1e-9*r.In {
					t.Errorf("%g turns %s: books open by %.2g", n, m, bk/r.In)
				}
			}
			if e := x.Plates/y.Plates - 1; math.Abs(e) > 0.02 {
				t.Errorf("%g turns %s: plates %.4g and %.4g V on 24 and 48 cells", n, m, x.Plates, y.Plates)
			}
			if want := 19.96e3; math.Abs(math.Abs(y.Mean)/want-1) > 0.01 {
				t.Errorf("%g turns %s: flow %.5g W", n, m, y.Mean)
			}
			if n == 0 && y.EMF+y.ArmsOnCoil != 0 {
				t.Error("flat plates couple to the winding")
			}
		}
	}
}
