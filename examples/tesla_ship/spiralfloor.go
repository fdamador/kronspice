// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"encoding/json"
	"fmt"
	"io"
	"math"
	"math/cmplx"

	"github.com/fdamador/kronspice/em"
	"github.com/fdamador/kronspice/material"
)

// Can the coil's magnetic field and that of the floor plates' current act on
// each other (user question, 2026-12-23)? A study beside the design, which
// keeps its flat plates.
//
// Flat plates carry their current radially, so its field circles the column
// while the winding's lies in the (r, z) planes: no mutual inductance. A plate
// cut into spiral arms makes the current go round as well. With dN turns of an
// arm between r and r + dr, a radial current J gives the ring current dN·J
// there, and the arm picks up dN times the voltage per turn at r.
//
// Everything that goes round the axis is a set of coaxial rings with
// Maxwell's mutual inductances (em.MutualCircles): the winding's sections, the
// bottom ball's coil, the arms, and the solid metal (hull skin, skirt, deck,
// sleeve, and the plates when flat), whose circling currents follow from the
// others. The plates are a radial line of cells joined by the quartz.
//
// The column keeps its design line (L and C per metre); the floor changes it
// only by the difference from flat plates. Left out: eddies inside an arm
// (arms taken as narrow), capacitance between arms of one plate, the 6 nH of
// the circling field in the quartz, the primaries' own field. Heights are the
// cutaway's; metal is copper, thicker than its skin depth.

const (
	footHeight = 1.72 // winding's foot above the hull skin [m]
	ballHeight = 1.03 // bottom ball's centre
	shoulderR  = 3.75 // skirt's upper radius
	domeR      = 2.95 // deck radius
	armStart   = 0.1  // inner radius of the arms
)

// ring is a strip going round the axis, given by its cross-section's ends.
type ring struct{ r1, z1, r2, z2 float64 }

func (g ring) width() float64 { return math.Hypot(g.r2-g.r1, g.z2-g.z1) }
func (g ring) mid() float64   { return (g.r1 + g.r2) / 2 }

const subRings = 6

func (g ring) sub(k int) (r, z float64) {
	x := (float64(k) + 0.5) / subRings
	return g.r1 + x*(g.r2-g.r1), g.z1 + x*(g.z2-g.z1)
}

// mutual averages over both strips' widths; a strip's own filaments use the
// thin strip's mean distance, w·e^(−3/2).
func mutual(a, b ring, same bool) (m float64) {
	for i := range subRings {
		ra, za := a.sub(i)
		for j := range subRings {
			rb, zb := b.sub(j)
			d := zb - za
			if same && i == j {
				d = a.width() / subRings * math.Exp(-1.5)
			}
			m += em.MutualCircles(ra, rb, d)
		}
	}
	return m / (subRings * subRings)
}

// SpiralFloor is the ship's floor with arms of Turns turns in each of the three
// plates above the hull skin.
type SpiralFloor struct {
	LayeredColumn
	Ball  PlasmaBall
	Foot  float64 // height of the winding's foot [m]
	BallZ float64
	M     int // radial cells

	cells     []ring // one plate's cells
	zp        [3]float64
	flat, cut floorNet
}

// floorNet is the coaxial system with the solid rings eliminated, at Omega.
// Order of the ports: three plates of M cells, N sections, the ball's coil.
type floorNet struct {
	Omega float64
	Z     [][]complex128 // reduced [Ω per ampere-turn round the axis for cells]
	X     [][]complex128 // solid ring currents per port current
	rs    []float64      // solid rings' resistance
	group []int          // 0 hull skin, 1 to 3 plates from the top, 4 other hull
}

// NewSpiralFloor builds the field part once; twists reuse it.
func NewSpiralFloor(foot float64, m int) (*SpiralFloor, error) {
	return newSpiralFloor(foot, m, WideFloor().N)
}

func newSpiralFloor(foot float64, m, sections int) (*SpiralFloor, error) {
	q := WideFloor()
	q.N = sections
	s := &SpiralFloor{LayeredColumn: q, Foot: foot, BallZ: math.Min(ballHeight, foot/2+0.17), M: m}
	c := plasmaColumnOn(s.SwapColumn)
	s.Ball = c.Ball
	t := s.Layers
	s.zp = [3]float64{t[0].Thick + t[1].Thick + t[2].Thick, t[1].Thick + t[2].Thick, t[2].Thick}
	dr := (floorRadius - rimGap - armStart) / float64(m)
	for j := range m {
		r := armStart + float64(j)*dr
		s.cells = append(s.cells, ring{r, 0, r + dr, 0})
	}
	var err error
	if s.flat, err = s.reduce(true); err != nil {
		return nil, err
	}
	s.cut, err = s.reduce(false)
	return s, err
}

func surfaceR(w float64) float64 { // ρ/δ [Ω]
	return math.Sqrt(w * pcMu0 * material.Copper.Resistivity / 2)
}

func strips(r1, z1, r2, z2 float64, n int) (g []ring) {
	for i := range n {
		a, b := float64(i)/float64(n), float64(i+1)/float64(n)
		g = append(g, ring{r1 + a*(r2-r1), z1 + a*(z2-z1), r1 + b*(r2-r1), z1 + b*(z2-z1)})
	}
	return g
}

// sectionRing is winding section k with its turns.
func (s *SpiralFloor) sectionRing(k int) (ring, float64) {
	dz := s.Len / float64(s.N)
	z := s.Foot + float64(k)*dz
	n := s.Turns / s.Len
	if (float64(k)+0.5)*dz > s.Deck {
		n = s.above().Turns / s.Len
	}
	return ring{s.A, z, s.A, z + dz}, n * dz
}

// solids returns the metal round the axis and each strip's floorNet group.
func (s *SpiralFloor) solids(flat bool) (solid []ring, group []int) {
	add := func(g []ring, k int) {
		for _, x := range g {
			solid, group = append(solid, x), append(group, k)
		}
	}
	deck, top := s.Foot+s.Deck, s.Foot+s.Len
	add(strips(0.02, 0, floorRadius, 0, s.M+2), 0)
	add(strips(floorRadius, 0.01, shoulderR, deck-0.15, 40), 4)
	add(strips(shoulderR, deck-0.15, domeR, deck, 8), 4)
	add(strips(domeR, deck, s.Sleeve, deck, 22), 4)
	add(strips(s.Sleeve, deck, s.Sleeve, top+0.8, 33), 4)
	if flat {
		for p := range 3 {
			for _, c := range s.cells {
				add([]ring{{c.r1, s.zp[p], c.r2, s.zp[p]}}, p+1)
			}
		}
	}
	return solid, group
}

func (s *SpiralFloor) solid(flat bool) []ring { g, _ := s.solids(flat); return g }

func (s *SpiralFloor) reduce(flat bool) (floorNet, error) {
	w := 2 * math.Pi * s.Freq()
	solid, group := s.solids(flat)
	f := floorNet{Omega: w, group: group}
	var port []ring
	var turns []float64
	for p := range 3 {
		for _, c := range s.cells {
			port, turns = append(port, ring{c.r1, s.zp[p], c.r2, s.zp[p]}), append(turns, 1)
		}
	}
	for k := range s.N {
		g, n := s.sectionRing(k)
		port, turns = append(port, g), append(turns, n)
	}
	port = append(port, ring{s.Ball.CoilR, s.BallZ - s.Ball.CoilLen/2, s.Ball.CoilR, s.BallZ + s.Ball.CoilLen/2})
	turns = append(turns, s.Ball.Turns)

	ns, np := len(solid), len(port)
	rs := surfaceR(w)
	a := cmat(ns, ns)
	parallel(ns, func(i int) {
		for j := i; j < ns; j++ {
			a[i][j] = complex(0, w*mutual(solid[i], solid[j], i == j))
		}
	})
	for i := range ns {
		for j := range i {
			a[i][j] = a[j][i]
		}
		f.rs = append(f.rs, rs*2*math.Pi*solid[i].mid()/solid[i].width())
		a[i][i] += complex(f.rs[i], 0)
	}
	b := cmat(ns, np)
	parallel(ns, func(i int) {
		for j := range np {
			b[i][j] = complex(-w*turns[j]*mutual(solid[i], port[j], false), 0) * 1i
		}
	})
	f.X = cmat(ns, np)
	for i := range ns {
		copy(f.X[i], b[i])
	}
	if err := csolve(a, f.X); err != nil {
		return f, err
	}
	// The winding's and the ball coil's own inductances are in their circuits.
	f.Z = cmat(np, np)
	nc := 3 * s.M
	parallel(np, func(i int) {
		for j := range np {
			if i < nc || j < nc {
				f.Z[i][j] = complex(0, w*turns[i]*turns[j]*mutual(port[i], port[j], i == j))
			}
			for k := range ns {
				f.Z[i][j] -= b[k][i] * f.X[k][j] // b = −jωM, so this adds jωM·x
			}
		}
	})
	return f, nil
}

// SpiralCase is one floor and one way of running.
type SpiralCase struct {
	Turns float64    // of each arm; the sign +: round the way the coil's current goes
	Use   [3]float64 // closed share of each layer, top first
	Plate [3]float64 // which plates are twisted, by how much of Turns
	Mode  string     // "up", "down", "open"
	F     float64    // [Hz]; 0: the design frequency
	Bare  bool       // no reference subtracted (twin test)
}

// SpiralResult is per 20 kW forward wave, or per volt of the primary for "open".
type SpiralResult struct {
	In, Load, Winding float64
	Radial            float64      // loss of the current along the plates [W]
	Eddy              [5]float64   // loss of the circling currents, by floorNet group [W]
	Mean, Lo, Hi      float64      // flow at the deck [W]
	Plates            float64      // peak voltage at the plates' centre [V]
	Top               float64      // peak voltage at the top [V]
	Foot              complex128   // current up the winding's foot [A]
	EMF               float64      // voltage the coil induces along the top plate's arms [V]
	ArmsOnCoil        float64      // voltage the arms induce in the whole winding [V]
	Cell              []complex128 // outward current of the cells, three plates [A]
	Section           []complex128
	Ball              complex128
}

func all3() [3]float64 { return [3]float64{1, 1, 1} }

// Solve finds the currents of one case.
func (s *SpiralFloor) Solve(c SpiralCase) (SpiralResult, error) {
	f := c.F
	if f == 0 {
		f = s.Freq()
	}
	w := 2 * math.Pi * f
	var res SpiralResult
	l1, c1, z0, _ := s.Line()
	l2, c2, _, _ := s.above().Line()
	dz := s.Len / float64(s.N)
	N, M := s.N, s.M
	nc := 3 * M
	flat := c.Turns == 0
	net := &s.cut
	if flat {
		net = &s.flat
	}
	// frequency moves by a few per cent: R kept, X in proportion
	at := func(z complex128, w0 float64) complex128 { return complex(real(z), imag(z)*w/w0) }

	// unknowns: V 0..N, section currents, plate nodes, cell currents, ball, foot
	iV := func(k int) int { return k }
	iI := func(k int) int { return N + 1 + k }
	base := 2*N + 1
	pl := base
	iP := func(p, j int) int { // −1: hull
		switch {
		case p == 3 || p == 1 && j == M:
			return -1
		case p != 1 && j == 0:
			return pl
		}
		return base + 1 + p*(M+1) + j
	}
	iJ := func(p, j int) int { return base + 1 + 3*(M+1) + p*M + j }
	iB := base + 1 + 3*(M+1) + nc
	n := iB + 1
	a := cmat(n, n)
	rhs := cmat(n, 1)
	adm := func(i, j int, y complex128) {
		if i >= 0 {
			a[i][i] += y
		}
		if j >= 0 {
			a[j][j] += y
		}
		if i >= 0 && j >= 0 {
			a[i][j] -= y
			a[j][i] -= y
		}
	}
	// branch row: V(i) − V(j) − Σ Z·I = 0; current leaves i
	branch := func(row, i, j int) {
		if i >= 0 {
			a[row][i]++
			a[i][row]++
		}
		if j >= 0 {
			a[row][j]--
			a[j][row]--
		}
	}
	dN := make([]float64, nc) // ring ampere-turns per ampere outward
	for p := range 3 {
		for j := range M {
			dN[p*M+j] = -c.Turns / float64(M) * c.Plate[p]
		}
	}
	portI := make([]int, nc+N+1)
	mult := make([]float64, nc+N+1)
	for i := range nc {
		portI[i], mult[i] = iJ(i/M, i%M), dN[i]
	}
	for k := range N {
		portI[nc+k], mult[nc+k] = iI(k), 1
	}
	portI[nc+N], mult[nc+N] = iB, 1
	if c.Mode != "down" {
		mult[nc+N] = 0
	}
	for i := range portI {
		for j := range portI {
			if mult[i] == 0 || mult[j] == 0 {
				continue
			}
			z := at(net.Z[i][j], net.Omega)
			if !c.Bare && i >= nc && j >= nc {
				z -= complex(0, imag(s.flat.Z[i][j])*w/s.flat.Omega)
			}
			a[portI[i]][portI[j]] -= z * complex(mult[i]*mult[j], 0)
		}
	}
	for k := range N {
		l, cc := l1, c1
		if (float64(k)+0.5)*dz > s.Deck {
			l, cc = l2, c2
		}
		branch(iI(k), iV(k), iV(k+1))
		a[iI(k)][iI(k)] -= complex(2*math.Pi*s.Freq()*l/s.Q*dz, w*l*dz)
		adm(iV(k), -1, complex(0, w*cc*dz/2))
		adm(iV(k+1), -1, complex(0, w*cc*dz/2))
	}
	rs := surfaceR(w)
	dr := s.cells[0].width()
	cellR := make([]float64, nc)
	for p := range 3 {
		for j := range M {
			r := s.cells[j].mid()
			tan := 2 * math.Pi * r * dN[p*M+j] / dr
			cellR[p*M+j] = rs * dr / (2 * math.Pi * r) * (1 + tan*tan)
			branch(iJ(p, j), iP(p, j), iP(p, j+1))
			a[iJ(p, j)][iJ(p, j)] -= complex(cellR[p*M+j], 0)
		}
		q := s.Layers[p]
		for j := 0; j <= M; j++ {
			r := armStart + float64(j)*dr
			ra, rb := math.Max(r-dr/2, armStart), math.Min(r+dr/2, floorRadius-rimGap)
			if j == 0 {
				ra = 0
			}
			y := c.Use[p] * quartzEps * pcEps0 * math.Pi * (rb*rb - ra*ra) / q.Thick
			adm(iP(p, j), iP(p+1, j), complex(1e-12, w*y))
		}
	}
	for p := range 3 {
		for j := 0; j <= M; j++ {
			if raw := base + 1 + p*(M+1) + j; iP(p, j) != raw {
				a[raw][raw] = 1
			}
		}
	}
	// primary: EMF behind a resistance; load
	src := func(from, to int, e, r float64) {
		adm(from, to, complex(1/r, 0))
		if from >= 0 {
			rhs[from][0] -= complex(e/r, 0)
		}
		if to >= 0 {
			rhs[to][0] += complex(e/r, 0)
		}
	}
	vf := math.Sqrt(2 * z0 * s.Ball.Power)
	rc, rp, l := s.Ball.branch(s.Ball.T0)
	zb := complex(rc+rp, w*l)
	yt := complex(0, w*s.Ball.C)
	switch c.Mode {
	case "up":
		src(pl, iV(0), 2*vf, z0)
		adm(iV(N), -1, yt+1/zb)
		a[iB][iB] = 1
	case "down":
		src(-1, iV(N), 2*vf, z0)
		adm(iV(0), pl, yt)
		branch(iB, iV(0), pl)
		a[iB][iB] -= zb
	default:
		src(pl, iV(0), 1, 1e-3)
		a[iB][iB] = 1
	}
	if err := csolve(a, rhs); err != nil {
		return res, err
	}
	x := func(i int) complex128 {
		if i < 0 {
			return 0
		}
		return rhs[i][0]
	}
	abs2 := func(v complex128) float64 { return real(v)*real(v) + imag(v)*imag(v) }
	r0 := z0
	e := 2 * vf
	drv, ref := iV(0), pl
	if c.Mode == "down" {
		drv, ref = iV(N), -1
	}
	if c.Mode == "open" {
		r0, e = 1e-3, 1
	}
	is := (complex(e, 0) - x(drv) + x(ref)) / complex(r0, 0)
	res.In = real((x(drv)-x(ref))*cmplx.Conj(is)) / 2
	switch c.Mode {
	case "up":
		res.Load = abs2(x(iV(N))) / 2 * real(1/zb)
	case "down":
		res.Ball = x(iB)
		res.Load = abs2(res.Ball) / 2 * real(zb)
	}
	for k := range N {
		l := l1
		if (float64(k)+0.5)*dz > s.Deck {
			l = l2
		}
		res.Section = append(res.Section, x(iI(k)))
		res.Winding += abs2(x(iI(k))) / 2 * 2 * math.Pi * s.Freq() * l / s.Q * dz
	}
	d := N / 2
	v, i := (x(iV(d))+x(iV(d+1)))/2, x(iI(d))
	res.Mean = real(v*cmplx.Conj(i)) / 2
	sw := cmplx.Abs(v*i) / 2
	res.Lo, res.Hi = res.Mean-sw, res.Mean+sw
	res.Plates, res.Top, res.Foot = cmplx.Abs(x(pl)), cmplx.Abs(x(iV(N))), x(iI(0))
	for q := range nc {
		res.Cell = append(res.Cell, x(iJ(q/M, q%M)))
		res.Radial += abs2(res.Cell[q]) / 2 * cellR[q]
	}
	cur := make([]complex128, len(portI))
	for q := range portI {
		cur[q] = x(portI[q]) * complex(mult[q], 0)
	}
	for q := range net.X {
		var ir complex128
		for j, cj := range cur {
			ir += net.X[q][j] * cj
		}
		res.Eddy[net.group[q]] += abs2(ir) / 2 * net.rs[q]
	}
	var emf, back complex128
	for q := range nc {
		for k := nc; k < len(cur); k++ {
			z := at(net.Z[q][k], net.Omega)
			if q < M {
				emf += z * cur[k] * complex(dN[q], 0)
			}
			if k < nc+N {
				back += z * cur[q]
			}
		}
	}
	res.EMF, res.ArmsOnCoil = cmplx.Abs(emf), cmplx.Abs(back)
	return res, nil
}

// Peak is the open-top resonance [Hz] near the coil's quarter wave.
func (s *SpiralFloor) Peak(c SpiralCase) (f, top float64, err error) {
	c.Mode = "open"
	f0 := s.Freq()
	at := func(f float64) float64 {
		c.F = f
		r, e := s.Solve(c)
		if e != nil {
			err = e
		}
		return r.Top
	}
	var scan [60]float64
	parallel(len(scan), func(i int) { // 0.3 % apart, under the 0.5 % line width
		q := c
		q.F = f0 * (0.96 + 0.003*float64(i))
		if r, e := s.Solve(q); e == nil {
			scan[i] = r.Top
		}
	})
	best := 0
	for i, v := range scan {
		if v > scan[best] {
			best = i
		}
	}
	f = f0 * (0.96 + 0.003*float64(best))
	lo, hi := f-0.003*f0, f+0.003*f0
	const g = 0.6180339887498949
	x1, x2 := hi-g*(hi-lo), lo+g*(hi-lo)
	y1, y2 := at(x1), at(x2)
	for range 16 {
		if y1 > y2 {
			hi, x2, y2 = x2, x1, y1
			x1 = hi - g*(hi-lo)
			y1 = at(x1)
		} else {
			lo, x1, y1 = x1, x2, y2
			x2 = lo + g*(hi-lo)
			y2 = at(x2)
		}
	}
	f = (lo + hi) / 2
	return f, at(f), err
}

// TiltTurns bounds how far round the axis the displacement current can go when
// the plates are tilted by angle a [rad]: it crosses the quartz once, t·tan(a)
// sideways, at the mean of 1/2πr over the plate.
func (s *SpiralFloor) TiltTurns(layer int, a float64) float64 {
	return s.Layers[layer].Thick * math.Tan(a) / (math.Pi * (floorRadius - rimGap))
}

func cmat(n, m int) [][]complex128 {
	a := make([][]complex128, n)
	b := make([]complex128, n*m)
	for i := range a {
		a[i] = b[i*m : (i+1)*m]
	}
	return a
}

func parallel(n int, f func(i int)) {
	const w = 4
	done := make(chan struct{}, w)
	for k := range w {
		go func() {
			for i := k; i < n; i += w {
				f(i)
			}
			done <- struct{}{}
		}()
	}
	for range w {
		<-done
	}
}

// csolve solves a·x = b in place by elimination with partial pivoting on rows
// scaled to their largest entry.
func csolve(a, b [][]complex128) error {
	n := len(a)
	for i := range n {
		m := 0.
		for _, v := range a[i] {
			m = math.Max(m, cmplx.Abs(v))
		}
		if m == 0 {
			return fmt.Errorf("spiral floor: empty equation %d", i)
		}
		for j := range a[i] {
			a[i][j] /= complex(m, 0)
		}
		for j := range b[i] {
			b[i][j] /= complex(m, 0)
		}
	}
	for k := range n {
		p, m := k, 0.
		for i := k; i < n; i++ {
			if v := cmplx.Abs(a[i][k]); v > m {
				p, m = i, v
			}
		}
		if m < 1e-300 {
			return fmt.Errorf("spiral floor: singular at %d", k)
		}
		a[k], a[p], b[k], b[p] = a[p], a[k], b[p], b[k]
		inv := 1 / a[k][k]
		for i := k + 1; i < n; i++ {
			if a[i][k] == 0 {
				continue
			}
			q := a[i][k] * inv
			ai, ak := a[i], a[k]
			for j := k + 1; j < n; j++ {
				if ak[j] != 0 {
					ai[j] -= q * ak[j]
				}
			}
			for j := range b[i] {
				b[i][j] -= q * b[k][j]
			}
		}
	}
	for k := n - 1; k >= 0; k-- {
		for i := k + 1; i < n; i++ {
			if a[k][i] != 0 {
				for j := range b[k] {
					b[k][j] -= a[k][i] * b[i][j]
				}
			}
		}
		for j := range b[k] {
			b[k][j] /= a[k][k]
		}
	}
	return nil
}

var spiralTurns = []float64{0.25, 1, 3, 10, 20, 30}

func writeSpiralFloor(out io.Writer) error { return spiralReport(out, nil) }

func writeSpiralFloorJSON(out io.Writer) error {
	doc := map[string]any{}
	if err := spiralReport(io.Discard, doc); err != nil {
		return err
	}
	return json.NewEncoder(out).Encode(doc)
}

func spiralReport(out io.Writer, doc map[string]any) error {
	s, err := NewSpiralFloor(footHeight, 60)
	if err != nil {
		return err
	}
	fmt.Fprintf(out, "Floor plates cut into spiral arms, beside the flat design; %.2f kHz, winding's foot %.3g m above the hull skin\n", s.Freq()/1e3, s.Foot)
	loss := func(r SpiralResult) float64 {
		t := r.Radial
		for _, e := range r.Eddy {
			t += e
		}
		return t
	}
	rows := []map[string]float64{}
	line := func(n float64) error {
		row := map[string]float64{"turns": n}
		for _, m := range []string{"up", "down"} {
			c := SpiralCase{Turns: n, Use: all3(), Plate: all3(), Mode: m}
			r, err := s.Solve(c)
			if err != nil {
				return err
			}
			if n == 0 {
				fmt.Fprintf(out, "  flat, %-4s: foot %.4g A, plates at %.4g V; flow %+.4g kW (%+.3g to %+.3g); ball %.5g kW\n", m, cmplx.Abs(r.Foot), r.Plates, r.Mean/1e3, r.Lo/1e3, r.Hi/1e3, r.Load/1e3)
				fmt.Fprintf(out, "     lost in the metal: circling currents in the top, middle, lower plate and hull skin %.3g, %.3g, %.3g, %.3g mW, rest of the hull %.3g mW; current along the plates %.3g mW; books %.1e of the input\n",
					r.Eddy[1]*1e3, r.Eddy[2]*1e3, r.Eddy[3]*1e3, r.Eddy[0]*1e3, r.Eddy[4]*1e3, r.Radial*1e3, (r.In-r.Load-r.Winding-loss(r))/r.In)
			} else {
				fmt.Fprintf(out, "  %+6.2f turns, %-4s: plates at %6.4g V; coil puts %.3g V on the top plate's arms, arms put %.3g V on the coil; flow %+.5g kW; ball %.5g kW; lost in the floor and hull %.3g W\n", n, m, r.Plates, r.EMF, r.ArmsOnCoil, r.Mean/1e3, r.Load/1e3, loss(r))
			}
			row[m], row[m+"_plates"], row[m+"_emf"], row[m+"_back"], row[m+"_loss"] = r.Mean, r.Plates, r.EMF, r.ArmsOnCoil, loss(r)
		}
		for _, u := range []struct {
			n   string
			use [3]float64
		}{{"all", all3()}, {"s15", [3]float64{0, 0, 0.15}}} {
			f, top, err := s.Peak(SpiralCase{Turns: n, Use: u.use, Plate: all3()})
			if err != nil {
				return err
			}
			row["f_"+u.n], row["top_"+u.n] = f, top
		}
		fmt.Fprintf(out, "     open top: %.3f kHz with all switches closed (step-up %.0f), %.3f kHz with S-15 alone (%.0f); range %.2f %%\n",
			row["f_all"]/1e3, row["top_all"], row["f_s15"]/1e3, row["top_s15"], (row["f_s15"]/row["f_all"]-1)*100)
		rows = append(rows, row)
		return nil
	}
	if err := line(0); err != nil {
		return err
	}
	for _, n := range spiralTurns {
		for _, g := range []float64{1, -1} {
			if err := line(g * n); err != nil {
				return err
			}
		}
	}
	fmt.Fprintf(out, "\ntilted plates: the displacement current goes round at most %.1e of a turn at 45° (top layer), %.1e (bottom layer)\n", s.TiltTurns(0, math.Pi/4), s.TiltTurns(2, math.Pi/4))

	low, err := NewSpiralFloor(0.3, 60)
	if err != nil {
		return err
	}
	fmt.Fprintf(out, "\nthe same with the winding's foot %.2g m above the hull skin\n", low.Foot)
	for _, n := range []float64{0, 1, -1, 3, -3} {
		c := SpiralCase{Turns: n, Use: all3(), Plate: all3(), Mode: "up"}
		r, err := low.Solve(c)
		if err != nil {
			return err
		}
		f, _, err := low.Peak(c)
		if err != nil {
			return err
		}
		fmt.Fprintf(out, "  %+3.0f turns, up: plates at %.4g V; coil puts %.3g V on the arms, arms put %.3g V on the coil; flow %+.5g kW; open top %.3f kHz; lost in the floor and hull %.3g W\n", n, r.Plates, r.EMF, r.ArmsOnCoil, r.Mean/1e3, f/1e3, loss(r))
	}
	if doc != nil {
		doc["rows"], doc["f0"] = rows, s.Freq()
	}
	return nil
}
