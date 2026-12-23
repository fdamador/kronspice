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
)

// Where the Tesla column's magnetic field comes from, and what the floor
// plates' electric field does to E×B (user questions, 2026-12-22). Load at the
// top; the column of teslaswap.go with its one-way wave.
//
// Magnetic field. The winding is the only source that matters. Its current I
// does two things at once: it goes round (n turns per metre), giving a field
// along the axis inside, B = μ0·n·I, which comes back down between winding and
// hull (flux-tight hull: −μ0·n·I·a²/(b²−a²)); and it climbs, a net current I up
// the column, giving a field that circles it, B = μ0·I/2πr (Ampère). The return
// current in the hull closes both. Only the circling part makes E×B run up;
// the axial part turns E×B round the column.
//
// Electric field. Quasi-static (the hull is 10³ times shorter than the free
// wavelength): Laplace's equation in (r, z), solved once with the column at
// its wave voltage and the plates at zero, once with the plates alone.

// TeslaField is the geometry of the field solve; heights from the winding's foot.
type TeslaField struct {
	SwapColumn
	H        float64 // grid step [m]
	Unit     float64 // height of the drive unit, foot to top plate [m]
	Roof     float64 // hull roof above the winding [m]
	Floor    float64 // hull floor below the lowest plate [m]
	HullEdge float64 // inner radius of the plates on the hull [m]
	CoilEdge float64 // outer radius of the plates on the coil [m]
}

// DefaultTeslaField overlaps the plates between 0.80 and 0.98 m: 1.0 m² a gap,
// as TeslaColumn declares.
func DefaultTeslaField(h float64) TeslaField {
	return TeslaField{SwapColumn: DefaultSwapColumn(), H: h, Unit: 0.6, Roof: 0.6, Floor: 0.1, HullEdge: 0.8, CoilEdge: 0.98}
}

// FieldMap holds both solutions. Potentials are phasors with the foot's
// voltage (and current) as phase 0.
type FieldMap struct {
	G          TeslaField
	NR, NZ, J0 int // J0 is the row of the winding's foot
	Omega      float64
	IPeak, VPl float64
	Col        []complex128 // column at its wave voltage, plates at 0
	Plates     []complex128 // plates at their voltage, column at 0
}

func (m *FieldMap) at(i, j int) int   { return j*(m.NR+1) + i }
func (m *FieldMap) row(z float64) int { return m.J0 + int(math.Round(z/m.G.H)) }

// Phase is the wave's lag at height z of the winding.
func (g TeslaField) Phase(z float64) float64 {
	_, _, _, v1 := g.Line()
	_, _, _, v2 := g.above().Line()
	z = math.Max(0, math.Min(z, g.Len))
	return 2 * math.Pi * g.Freq() * (math.Min(z, g.Deck)/v1 + math.Max(0, z-g.Deck)/v2)
}

// Current is the current up the column [A], phasor.
func (m *FieldMap) Current(z float64) complex128 {
	return cmplx.Rect(m.IPeak, -m.G.Phase(z))
}

// SolveField computes both potentials.
func (g TeslaField) SolveField() (*FieldMap, error) {
	_, _, z0, _ := g.Line()
	stack := float64(g.Plates-1) * g.PlateGap
	depth := g.Unit + stack + g.Floor
	cells := func(x float64) int { return int(math.Round(x / g.H)) }
	m := &FieldMap{G: g, NR: cells(g.Hull), NZ: cells(depth) + cells(g.Len) + cells(g.Roof), J0: cells(depth),
		Omega: 2 * math.Pi * g.Freq(), IPeak: g.VPeak / z0}
	m.VPl = m.IPeak / (m.Omega * g.CPlates())
	n := (m.NR + 1) * (m.NZ + 1)
	const free, hull, column, plate = 0, 1, 2, 3
	kind := make([]byte, n)
	for j := 0; j <= m.NZ; j++ {
		for i := 0; i <= m.NR; i++ {
			switch {
			case i == m.NR, j == 0, j == m.NZ, j >= m.row(g.Deck) && i >= cells(g.Sleeve):
				kind[m.at(i, j)] = hull
			case i == cells(g.A) && j >= m.J0 && j <= m.row(g.Len), i < cells(g.A) && (j == m.J0 || j == m.row(g.Len)):
				kind[m.at(i, j)] = column
			}
		}
	}
	for p := 0; p < g.Plates; p++ { // p = 0 is the top plate, on the hull
		j := m.row(-g.Unit - float64(p)*g.PlateGap)
		for i := 0; i <= m.NR; i++ {
			if p%2 == 0 && i >= cells(g.HullEdge) {
				kind[m.at(i, j)] = hull
			}
			if p%2 == 1 && i <= cells(g.CoilEdge) {
				kind[m.at(i, j)] = plate
			}
		}
	}
	solve := func(val func(k byte, z float64) float64) ([]float64, error) {
		u := make([]float64, n)
		for j := 0; j <= m.NZ; j++ {
			for i := 0; i <= m.NR; i++ {
				if k := kind[m.at(i, j)]; k != free {
					u[m.at(i, j)] = val(k, float64(j-m.J0)*g.H)
				}
			}
		}
		return u, m.laplace(u, kind)
	}
	pick := func(k byte, v float64) func(byte, float64) float64 {
		return func(q byte, _ float64) float64 {
			if q == k {
				return v
			}
			return 0
		}
	}
	wave := func(part func(float64) float64) func(byte, float64) float64 {
		return func(q byte, z float64) float64 {
			if q == column {
				return g.VPeak * part(g.Phase(z))
			}
			return 0
		}
	}
	re, err := solve(wave(math.Cos))
	if err != nil {
		return nil, err
	}
	im, err := solve(wave(func(x float64) float64 { return -math.Sin(x) }))
	if err != nil {
		return nil, err
	}
	pl, err := solve(pick(plate, m.VPl))
	if err != nil {
		return nil, err
	}
	m.Col, m.Plates = make([]complex128, n), make([]complex128, n)
	for k := range m.Col {
		m.Col[k] = complex(re[k], im[k])
		// The current reaches the coil's plates from the hull's: V = −I/(iωC).
		m.Plates[k] = complex(0, pl[k])
	}
	return m, nil
}

// laplace solves the axisymmetric finite-volume Laplace equation at the free
// nodes by conjugate gradients with a diagonal preconditioner.
func (m *FieldMap) laplace(u []float64, kind []byte) error {
	w := m.NR + 1
	rad := make([]float64, w) // link i → i+1, over 2πh
	ax := make([]float64, w)
	for i := range rad {
		rad[i] = float64(i) + 0.5
		ax[i] = float64(i)
	}
	ax[0] = 0.125
	diag := func(i int) float64 {
		d := 2*ax[i] + rad[i]
		if i > 0 {
			d += rad[i-1]
		}
		return d
	}
	apply := func(x, y []float64) {
		for j := 1; j < m.NZ; j++ {
			for i := 0; i < m.NR; i++ {
				k := j*w + i
				if kind[k] != 0 {
					y[k] = 0
					continue
				}
				s := diag(i)*x[k] - ax[i]*(x[k-w]+x[k+w]) - rad[i]*x[k+1]
				if i > 0 {
					s -= rad[i-1] * x[k-1]
				}
				y[k] = s
			}
		}
	}
	dot := func(a, b []float64) (s float64) {
		for k := range a {
			s += a[k] * b[k]
		}
		return s
	}
	n := len(u)
	r, z, p, q := make([]float64, n), make([]float64, n), make([]float64, n), make([]float64, n)
	apply(u, r)
	for k := range r {
		r[k] = -r[k]
	}
	pre := func() {
		for k := range z {
			z[k] = r[k] / diag(k%w)
		}
	}
	pre()
	copy(p, z)
	rz := dot(r, z)
	stop := rz * 1e-20
	for range 20000 {
		if rz <= stop {
			return nil
		}
		apply(p, q)
		a := rz / dot(p, q)
		for k := range u {
			u[k] += a * p[k]
			r[k] -= a * q[k]
		}
		pre()
		next := dot(r, z)
		for k := range p {
			p[k] = z[k] + next/rz*p[k]
		}
		rz = next
	}
	return fmt.Errorf("field solve did not converge")
}

// E returns the field phasor (radial, axial) of solution u at a node [V/m].
func (m *FieldMap) E(u []complex128, i, j int) (er, ez complex128) {
	h := complex(2*m.G.H, 0)
	if i > 0 && i < m.NR {
		er = (u[m.at(i-1, j)] - u[m.at(i+1, j)]) / h
	}
	if j > 0 && j < m.NZ {
		ez = (u[m.at(i, j-1)] - u[m.at(i, j+1)]) / h
	}
	return er, ez
}

// Up integrates E_r·B_circ/μ0 of solution u over the ring from the winding to
// the wall at height z ≥ 0: mean upward power and its 2f swing [W].
func (m *FieldMap) Up(u []complex128, z float64) (mean, swing float64) {
	j := m.row(z)
	i0, i1 := int(math.Round(m.G.A/m.G.H)), m.NR
	if z > m.G.Deck {
		i1 = int(math.Round(m.G.Sleeve / m.G.H))
	}
	var v complex128 // ∫E_r dr on cell faces; B_circ·2πr/μ0 = I
	for i := i0; i < i1; i++ {
		v += u[m.at(i, j)] - u[m.at(i+1, j)]
	}
	c := m.Current(z)
	return real(v*cmplx.Conj(c)) / 2, cmplx.Abs(v*c) / 2
}

// B gives the peak fields [T] of the winding's current i with n turns/m in a
// wall of radius b: along the axis inside and outside, circling at radius r.
func (t TeslaColumn) B(i, r float64) (inside, outside, circ float64) {
	n := t.Turns / t.Len
	inside = pcMu0 * n * i
	outside = -inside * t.A * t.A / (t.Hull*t.Hull - t.A*t.A)
	return inside, outside, pcMu0 * i / (2 * math.Pi * r)
}

// HelixB sums Biot–Savart over the real winding (free space, no hull) and
// averages round the column: axial and circling field at (r, z) for current i.
func (t TeslaColumn) HelixB(i, r, z float64) (axial, circ float64) {
	const seg, around = 36, 8
	pt := func(k int) [3]float64 {
		th := 2 * math.Pi * float64(k) / seg
		return [3]float64{t.A * math.Cos(th), t.A * math.Sin(th), t.Len * float64(k) / (seg * t.Turns)}
	}
	last := int(math.Round(seg * t.Turns))
	for q := range around {
		s, c := math.Sincos(2 * math.Pi * (float64(q) + 0.3) / around)
		p := [3]float64{r * c, r * s, z}
		for k := range last {
			b := em.SegmentB(pt(k), pt(k+1), p, i)
			axial += b[2] / around
			circ += (b[1]*c - b[0]*s) / around
		}
	}
	return axial, circ
}

func writeTeslaField(out io.Writer) error {
	g := DefaultTeslaField(0.01)
	m, err := g.SolveField()
	if err != nil {
		return err
	}
	fmt.Fprintf(out, "Magnetic field of the column, peak, at %.4g A\n", m.IPeak)
	for _, c := range []struct {
		name string
		t    TeslaColumn
		r    []float64
	}{{"below the deck", g.TeslaColumn, []float64{0.25, 0.5, 1, 1.5, 2}}, {"in the sleeve", g.above(), []float64{0.25, 0.5, 0.75}}} {
		in, ret, _ := c.t.B(m.IPeak, 1)
		fmt.Fprintf(out, "  %s (%.0f turns/m): along the axis inside %.4g mT, coming back outside %.4g mT\n", c.name, c.t.Turns/c.t.Len, in*1e3, ret*1e3)
		for _, r := range c.r {
			_, _, circ := c.t.B(m.IPeak, r)
			fmt.Fprintf(out, "    r %.2f m: circling %.4g µT; E×B runs round the column %.3g times as strongly as up\n", r, circ*1e6, math.Abs(ret)/circ)
		}
	}
	ax, ci := g.HelixB(m.IPeak, 0.5, 2.5)
	ain, cin := g.HelixB(m.IPeak, 0.05, 2.5)
	wire := pcMu0 * m.IPeak / (2 * math.Pi * 0.5) * 2.5 / math.Hypot(2.5, 0.5)
	fmt.Fprintf(out, "  Biot–Savart over all 1000 turns, no hull, half way up: inside %.4g mT along, %.2g µT circling;\n", ain*1e3, cin*1e6)
	fmt.Fprintf(out, "    at 0.5 m circling %.4g µT (a straight 5 m wire with the same current %.4g µT), along %.3g µT\n", ci*1e6, wire*1e6, ax*1e6)

	fmt.Fprintf(out, "\nElectric field of the floor plates (%d plates, %.4g kV peak, a quarter cycle from the column's voltage)\n", g.Plates, m.VPl/1e3)
	fmt.Fprintf(out, "  in the gaps %.3g MV/m, straight up and down\n", m.VPl/g.PlateGap/1e6)
	for _, z := range []float64{-0.4, 0, 0.5, 1.25} {
		var ep, ec float64
		j := m.row(z)
		for i := int(g.A/g.H) + 1; i < m.NR; i++ {
			a, b := m.E(m.Plates, i, j)
			ep = math.Max(ep, math.Hypot(cmplx.Abs(a), cmplx.Abs(b)))
			a, b = m.E(m.Col, i, j)
			ec = math.Max(ec, math.Hypot(cmplx.Abs(a), cmplx.Abs(b)))
		}
		fmt.Fprintf(out, "  height %+.2f m: strongest outside the winding, plates %.3g V/m, column %.3g V/m, ratio %.1e\n", z, ep, ec, ep/ec)
	}
	fmt.Fprintf(out, "  upward power through a level surface, column / plates:\n")
	for _, z := range []float64{0.02, 0.5, 1.25, 2.4, 4} {
		a, _ := m.Up(m.Col, z)
		b, bs := m.Up(m.Plates, z)
		fmt.Fprintf(out, "    height %.2f m: %.4g MW / %.2g W (swing %.2g W)\n", z, a/1e6, b, bs)
	}
	fmt.Fprintf(out, "  in and out of the gaps sideways: ±%.4g MW, mean 0 (%.2g of the upward flow)\n",
		m.VPl*m.IPeak/2/1e6, m.VPl/g.VPeak)
	j := m.row(-0.3)
	fmt.Fprintf(out, "  the column's own field below its foot, half way down to the top plate: %s\n", func() string {
		s := ""
		for _, r := range []float64{0.5, 1, 1.5} {
			er, ez := m.E(m.Col, int(math.Round(r/g.H)), j)
			s += fmt.Sprintf("r %.1f m %.3g MV/m, %.0f° from level; ", r, math.Hypot(cmplx.Abs(er), cmplx.Abs(ez))/1e6, math.Atan2(cmplx.Abs(ez), cmplx.Abs(er))*180/math.Pi)
		}
		return s[:len(s)-2]
	}())
	return nil
}

// writeTeslaFieldJSON writes the two solutions, thinned, for the figures.
func writeTeslaFieldJSON(out io.Writer) error {
	g := DefaultTeslaField(0.01)
	m, err := g.SolveField()
	if err != nil {
		return err
	}
	const thin = 2
	var r, z, phase []float64
	var colRe, colIm, pl [][]float64
	for i := 0; i <= m.NR; i += thin {
		r = append(r, float64(i)*g.H)
	}
	for j := 0; j <= m.NZ; j += thin {
		zj := float64(j-m.J0) * g.H
		z = append(z, zj)
		phase = append(phase, g.Phase(zj))
		var a, b, c []float64
		for i := 0; i <= m.NR; i += thin {
			k := m.at(i, j)
			a, b, c = append(a, real(m.Col[k])), append(b, imag(m.Col[k])), append(c, imag(m.Plates[k]))
		}
		colRe, colIm, pl = append(colRe, a), append(colIm, b), append(pl, c)
	}
	return json.NewEncoder(out).Encode(map[string]any{"r": r, "z": z, "phase": phase, "ipeak": m.IPeak,
		"vplates": m.VPl, "col_re": colRe, "col_im": colIm, "plates": pl})
}
