// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

// Part 10: a sheet of hats with the field's direction wound once round the
// middle, the circuit form of a vortex (Nielsen & Olesen 1973 without the
// gauge field; the vortex of a neutral superfluid).
//
// Each cell is a hat delta with all three corners free. Neighbours are joined
// corner to corner by three equal inductors Lc. With star fluxes λ_k at the
// corners (φ_k = λ_k − λ_{k+1}, Σλ_k = 0), Σλ_k² = Φ²/2, so a link stores
// |ΔΦ|²/(4Lc) at every direction of ΔΦ and the sheet's energy is
//
//	E = Σ_links |ΔΦ|²/4Lc + Σ_cells (−¾aΦ² + (9/32)bΦ⁴).
//
// Its continuum limit is ξ²∇²f = −f(1 − f²) (+ winding) with f = Φ/v and
// ξ² = 1/(3aLc) cells². A wave on the sheet has c²= 1/(3CLc) cells²/s², so
// ξ = √2·c/ω_h: the length is fixed by the boson's own tone.
type Sheet struct {
	H    Hat
	N    int     // cells per side; even puts the middle between four cells
	Xi   float64 // healing length ξ [cells]
	Wind int     // turns of the field's direction round the middle
}

func (s Sheet) Lc() float64 { return 1 / (3 * s.H.A * s.Xi * s.Xi) }

// At is a cell's place [cells] from the middle.
func (s Sheet) At(i, j int) (x, y float64) {
	m := float64(s.N-1) / 2
	return float64(i) - m, float64(j) - m
}

// Begin is the starting field: full strength everywhere, wound Wind times.
// No void is put in.
func (s Sheet) Begin(i, j int) (x, y float64) {
	px, py := s.At(i, j)
	th := float64(s.Wind)*math.Atan2(py, px) + 0.2
	return s.H.V * math.Cos(th), s.H.V * math.Sin(th)
}

func star(x, y float64, k int) float64 { // λ_k = (φ_k − φ_{k−1})/3
	c, sn := axis(k)
	d, e := axis((k + 2) % 3)
	return ((c-d)*x + (sn-e)*y) / 3
}

// Build makes the sheet; r is the loss resistor across each branch.
func (s Sheet) Build(r float64) (*circuit.Circuit, error) {
	h := s.H
	b := circuit.NewBuilder("Sheet of Higgs hats with a wound field")
	if h.Points == 0 {
		h.Points = 400
	}
	curve := h.reactor(2.5 * h.V)
	node := func(i, j, k int) string {
		if i == 0 && j == 0 && k%3 == 2 {
			return "0"
		}
		return fmt.Sprintf("n%d_%d_%d", i, j, k%3)
	}
	for i := 0; i < s.N; i++ {
		for j := 0; j < s.N; j++ {
			x, y := s.Begin(i, j)
			for k := 0; k < 3; k++ {
				c, sn := axis(k)
				phi := c*x + sn*y
				p, n, id := node(i, j, k), node(i, j, k+1), fmt.Sprintf("%d_%d_%d", i, j, k)
				b.CapacitorIC("C"+id, p, n, h.C, 0)
				b.Resistor("R"+id, p, n, r)
				b.Add(circuit.Element{Name: "L" + id, Kind: circuit.NonlinearInductor, Curve: curve, Smooth: true,
					IC: h.A*phi + h.B*phi*phi*phi, HasIC: true}, p, n)
				b.VCVS("E"+id, "x"+id, "0", p, n, 1) // the negative coil, as in Hat.Build
				b.InductorIC("LN"+id, "x"+id, "y"+id, 1/(2*h.A), 2*h.A*phi)
				b.VoltageSource("VN"+id, "y"+id, "0", 0)
				b.CCCS("F"+id, p, n, "VN"+id, -1)
				for _, q := range [2][2]int{{i + 1, j}, {i, j + 1}} {
					if q[0] < s.N && q[1] < s.N {
						u, w := s.Begin(q[0], q[1])
						b.InductorIC(fmt.Sprintf("LC%s_%d_%d", id, q[0], q[1]), p, node(q[0], q[1], k), s.Lc(),
							(star(x, y, k)-star(u, w, k))/s.Lc())
					}
				}
			}
		}
	}
	return b.BuildTransient()
}

// Field is the settled sheet, [i][j] in units of v.
type Field struct {
	X, Y           [][]float64
	Heat, Mismatch float64 // resistor heat and ledger mismatch [J]
}

// Settle runs the circuit until the losses have taken the ringing out.
func (s Sheet) Settle(periods, perPeriod float64) (*Field, error) {
	T := 2 * math.Pi / s.H.Wh
	c, err := s.Build(1 / (s.H.Wh * s.H.C))
	if err != nil {
		return nil, err
	}
	o := tight()
	o.RelTol, o.AbsTol, o.VnTol = 1e-6, 1e-9, 1e-7 // hundreds of cells: amperes and tens of volts
	w, err := analysis.Tran(c, analysis.TranSpec{Step: T / perPeriod, Stop: periods * T, MaxStep: T / perPeriod, UIC: true}, o)
	if err != nil {
		return nil, err
	}
	f := &Field{Heat: w.Ledger.EnergyDissipated, Mismatch: w.Ledger.IntegrationMismatch}
	n := len(w.Time) - 1
	for i := 0; i < s.N; i++ {
		f.X, f.Y = append(f.X, make([]float64, s.N)), append(f.Y, make([]float64, s.N))
		for j := 0; j < s.N; j++ {
			var p [3]float64
			for k := range p {
				cur, ok := w.ElementCurrent(fmt.Sprintf("LN%d_%d_%d", i, j, k))
				if !ok {
					return nil, fmt.Errorf("no current for cell %d, %d", i, j)
				}
				p[k] = cur[n] / (2 * s.H.A) / s.H.V
			}
			f.X[i][j], f.Y[i][j] = clarke(p[0], p[1], p[2])
		}
	}
	return f, nil
}

// Energy of a sheet state [J], from the formula above.
func (s Sheet) Energy(f *Field) float64 {
	v, e := s.H.V, 0.0
	for i := 0; i < s.N; i++ {
		for j := 0; j < s.N; j++ {
			e += s.H.U(v*f.X[i][j], v*f.Y[i][j], -1)
			for _, q := range [2][2]int{{i + 1, j}, {i, j + 1}} {
				if q[0] < s.N && q[1] < s.N {
					dx, dy := f.X[q[0]][q[1]]-f.X[i][j], f.Y[q[0]][q[1]]-f.Y[i][j]
					e += v * v * (dx*dx + dy*dy) / (4 * s.Lc())
				}
			}
		}
	}
	return e
}

// Start is the sheet's starting field in units of v.
func (s Sheet) Start() *Field {
	f := &Field{}
	for i := 0; i < s.N; i++ {
		f.X, f.Y = append(f.X, make([]float64, s.N)), append(f.Y, make([]float64, s.N))
		for j := 0; j < s.N; j++ {
			x, y := s.Begin(i, j)
			f.X[i][j], f.Y[i][j] = x/s.H.V, y/s.H.V
		}
	}
	return f
}

// Relax finds the resting state of the same energy without a circuit
// (damped descent), as the check on Settle.
func (s Sheet) Relax(steps int) *Field {
	f := s.Start()
	g := s.Xi * s.Xi
	dt := 0.2 / g
	if dt > 0.2 {
		dt = 0.2
	}
	for ; steps > 0; steps-- {
		n := &Field{}
		for i := 0; i < s.N; i++ {
			n.X, n.Y = append(n.X, make([]float64, s.N)), append(n.Y, make([]float64, s.N))
			for j := 0; j < s.N; j++ {
				x, y := f.X[i][j], f.Y[i][j]
				m := 1 - x*x - y*y
				fx, fy := m*x, m*y
				for _, q := range [4][2]int{{i + 1, j}, {i, j + 1}, {i - 1, j}, {i, j - 1}} {
					if q[0] >= 0 && q[1] >= 0 && q[0] < s.N && q[1] < s.N {
						fx += g * (f.X[q[0]][q[1]] - x)
						fy += g * (f.Y[q[0]][q[1]] - y)
					}
				}
				n.X[i][j], n.Y[i][j] = x+dt*fx, y+dt*fy
			}
		}
		f = n
	}
	return f
}

// Radial is the round continuum vortex f(r), r in units of ξ:
// f″ + f′/r − f/r² + f(1 − f²) = 0, f(0) = 0, f(∞) = 1, by shooting on f′(0).
func Radial(h, stop float64) (r, f []float64) {
	shoot := func(s float64) ([]float64, []float64, bool) {
		x, y, d := 1e-3, 1e-3*s, s
		R, F := []float64{x}, []float64{y}
		acc := func(x, y, d float64) float64 { return -d/x + y/(x*x) - y*(1-y*y) }
		for x < stop {
			k1, l1 := d, acc(x, y, d)
			k2, l2 := d+h/2*l1, acc(x+h/2, y+h/2*k1, d+h/2*l1)
			k3, l3 := d+h/2*l2, acc(x+h/2, y+h/2*k2, d+h/2*l2)
			k4, l4 := d+h*l3, acc(x+h, y+h*k3, d+h*l3)
			y += h / 6 * (k1 + 2*k2 + 2*k3 + k4)
			d += h / 6 * (l1 + 2*l2 + 2*l3 + l4)
			x += h
			if y > 1 {
				return R, F, true
			}
			if d < 0 {
				return R, F, false
			}
			R, F = append(R, x), append(F, y)
		}
		return R, F, true
	}
	lo, hi := 0.3, 1.0
	for i := 0; i < 60; i++ {
		m := (lo + hi) / 2
		if _, _, over := shoot(m); over {
			hi = m
		} else {
			lo = m
		}
	}
	r, f, _ = shoot(hi)
	return r, f
}

// Winding counts the turns of the field's direction round the square of
// cells at distance d from the edge.
func (s Sheet) Winding(f *Field, d int) float64 {
	var th []float64
	add := func(i, j int) { th = append(th, math.Atan2(f.Y[i][j], f.X[i][j])) }
	a, b := d, s.N-1-d
	for i := a; i < b; i++ {
		add(i, a)
	}
	for j := a; j < b; j++ {
		add(b, j)
	}
	for i := b; i > a; i-- {
		add(i, b)
	}
	for j := b; j > a; j-- {
		add(a, j)
	}
	t := 0.0
	for k := range th {
		t += math.Remainder(th[(k+1)%len(th)]-th[k], 2*math.Pi)
	}
	return t / (2 * math.Pi)
}

func vortexPart(dir string) error {
	h := NewHat(MHiggs, VEV())
	s := Sheet{H: h, N: 20, Xi: 2, Wind: 1}
	fmt.Printf("\nPart 10. The field wound once round a point (%d x %d hats, healing length %.0f cells)\n", s.N, s.N, s.Xi)
	f, err := s.Settle(8, 100)
	if err != nil {
		return err
	}
	g := s.Relax(6000)
	r, fr := Radial(0.002, 9)
	at := func(x float64) float64 { return fr[min(len(fr)-1, int(x/0.002))] }
	half := 0.0
	for i := range fr {
		if fr[i] < 0.5 {
			half = r[i]
		}
	}
	var rows, twist [][]float64
	worst, worstR, worstT := 0.0, 0.0, 0.0
	for i := 0; i < s.N; i++ {
		for j := 0; j < s.N; j++ {
			x, y := s.At(i, j)
			q := math.Hypot(x, y)
			a := math.Hypot(f.X[i][j], f.Y[i][j])
			worst = math.Max(worst, math.Hypot(f.X[i][j]-g.X[i][j], f.Y[i][j]-g.Y[i][j]))
			if q < 5 { // away from the free edge
				worstR = math.Max(worstR, math.Abs(a-at(q/s.Xi)))
			}
			rows = append(rows, []float64{x, y, f.X[i][j], f.Y[i][j], q / s.Xi, a, at(q / s.Xi)})
		}
	}
	m := s.N / 2 // twist per cell across the two cells either side of an axis
	for i := m + 1; i < s.N-3; i++ {
		x, _ := s.At(i, 0)
		tw := math.Abs(math.Remainder(math.Atan2(f.Y[i][m], f.X[i][m])-math.Atan2(f.Y[i][m-1], f.X[i][m-1]), 2*math.Pi))
		tr := x * 2 * math.Tan(tw/2)
		worstT = math.Max(worstT, math.Abs(tr-1))
		twist = append(twist, []float64{x, tw, tr})
	}
	fmt.Printf("  start: full strength everywhere, wound once; no void put in\n")
	fmt.Printf("  settled: field at the four middle cells %.4f v (0.35 healing lengths out; round vortex %.4f), zero between them; winding %.4f\n",
		math.Hypot(f.X[m][m], f.Y[m][m]), at(math.Hypot(0.5, 0.5)/s.Xi), s.Winding(f, 0))
	fmt.Printf("  circuit against direct descent on the energy: %.1e v; against the round vortex within 5 cells: %.3f v\n", worst, worstR)
	fmt.Printf("  twist x distance: constant to %.1e (Tewari's u*r = constant)\n", worstT)
	drop := s.Energy(s.Start()) - s.Energy(f)
	fmt.Printf("  heat %.4g J, energy drop %.4g J (%.1f %% apart, all in the ledger's mismatch %.2g J)\n", f.Heat, drop, 100*math.Abs(f.Heat/drop-1), f.Mismatch)
	s0 := s
	s0.Wind, s0.N = 0, 8
	f0, err := s0.Settle(8, 40)
	if err != nil {
		return err
	}
	fmt.Printf("  not wound: the field stays at %.6f v, no void\n", math.Hypot(f0.X[4][4], f0.Y[4][4]))
	xi := math.Sqrt2 * 0.1973269804 / MHiggs * 1e-15
	const re = 4.03e-13 // m, Tewari 2018 eq. 4 from the electron's charge
	fmt.Printf("  sizes: healing length sqrt2*hbar/(m_h c) = %.3g m, half strength at %.3g m; Tewari's void %.3g m, %.2g times larger\n", xi, half*xi, re, re/xi)
	if err := save(dir, "vortex_twist.csv", []string{"r", "twist", "rtwist"}, twist); err != nil {
		return err
	}
	return save(dir, "vortex.csv", []string{"x", "y", "fx", "fy", "r", "f", "round"}, rows)
}
