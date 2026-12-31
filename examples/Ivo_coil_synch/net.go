// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"errors"
	"fmt"
	"math"
	"math/cmplx"
	"strings"

	"github.com/fdamador/kronspice/circuit"
)

// Net is the machine's linear network in state form,
//
//	E·dx/dt + K·x = b,   x = (node voltages, winding currents),
//
// read from the elements of the kronspice circuit itself, so the two cannot
// drift apart. The tuner, the evolution and the feedback simulation use it
// because they need tens of thousands of solutions of one small network;
// TestNetTwin checks it against kronspice's AC analysis.
type Net struct {
	D        Design
	nodes    []string // node of each voltage unknown
	coils    []string // inductor of each current unknown
	c, g     [][]float64
	l        [][]float64
	r        []float64
	from, to []int // node unknown at each end of a winding, −1 = ground
	emf      int   // winding that carries the HV drive in series
	at       map[string]int
}

var errSingular = errors.New("singular network")

// Net reads the design's circuit at its frequency (which sets the skin
// resistances and the oil's loss conductances).
func (d Design) Net(st *Stack) (*Net, error) {
	if d.CS <= 0 {
		d.CS = 1
	}
	ckt, err := d.BuildAC(st, drives{})
	if err != nil {
		return nil, err
	}
	n := &Net{D: d, at: map[string]int{}}
	name := func(i int) string { return ckt.NodeNames[i] }
	// A winding is an inductor with the resistors in series with it: every
	// node "m…" joins one inductor to one resistor.
	series := map[string]bool{"eh": true, "hs": true, "hp": true, "ss": true, "ea": true, "eb": true}
	for _, x := range ckt.NodeNames {
		if len(x) == 5 && (x[0] == 'm' || x[0] == 'M') {
			series[x] = true
		}
	}
	id := func(i int) int {
		x := strings.ToLower(name(i))
		if x == "sec" {
			x = "top" // joined by the 0 V ammeter
		}
		if i == 0 || series[x] {
			return -1
		}
		k, ok := n.at[x]
		if !ok {
			k = len(n.nodes)
			n.at[x] = k
			n.nodes = append(n.nodes, x)
		}
		return k
	}
	type wind struct {
		from, to int
		l, r     float64
	}
	var w []wind
	idx := map[string]int{}
	byMid := map[string]int{}
	for _, e := range ckt.Elements { // inductors first
		if e.Kind != circuit.Inductor {
			continue
		}
		idx[strings.ToLower(e.Name)] = len(w)
		n.coils = append(n.coils, e.Name)
		for _, q := range e.Nodes {
			if series[name(q)] {
				byMid[name(q)] = len(w)
			}
		}
		w = append(w, wind{id(e.Nodes[0]), id(e.Nodes[1]), e.Value, 0})
	}
	n.emf = idx["lpri"]
	byMid["eh"] = n.emf
	type two struct {
		a, b int
		v    float64
		cap  bool
	}
	var ts []two
	for _, e := range ckt.Elements {
		a, b := e.Nodes[0], e.Nodes[1]
		switch e.Kind {
		case circuit.Resistor:
			if strings.EqualFold(e.Name, "RLOAD") {
				continue // stamped by system, so it can change in a run
			}
			if strings.EqualFold(e.Name, "RSA") || strings.EqualFold(e.Name, "RSB") {
				ts = append(ts, two{id(b), -1, 1 / e.Value, false}) // Norton form
				continue
			}
			ka, oka := byMid[name(a)]
			kb, okb := byMid[name(b)]
			if oka || okb {
				k, far := ka, b
				if !oka {
					k, far = kb, a
				}
				w[k].r += e.Value
				if far != 0 && !series[name(far)] {
					// The far end replaces whichever end of the inductor the
					// shared node was.
					if series[name(ckt.Elements[ckt.Index(n.coils[k])].Nodes[0])] {
						w[k].from = id(far)
					} else {
						w[k].to = id(far)
					}
				}
				continue
			}
			ts = append(ts, two{id(a), id(b), 1 / e.Value, false})
		case circuit.Capacitor:
			if strings.EqualFold(e.Name, "CSA") || strings.EqualFold(e.Name, "CSB") {
				id(a)
				id(b)
				continue // stamped by system
			}
			ts = append(ts, two{id(a), id(b), e.Value, true})
		}
	}
	nn, nw := len(n.nodes), len(w)
	n.c, n.g, n.l = square(nn), square(nn), square(nw)
	for _, t := range ts {
		m := n.g
		if t.cap {
			m = n.c
		}
		stamp(m, t.a, t.b, t.v)
	}
	for i, q := range w {
		n.l[i][i] = q.l
		n.r = append(n.r, q.r)
		n.from, n.to = append(n.from, q.from), append(n.to, q.to)
	}
	for _, e := range ckt.Elements {
		if e.Kind == circuit.Mutual {
			i, j := idx[strings.ToLower(e.Couples[0])], idx[strings.ToLower(e.Couples[1])]
			m := e.Value * math.Sqrt(w[i].l*w[j].l)
			n.l[i][j], n.l[j][i] = m, m
		}
	}
	for _, x := range []string{"sa", "sb", "ina", "inb", "out", "top"} {
		if _, ok := n.at[x]; !ok {
			return nil, fmt.Errorf("node %s missing", x)
		}
	}
	return n, nil
}

func square(n int) [][]float64 {
	m := make([][]float64, n)
	for i := range m {
		m[i] = make([]float64, n)
	}
	return m
}

func stamp(m [][]float64, a, b int, v float64) {
	if a >= 0 {
		m[a][a] += v
	}
	if b >= 0 {
		m[b][b] += v
	}
	if a >= 0 && b >= 0 {
		m[a][b] -= v
		m[b][a] -= v
	}
}

// matrices returns E and K for a load and series capacitors.
func (n *Net) matrices(rl, cs float64) (e, k [][]float64) {
	nn, nw := len(n.nodes), len(n.coils)
	e, k = square(nn+nw), square(nn+nw)
	for i := 0; i < nn; i++ {
		copy(e[i], n.c[i])
		copy(k[i], n.g[i])
	}
	stamp(k, n.at["out"], -1, 1/rl)
	stamp(e, n.at["sa"], n.at["ina"], cs)
	stamp(e, n.at["sb"], n.at["inb"], cs)
	for i := 0; i < nw; i++ {
		copy(e[nn+i][nn:], n.l[i])
		k[nn+i][nn+i] = n.r[i]
		if q := n.from[i]; q >= 0 {
			k[q][nn+i] += 1
			k[nn+i][q] -= 1
		}
		if q := n.to[i]; q >= 0 {
			k[q][nn+i] -= 1
			k[nn+i][q] += 1
		}
	}
	return e, k
}

// rhs is the source vector for phasor drives.
func (n *Net) rhs(v drives) []complex128 {
	b := make([]complex128, len(n.nodes)+len(n.coils))
	b[n.at["sa"]] = v.a / RsrcL
	b[n.at["sb"]] = v.b / RsrcL
	b[len(n.nodes)+n.emf] = v.h
	return b
}

// lu is a dense complex LU factorization with partial pivoting.
type lu struct {
	a []([]complex128)
	p []int
}

func factor(a [][]complex128) (*lu, error) {
	n := len(a)
	f := &lu{a, make([]int, n)}
	for i := range f.p {
		f.p[i] = i
	}
	mag := func(z complex128) float64 { return math.Abs(real(z)) + math.Abs(imag(z)) }
	for k := 0; k < n; k++ {
		p := k
		for i := k + 1; i < n; i++ {
			if mag(a[i][k]) > mag(a[p][k]) {
				p = i
			}
		}
		if mag(a[p][k]) == 0 {
			return nil, errSingular
		}
		a[k], a[p] = a[p], a[k]
		f.p[k], f.p[p] = f.p[p], f.p[k]
		inv := 1 / a[k][k]
		for i := k + 1; i < n; i++ {
			if a[i][k] == 0 {
				continue
			}
			m := a[i][k] * inv
			a[i][k] = m
			ri, rk := a[i], a[k]
			for j := k + 1; j < n; j++ {
				ri[j] -= m * rk[j]
			}
		}
	}
	return f, nil
}

func (f *lu) solve(b, x []complex128) {
	n := len(b)
	for i := 0; i < n; i++ {
		s := b[f.p[i]]
		for j, m := range f.a[i][:i] {
			s -= m * x[j]
		}
		x[i] = s
	}
	for i := n - 1; i >= 0; i-- {
		s := x[i]
		r := f.a[i]
		for j := i + 1; j < n; j++ {
			s -= r[j] * x[j]
		}
		x[i] = s / r[i]
	}
}

// steady solves (K + jωE)·x = b for several drives with one factorization.
func (n *Net) steady(f, rl, cs float64, vs ...drives) ([][]complex128, error) {
	e, k := n.matrices(rl, cs)
	w := 2 * math.Pi * f
	a := make([][]complex128, len(e))
	for i := range a {
		a[i] = make([]complex128, len(e))
		for j := range a[i] {
			a[i][j] = complex(k[i][j], w*e[i][j])
		}
	}
	q, err := factor(a)
	if err != nil {
		return nil, err
	}
	out := make([][]complex128, len(vs))
	for i, v := range vs {
		out[i] = make([]complex128, len(e))
		q.solve(n.rhs(v), out[i])
	}
	return out, nil
}

// state names a solution vector's entries as kronspice does.
func (n *Net) state(d Design, x []complex128, v drives) *State {
	s := &State{D: d, V: make(map[string]complex128, len(n.nodes)), I: make(map[string]complex128, len(n.coils)+4), Drive: v}
	for i, q := range n.nodes {
		s.V[q] = x[i]
	}
	for i, q := range n.coils {
		s.I[q] = x[len(n.nodes)+i]
	}
	s.I["VH"] = -s.I["LPRI"]
	s.I["VA"] = -(v.a - s.V["sa"]) / RsrcL
	s.I["VB"] = -(v.b - s.V["sb"]) / RsrcL
	cs := complex(0, 2*math.Pi*d.F*d.eps()*teslaCoil.Cs)
	s.I["VAMP"] = -s.I["LSEC"] - cs*s.V["top"]
	return s
}

func (d Design) antiSign() complex128 {
	if d.Anti {
		return -1
	}
	return 1
}

// units is each drive's response alone, at 1 V.
func (d Design) units(st *Stack) (*Pair, error) {
	n, err := d.Net(st)
	if err != nil {
		return nil, err
	}
	return n.units(d)
}

func (n *Net) units(d Design) (*Pair, error) {
	h, l := drives{h: 1}, drives{a: 1, b: d.antiSign()}
	x, err := n.steady(d.F, d.RL, d.CS, h, l)
	if err != nil {
		return nil, err
	}
	return &Pair{d, n.state(d, x[0], h), n.state(d, x[1], l)}, nil
}

// tuneCS sets the half-bridges' series capacitors so that the pair, seen
// from the bridges at F, is resistive.
func (n *Net) tuneCS(d *Design) error {
	b := d.antiSign()
	v := drives{a: 1, b: b}
	x, err := n.steady(d.F, d.RL, 1, v) // 1 F: a short circuit here
	if err != nil {
		return err
	}
	s := n.state(*d, x[0], v)
	xl := imag(-2 / (s.I["VA"] + b*s.I["VB"])) // from the mean of the two bridges' currents
	d.CS = 1 / (2 * math.Pi * d.F * math.Max(xl, 1e-3))
	return nil
}

// Tune finds the frequency at which the HV drive raises the highest voltage
// on the HV coil (load connected, half-bridges at 0 V) and the series
// capacitors that go with it.
func (d *Design) Tune(st *Stack) error {
	stray := d.CGap() + d.eps()*coax(d.RP(), CanOver*d.RP(), Height)
	d.F = 1 / (2 * math.Pi * math.Sqrt(teslaCoil.Ls*(d.eps()*teslaCoil.Cs+stray)))
	for pass := 0; pass < 2; pass++ {
		n, err := d.Net(st) // resistances at the current frequency
		if err != nil {
			return err
		}
		if err := n.tuneCS(d); err != nil {
			return err
		}
		top := n.at["top"]
		gain := func(f float64) float64 {
			x, err := n.steady(f, d.RL, d.CS, drives{h: 1})
			if err != nil {
				return 0
			}
			return cmplx.Abs(x[0][top])
		}
		const pts = 40
		span := []float64{0.25, 0.03}[pass]
		step := 2 * span * d.F / pts
		best, at := 0.0, d.F
		for i := 0; i <= pts; i++ {
			f := d.F*(1-span) + float64(i)*step
			if g := gain(f); g > best {
				best, at = g, f
			}
		}
		a, b := at-step, at+step // golden-section refinement
		const phi = 0.6180339887498949
		x1, x2 := b-phi*(b-a), a+phi*(b-a)
		g1, g2 := gain(x1), gain(x2)
		for i := 0; i < 16; i++ {
			if g1 > g2 {
				b, x2, g2 = x2, x1, g1
				x1 = b - phi*(b-a)
				g1 = gain(x1)
			} else {
				a, x1, g1 = x1, x2, g2
				x2 = a + phi*(b-a)
				g2 = gain(x2)
			}
		}
		d.F = (a + b) / 2
	}
	n, err := d.Net(st)
	if err != nil {
		return err
	}
	return n.tuneCS(d)
}
