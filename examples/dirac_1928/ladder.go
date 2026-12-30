// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"errors"
	"fmt"
	"math"
	"math/cmplx"
	"strconv"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/kron"
	"github.com/fdamador/kronspice/solver"
)

// Dirac's radial pair (p. 622) as a Kron ladder. With x = r/a0, e = the
// energy below mc² in Hartree (e < 0), a = α (Zα for charge Z, with x and e
// then in a0/Z and Z² Hartree) and
//
//	ψβ = x^(−j) v      ψα = α x^(j) i
//
// Dirac's pair for V = e²/cr is a non-uniform transmission line without loss:
//
//	dv/dx =  [2 + a²(e + 1/x)] x^(2j) i      series coils
//	di/dx = −(e + 1/x) x^(−2j) v             shunt capacitors (1/x) and coils (e < 0)
//
// Dropping a² leaves Schrödinger's equation as Kron built it (Phys. Rev. 67,
// 39, 1945). As he did, the network is driven at one frequency (ω = 1 rad/s,
// so henries are ohms) and E is an element value: the levels are the
// settings of e at which the driven network resonates.
//
// Cells are equal steps h of ln x. The inside of the first node is replaced
// by the line's own impedance there ("equivalent impedance", Kron 1945); the
// far end is a short circuit.

const (
	hartreeMHz = alpha * alpha * mc2Hz / 1e6
	bothTerms  = coilBinding | coilCoulomb // Dirac's coils
)

// Terms kept in the series coils besides the rest energy's 2.
const (
	coilBinding = 1 << iota // a²e
	coilCoulomb             // a²/x
)

// ladder is one setting of the network.
type ladder struct {
	J          int
	A, E       float64
	X          []float64 // node positions
	CV, SE     []float64 // shunt susceptances: +CV (capacitor, 1/x), −SE (coil, |e|)
	XL         []float64 // series reactances; the last one ends in the short
	XLsmall    []float64 // ∂XL/∂e at full strength: a² x^(2j)·h·x
	End        float64   // susceptance of the termination at the nucleus
	WL         []float64 // ∂(shunt)/∂e
	xMin, Step float64
}

func newLadder(j int, a, e, h, xMin, xMax float64, terms int) ladder {
	n := int(math.Ceil(math.Log(xMax/xMin) / h))
	l := ladder{J: j, A: a, E: e, xMin: xMin, Step: h}
	jj, a2 := float64(j), a*a
	for k := 0; k < n; k++ {
		x := xMin * math.Exp(float64(k)*h)
		w := h * x * math.Pow(x, -2*jj)
		if k == 0 {
			w /= 2
		}
		xm := x * math.Exp(h/2)
		s := h * xm * math.Pow(xm, 2*jj)
		b := 2.0
		if terms&coilBinding != 0 {
			b += a2 * e
		}
		if terms&coilCoulomb != 0 {
			b += a2 / xm
		}
		l.X = append(l.X, x)
		l.CV = append(l.CV, w/x)
		l.SE = append(l.SE, -e*w)
		l.WL = append(l.WL, w)
		l.XL = append(l.XL, s*b)
		l.XLsmall = append(l.XLsmall, a2*s)
	}
	// i/v at xMin from the solution that stays finite at the nucleus.
	var ratio float64 // (ψα/α)/ψβ
	switch {
	case terms&coilCoulomb != 0:
		ratio = (jj + math.Sqrt(jj*jj-a2)) / a2
		if j < 0 { // the same number without the cancellation
			ratio = -1 / (math.Sqrt(jj*jj-a2) - jj)
		}
	case j < 0:
		ratio = 1 / (2 * jj)
	default:
		ratio = (2*jj + 1) / (2 * xMin)
	}
	l.End = -ratio * math.Pow(xMin, -2*jj)
	return l
}

// levelsBelow reduces the ladder from the nucleus outward, one open path at a
// time: y is the susceptance seen from node k toward the nucleus, and each
// series coil turns it into y/(1 − X·y). A node with X·y > 1 is one resonance
// passed (Sturm's count for the node-pair matrix).
func (l ladder) levelsBelow() (n int) {
	y := l.End
	for k := range l.X {
		y += l.CV[k] - l.SE[k]
		d := 1 - l.XL[k]*y
		if d < 0 {
			n++
		}
		y /= d
	}
	return
}

// ladderLevel is the k-th resonance (0 = lowest) of the network for Dirac's j.
func ladderLevel(j, k int, a, h, xMin, xMax float64, terms int) float64 {
	lo, hi := -1.5, -1e-3
	for i := 0; i < 70; i++ {
		m := (lo + hi) / 2
		if newLadder(j, a, m, h, xMin, xMax, terms).levelsBelow() > k {
			hi = m
		} else {
			lo = m
		}
	}
	return (lo + hi) / 2
}

// circuitLevel is ladderLevel for principal number n with the cell size taken
// to zero (error series in h², three sizes).
func circuitLevel(n, j int, a float64, terms int) float64 {
	k := n - orbital(j) - 1
	f := func(h float64) float64 { return ladderLevel(j, k, a, h, 1e-8, 50*float64(n), terms) }
	e1, e2, e3 := f(0.04), f(0.02), f(0.01)
	r1, r2 := (4*e2-e1)/3, (4*e3-e2)/3
	return (16*r2 - r1) / 15
}

// exactLevel is the exact solution in the ladder's unit, E/a² with mc² = 1.
func exactLevel(n, j int, a float64) float64 {
	k := math.Abs(float64(j))
	d := float64(n) - k + math.Sqrt(k*k-a*a)
	t := a * a / (d * d)
	s := math.Sqrt(1 + t)
	return -t / (s * (1 + s)) / (a * a) // 1/s − 1 without cancellation
}

// wave is the standing wave at a resonance: node voltages, coil currents.
func (l ladder) wave() (v, i []float64) {
	n := len(l.X)
	v, i = make([]float64, n), make([]float64, n)
	// Out from the nucleus, and in from the short, joined at the node where
	// the potential turns the wave over, so neither pass grows in error.
	m := 0
	for k := range l.X {
		if l.CV[k] > l.SE[k] {
			m = k
		}
	}
	cur := -l.End
	v[0] = 1
	for k := 0; k < m; k++ {
		cur -= (l.CV[k] - l.SE[k]) * v[k]
		i[k] = cur
		v[k+1] = v[k] + l.XL[k]*cur
	}
	out := v[m]
	i[n-1], v[n-1] = -1, l.XL[n-1]
	for k := n - 1; k > m; k-- {
		i[k-1] = i[k] + (l.CV[k]-l.SE[k])*v[k]
		v[k-1] = v[k] - l.XL[k-1]*i[k-1]
	}
	s := out / v[m]
	for k := m; k < n; k++ {
		v[k] *= s
		i[k] *= s
	}
	return
}

// smallShare is the share of the electron found in the small pair ψα: the
// energy stored in the a²e part of the series coils over that in all the
// elements that carry e (Foster's theorem: their sum is the slope of the
// network's reactance with e, which is the wave function's norm).
func (l ladder) smallShare() float64 {
	v, i := l.wave()
	var big, small float64
	for k := range v {
		big += l.WL[k] * v[k] * v[k]
		small += l.XLsmall[k] * i[k] * i[k]
	}
	return small / (big + small)
}

// circuit is the network as a netlist, driven by 1 A into node drive at
// ω = 1. dual exchanges every coil and capacitor (X → −X at ω = 1), which
// leaves the resonances alone and gives kronspice's AC analysis a DC
// operating point (coils to ground everywhere, no loop of coils).
func (l ladder) circuit(drive int, dual bool) (*circuit.Circuit, error) {
	b := circuit.NewBuilder("Dirac's radial equations as a Kron ladder")
	node := func(k int) string {
		if k >= len(l.X) {
			return "0"
		}
		return "n" + strconv.Itoa(k)
	}
	add := func(name, p, q string, susceptance float64) { // >0 capacitor, <0 coil
		if dual {
			susceptance = -susceptance
		}
		if susceptance > 0 {
			b.Capacitor("C"+name, p, q, susceptance)
		} else {
			b.Inductor("L"+name, p, q, -1/susceptance)
		}
	}
	cv0 := l.CV[0]
	if l.End > 0 { // a capacitor beside a capacitor: one element
		cv0 += l.End
	} else if l.End < 0 {
		add("nuc", node(0), "0", l.End)
	}
	for k := range l.X {
		cv := l.CV[k]
		if k == 0 {
			cv = cv0
		}
		add("v"+strconv.Itoa(k), node(k), "0", cv)
		add("e"+strconv.Itoa(k), node(k), "0", -l.SE[k])
		if k < len(l.XL) {
			add("s"+strconv.Itoa(k), node(k), node(k+1), -1/l.XL[k])
		}
	}
	b.Add(circuit.Element{Name: "IS", Kind: circuit.CurrentSource, ACMag: 1}, "0", node(drive))
	return b.BuildTransient()
}

// at is the node nearest x.
func (l ladder) at(x float64) int {
	return int(math.Round(math.Log(x/l.xMin) / l.Step))
}

// solverLevel finds the resonance of the circuit near e0 by bisection on the
// sign of the driving-point reactance, which jumps from −∞ to +∞ there.
func solverLevel(e0 float64, reactance func(e float64) (float64, error)) (float64, error) {
	lo, hi := e0*(1+1.3e-5), e0*(1-0.7e-5) // off centre: e0 is not a midpoint
	xl, err := reactance(lo)
	if err != nil {
		return 0, err
	}
	xh, err := reactance(hi)
	if err != nil {
		return 0, err
	}
	if xl*xh >= 0 {
		return 0, fmt.Errorf("no resonance within 1e-5 of %g", e0)
	}
	for i := 0; i < 50 && hi-lo > 1e-15; i++ {
		m := (lo + hi) / 2
		x, err := reactance(m)
		if (errors.Is(err, kron.ErrSingular) || errors.Is(err, solver.ErrSingularMatrix)) && hi-lo < 1e-11 {
			return m, nil // on the resonance itself the network has no solution
		}
		if err != nil {
			return 0, fmt.Errorf("bracket %.1e: %w", hi-lo, err)
		}
		if x*xl > 0 {
			lo = m
		} else {
			hi = m
		}
	}
	return (lo + hi) / 2, nil
}

// solverRow is one network solved five ways [Hartree].
type solverRow struct {
	Name                             string
	N, J                             int
	Reduction, Node, Mesh, Torn, MNA float64
	Nodes, Branches, Meshes, Pieces  int
	Interconnection                  int
	Tellegen                         float64 // |Σ E·I| over Σ|E·I|, off resonance
	TornApart                        float64 // largest branch-current difference, torn − untorn, relative
	Cut                              float64 // x of the cut
}

// Coarse network for the full solvers: they must agree with the reduction of
// the same network, not with the continuum.
const (
	coarseH, coarseMin = 0.15, 1e-4
)

func coarse(n, j int, e float64) ladder {
	return newLadder(j, alpha, e, coarseH, coarseMin, 25*float64(n), bothTerms)
}

func solveAll(name string, n, j int) (r solverRow, err error) {
	r = solverRow{Name: name, N: n, J: j, Cut: 2}
	r.Reduction = ladderLevel(j, n-orbital(j)-1, alpha, coarseH, coarseMin, 25*float64(n), bothTerms)
	l0 := coarse(n, j, r.Reduction)
	drive, cut := l0.at(4), l0.at(r.Cut)
	r.Cut = l0.X[cut] * math.Exp(coarseH/2)
	r.Nodes = len(l0.X)
	src := func(sol *kron.Solution, nw *kron.Network) float64 {
		k, _ := nw.ElementBranch("IS")
		return imag(sol.E.At(k))
	}
	form := func(f kron.Form) (float64, error) {
		return solverLevel(r.Reduction, func(e float64) (float64, error) {
			c, err := coarse(n, j, e).circuit(drive, false)
			if err != nil {
				return 0, err
			}
			nw, err := kron.Build(c)
			if err != nil {
				return 0, err
			}
			sol, err := nw.Solve(f, 1, false)
			if err != nil {
				return 0, err
			}
			return src(sol, nw), nil
		})
	}
	if r.Node, err = form(kron.NodeForm); err != nil {
		return r, fmt.Errorf("node: %w", err)
	}
	if r.Mesh, err = form(kron.MeshForm); err != nil {
		return r, fmt.Errorf("mesh: %w", err)
	}
	// Torn at the series coil after node cut: each piece on its own, then the
	// interconnection equation (order 1) for the current through the cut.
	r.Torn, err = solverLevel(r.Reduction, func(e float64) (float64, error) {
		return coarse(n, j, e).tornReactance(cut)
	})
	if err != nil {
		return r, fmt.Errorf("torn: %w", err)
	}
	f := 1 / (2 * math.Pi)
	r.MNA, err = solverLevel(r.Reduction, func(e float64) (float64, error) {
		c, err := coarse(n, j, e).circuit(drive, true)
		if err != nil {
			return 0, err
		}
		res, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 1, FStart: f, FStop: f}, analysis.Options{})
		if err != nil {
			return 0, err
		}
		v, ok := res.NodeVoltage("n" + strconv.Itoa(drive))
		if !ok {
			return 0, fmt.Errorf("no drive node")
		}
		return imag(v[0]), nil
	})
	if err != nil {
		return r, fmt.Errorf("mna: %w", err)
	}
	// 1 % off resonance: Tellegen's sum, and the package's torn solution of
	// the whole network against the untorn one.
	c, err := coarse(n, j, 1.01*r.Reduction).circuit(drive, false)
	if err != nil {
		return r, err
	}
	nw, err := kron.Build(c)
	if err != nil {
		return r, err
	}
	ct := nw.Counts()
	r.Branches, r.Meshes = ct.Branches, ct.Meshes
	sol, err := nw.Solve(kron.NodeForm, 1, false)
	if err != nil {
		return r, err
	}
	d, err := kron.Tear(c, kron.Tearing{Torn: []string{"Ls" + strconv.Itoa(cut)}}, nil)
	if err != nil {
		return r, err
	}
	torn, st, err := d.Solve(1, false)
	if err != nil {
		return r, fmt.Errorf("torn: %w", err)
	}
	r.Pieces, r.Interconnection = st.Pieces, st.Interconnection
	var size, power, apart float64
	for k := range sol.E.Len() {
		size = math.Max(size, cmplx.Abs(sol.I.At(k)))
		apart = math.Max(apart, cmplx.Abs(sol.I.At(k)-torn.I.At(k)))
		power += cmplx.Abs(sol.E.At(k) * sol.I.At(k))
	}
	r.Tellegen, r.TornApart = cmplx.Abs(sol.Tellegen)/power, apart/size
	return r, nil
}

// tornReactance is the interconnection "matrix" of the ladder cut at the
// series coil after node cut: the reactances of the two pieces and of the
// coil in series. A level is where it is zero.
func (l ladder) tornReactance(cut int) (float64, error) {
	in, out := l, l
	in.X, in.CV, in.SE, in.XL = l.X[:cut+1], l.CV[:cut+1], l.SE[:cut+1], l.XL[:cut]
	out.X, out.CV, out.SE, out.XL, out.End = l.X[cut+1:], l.CV[cut+1:], l.SE[cut+1:], l.XL[cut+1:], 0
	zi, err := in.drivingReactance(cut)
	if err != nil {
		return 0, err
	}
	zo, err := out.drivingReactance(0)
	return zi + zo + l.XL[cut], err
}

// drivingReactance solves the ladder in Kron's node-pair form with 1 A into
// one node. A ladder with one coil fewer than nodes ends open.
func (l ladder) drivingReactance(drive int) (float64, error) {
	c, err := l.circuit(drive, false)
	if err != nil {
		return 0, err
	}
	nw, err := kron.Build(c)
	if err != nil {
		return 0, err
	}
	sol, err := nw.Solve(kron.NodeForm, 1, false)
	if err != nil {
		return 0, err
	}
	k, _ := nw.ElementBranch("IS")
	return -imag(sol.E.At(k)), nil // the source's branch runs from ground to the node
}

// band is the line far from the nucleus, one uniform line for each total
// energy W [mc²]: series reactance W + 1 and shunt susceptance W − 1 per unit
// length (h/mc). A unit wave is sent down a matched ladder of n cells.
type band struct {
	W, K     float64 // K: phase lag per unit length from the circuit, + outward
	Series   string
	Shunt    string
	Transmit float64 // |V_out/V_in| over the ladder's length
	Dirac    float64 // √(W² − 1) with the sign of W, or the decay constant
}

const bandH, bandN = 0.01, 200

func lineBand(w float64) (b band, err error) {
	xs, bs := (w+1)*bandH, (w-1)*bandH
	b = band{W: w, Series: "coils", Shunt: "capacitors"}
	bl := circuit.NewBuilder("free Dirac line")
	el := func(name, p, q string, susc float64) {
		if susc > 0 {
			bl.Capacitor("C"+name, p, q, susc)
		} else {
			bl.Inductor("L"+name, p, q, -1/susc)
		}
	}
	for k := 0; k < bandN; k++ {
		p, q := "n"+strconv.Itoa(k), "n"+strconv.Itoa(k+1)
		el("a"+strconv.Itoa(k), p, "0", bs/2)
		el("s"+strconv.Itoa(k), p, q, -1/xs)
		el("b"+strconv.Itoa(k), q, "0", bs/2)
	}
	if xs < 0 {
		b.Series = "capacitors"
	}
	if bs < 0 {
		b.Shunt = "coils"
	}
	// matched end: the pi cell's iterative impedance, a resistor in a pass
	// band and a coil in the stop band
	y2 := bs/xs - bs*bs/4
	if y2 > 0 {
		bl.Resistor("RT", "n"+strconv.Itoa(bandN), "0", 1/math.Sqrt(y2))
		b.Dirac = math.Copysign(math.Sqrt(w*w-1), w)
	} else {
		bl.Inductor("LT", "n"+strconv.Itoa(bandN), "0", 1/math.Sqrt(-y2))
		b.Dirac = math.Sqrt(1 - w*w)
	}
	bl.Add(circuit.Element{Name: "IS", Kind: circuit.CurrentSource, ACMag: 1}, "0", "n0")
	c, err := bl.BuildTransient()
	if err != nil {
		return b, err
	}
	nw, err := kron.Build(c)
	if err != nil {
		return b, err
	}
	sol, err := nw.Solve(kron.NodeForm, 1, false)
	if err != nil {
		return b, err
	}
	first, _ := nw.ElementBranch(elemName(bs/2, "a0"))
	second, _ := nw.ElementBranch(elemName(bs/2, "a1"))
	last, _ := nw.ElementBranch(elemName(bs/2, "b"+strconv.Itoa(bandN-1)))
	b.K = -cmplx.Phase(sol.E.At(second)/sol.E.At(first)) / bandH
	b.Transmit = cmplx.Abs(sol.E.At(last) / sol.E.At(first))
	return b, nil
}

func elemName(susc float64, s string) string {
	if susc > 0 {
		return "C" + s
	}
	return "L" + s
}
