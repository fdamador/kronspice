// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

// Qubits coupled through other nodes (a resonator bus): every node is a
// single-node subsystem solved on its own, and the circuit is their product
// space coupled by the off-diagonal capacitive and inductive terms,
//
//	H = Σ_i H_i + Σ_{i<j} [(C⁻¹)_ij Q_iQ_j + (L⁻¹)_ij Φ_iΦ_j],
//	H_i = ½(C⁻¹)_ii Q_i² + ½(L⁻¹)_ii Φ_i² − Σ E_J cos φ_i,
//
// each H_i truncated to its lowest levels (the composite-Hilbert-space
// method of circuit QED; Blais et al., Rev. Mod. Phys. 93, 025005, 2021,
// §III; scqubits' HilbertSpace). A node with an inductive path is solved by
// QuantizeNonlinear, Q_ij = iC_eff(E_i − E_j)Φ_ij/ħ; a node with junctions
// only (a transmon island) in the charge basis, Q = 2e·n.
//
// The effective exchange through the bus is read as a spectroscopist
// would: qubit b's critical currents are scaled until the two qubit-like
// dressed levels come closest, and g_eff is half that minimum splitting
// (Majer et al., Nature 449, 443, 2007). It includes the direct coupling
// and every virtual path through the bus, to all orders the truncation
// keeps; the dispersive estimate g_ag_b/2·(1/Δ_a + 1/Δ_b) is its second-
// order limit.

import (
	"fmt"
	"math"
	"math/cmplx"

	"github.com/fdamador/kronspice/circuit"
)

// BusOptions controls BusExchange.
type BusOptions struct {
	// QubitLevels and OtherLevels are the levels kept per qubit node and
	// per other node (defaults 5 and 6); the result is checked against
	// one more level per node.
	QubitLevels, OtherLevels int
	// OffsetCharge n_g of transmon islands (default 0).
	OffsetCharge float64
	// Tol is the relative change of g allowed when every truncation grows
	// by one (default 1e-3).
	Tol float64
}

// BusResult is the effective coupling of two qubits through a circuit.
type BusResult struct {
	// G is the effective exchange [Hz]: half the minimum splitting of the
	// two qubit-like dressed levels as qubit b is tuned.
	G float64
	// Scale is the factor on qubit b's critical currents at the minimum,
	// and F the dressed qubit frequency there [Hz] (mean of the pair).
	Scale, F float64
	// Fa, Fb are the dressed qubit frequencies of the circuit as given [Hz].
	Fa, Fb float64
	// Direct is the coupling of each qubit to each other node, at the
	// circuit as given: |⟨1_a|H_ab|1_k⟩|/h for k the other node's first
	// excitation [Hz], keyed "a:node" and "b:node". Dispersive is the
	// second-order (Schrieffer–Wolff) exchange at the closest approach:
	// the direct term plus every virtual path through one intermediate
	// product state, the dispersive limit g_ag_b/2·(1/Δ_a + 1/Δ_b) of a
	// bus included.
	Direct     map[string]float64
	Dispersive float64
	Dim        int
	// Convergence is the relative change of G with one more level per node.
	Convergence float64
}

// subsystem is one node on its own.
type subsystem struct {
	E    []float64      // levels [J]
	Q    [][]complex128 // ⟨i|Q|j⟩ [C]
	Phi  [][]complex128 // ⟨i|Φ|j⟩ [Wb], nil for an island
	node int
}

// composite holds a circuit decomposed into nodes.
type composite struct {
	c        *circuit.Circuit
	nodes    []int // circuit node per slot
	slot     map[int]int
	Ci, Li   [][]float64
	jj       [][]circuit.Element // junctions per slot (to ground)
	opt      BusOptions
	islandOK []bool                // slot has no inductive path
	cache    map[[2]int]*subsystem // unscaled subsystems by (slot, levels)
}

func newComposite(c *circuit.Circuit, opt BusOptions) (*composite, error) {
	n := c.NumNodes() - 1
	if n < 1 {
		return nil, ErrNoModes
	}
	k := &composite{c: c, slot: map[int]int{}, opt: opt, cache: map[[2]int]*subsystem{}}
	for i := 1; i <= n; i++ {
		k.slot[i] = i - 1
		k.nodes = append(k.nodes, i)
	}
	C, G := newMat(n), newMat(n)
	k.jj = make([][]circuit.Element, n)
	add := func(m [][]float64, e circuit.Element, v float64) {
		p, q := e.Nodes[0]-1, e.Nodes[1]-1
		if p >= 0 {
			m[p][p] += v
		}
		if q >= 0 {
			m[q][q] += v
		}
		if p >= 0 && q >= 0 {
			m[p][q] -= v
			m[q][p] -= v
		}
	}
	for _, e := range c.Elements {
		switch e.Kind {
		case circuit.Resistor, circuit.CurrentSource:
		case circuit.Capacitor:
			add(C, e, e.Value)
		case circuit.Inductor:
			add(G, e, 1/e.Value)
		case circuit.Josephson:
			p, err := junctionParams(c, e)
			if err != nil {
				return nil, err
			}
			add(C, e, p.C)
			if e.Nodes[0] != 0 && e.Nodes[1] != 0 {
				return nil, fmt.Errorf("%w: junction %s between nodes", ErrCoupling, e.Name)
			}
			s := e.Nodes[0] + e.Nodes[1] - 1
			k.jj[s] = append(k.jj[s], e)
		default:
			return nil, fmt.Errorf("%w: element %s", ErrCoupling, e.Name)
		}
	}
	Ci, err := invSPD(C)
	if err != nil {
		return nil, fmt.Errorf("%w: capacitance matrix not positive definite", ErrCoupling)
	}
	k.Ci, k.Li = Ci, G
	k.islandOK = make([]bool, n)
	for i := 0; i < n; i++ {
		k.islandOK[i] = G[i][i] == 0
		if G[i][i] == 0 && len(k.jj[i]) == 0 {
			return nil, fmt.Errorf("%w: node %s has no inductive path or junction", ErrCoupling, c.NodeNames[i+1])
		}
		for j := 0; j < n; j++ {
			if i != j && G[i][j] != 0 && (k.islandOK[i] || G[j][j] == 0) {
				return nil, fmt.Errorf("%w: inductive coupling to an island", ErrCoupling)
			}
		}
	}
	return k, nil
}

// solve one node with its junctions' critical currents scaled by s.
func (k *composite) solve(i int, s float64, levels int) (*subsystem, error) {
	if s == 1 {
		if ss, ok := k.cache[[2]int{i, levels}]; ok {
			return ss, nil
		}
		ss, err := k.solveScaled(i, 1, levels)
		if err == nil {
			k.cache[[2]int{i, levels}] = ss
		}
		return ss, err
	}
	return k.solveScaled(i, s, levels)
}

func (k *composite) solveScaled(i int, s float64, levels int) (*subsystem, error) {
	Ceff := 1 / k.Ci[i][i]
	ss := &subsystem{node: k.nodes[i]}
	if k.islandOK[i] {
		EJ := 0.0
		for _, e := range k.jj[i] {
			p, _ := junctionParams(k.c, e)
			EJ += s * p.EJ()
		}
		EC := Charge * Charge / (2 * Ceff)
		const N = 30
		d := 2*N + 1
		H := newMat(d)
		for a := 0; a < d; a++ {
			n := float64(a-N) - k.opt.OffsetCharge
			H[a][a] = 4 * EC * n * n
			if a+1 < d {
				H[a][a+1], H[a+1][a] = -EJ/2, -EJ/2
			}
		}
		w, V, err := jacobiEigen(H)
		if err != nil {
			return nil, fmt.Errorf("%w: %v", ErrSingular, err)
		}
		o := sortIdx(w)
		ss.E = make([]float64, levels)
		ss.Q = zerosC(levels)
		for x := 0; x < levels; x++ {
			ss.E[x] = w[o[x]]
			for y := 0; y < levels; y++ {
				q := 0.0
				for a := 0; a < d; a++ {
					q += V[a][o[x]] * 2 * Charge * (float64(a-N) - k.opt.OffsetCharge) * V[a][o[y]]
				}
				ss.Q[x][y] = complex(q, 0)
			}
		}
		return ss, nil
	}
	d := circuit.Circuit{Title: k.c.Title, NodeNames: []string{"0", k.c.NodeNames[k.nodes[i]]}, Models: k.c.Models}
	jc := 0.0
	for _, e := range k.jj[i] {
		p, _ := junctionParams(k.c, e)
		jc += p.C
		e.Nodes = [2]int{1, 0}
		if e.Area == 0 {
			e.Area = 1
		}
		e.Area *= s
		d.Elements = append(d.Elements, e)
	}
	jc *= s // the junction capacitance scales with area; keep C_eff fixed
	cs := Ceff - jc
	if !(cs > 0) {
		return nil, fmt.Errorf("%w: junction capacitance exceeds the node's", ErrCoupling)
	}
	d.Elements = append(d.Elements,
		circuit.Element{Name: "Cnode", Kind: circuit.Capacitor, Nodes: [2]int{1, 0}, Value: cs},
		circuit.Element{Name: "Lnode", Kind: circuit.Inductor, Nodes: [2]int{1, 0}, Value: 1 / k.Li[i][i]})
	r, err := QuantizeNonlinear(&d, NonlinearOptions{Levels: levels, Basis: 120, Tol: 1e-7})
	if err != nil {
		return nil, err
	}
	ss.E = r.Energies
	ss.Q, ss.Phi = zerosC(levels), zerosC(levels)
	ipow := func(k int) complex128 {
		return [4]complex128{1, 1i, -1, -1i}[((k%4)+4)%4]
	}
	for x := 0; x < levels; x++ {
		for y := 0; y < levels; y++ {
			// In the basis i^x|x⟩: O_xy → i^(y−x) O_xy.
			ph := ipow(y - x)
			ss.Phi[x][y] = ph * r.Flux[x][y]
			ss.Q[x][y] = ph * complex(0, Ceff*(ss.E[x]-ss.E[y])/HBar) * r.Flux[x][y]
		}
	}
	return ss, nil
}

// spectrum diagonalizes the composite with qubit b (slot qb) scaled by s;
// it returns the eigenvalues and eigenvectors and the product-index
// strides.
func (k *composite) spectrum(qa, qb int, s float64, lv []int) ([]float64, [][]float64, []*subsystem, []int, error) {
	H, subs, stride, err := k.hamiltonian(qb, s, lv)
	if err != nil {
		return nil, nil, nil, nil, err
	}
	D := len(H)
	// A real H is diagonalized as it stands. Nodes solved by
	// QuantizeNonlinear have real Φ and imaginary Q; the phase change
	// |x⟩ → i^x|x⟩ makes both real wherever the node's potential has
	// parity (Φ_xy = 0 for even x − y), which holds without flux bias.
	// Otherwise the Hermitian H is solved as a real symmetric matrix of
	// twice the size (each level then appears twice).
	big, im := 0.0, 0.0
	for x := 0; x < D; x++ {
		for y := 0; y < D; y++ {
			big = math.Max(big, cmplx.Abs(H[x][y]))
			im = math.Max(im, math.Abs(imag(H[x][y])))
		}
	}
	var M [][]float64
	if im <= 1e-12*big {
		M = newMat(D)
		for x := 0; x < D; x++ {
			for y := 0; y < D; y++ {
				M[x][y] = real(H[x][y])
			}
		}
	} else {
		M = newMat(2 * D)
		for x := 0; x < D; x++ {
			for y := 0; y < D; y++ {
				re, im := real(H[x][y]), imag(H[x][y])
				M[x][y], M[x+D][y+D] = re, re
				M[x][y+D], M[x+D][y] = -im, im
			}
		}
	}
	w, V, err := jacobiEigen(M)
	if err != nil {
		return nil, nil, nil, nil, fmt.Errorf("%w: %v", ErrSingular, err)
	}
	if len(w) == D { // pad to the doubled layout the readers expect
		w2 := append(append([]float64(nil), w...), w...)
		V2 := newMat(2 * D)
		for x := 0; x < D; x++ {
			for v := 0; v < D; v++ {
				V2[x][v] = V[x][v]
				V2[x+D][v+D] = V[x][v]
			}
		}
		w, V = w2, V2
	}
	return w, V, subs, stride, nil
}

// hamiltonian builds the composite H with qubit b (slot qb) scaled by s,
// with the subsystems and the product-index strides.
func (k *composite) hamiltonian(qb int, s float64, lv []int) ([][]complex128, []*subsystem, []int, error) {
	n := len(k.nodes)
	subs := make([]*subsystem, n)
	for i := 0; i < n; i++ {
		sc := 1.0
		if i == qb {
			sc = s
		}
		ss, err := k.solve(i, sc, lv[i])
		if err != nil {
			return nil, nil, nil, err
		}
		subs[i] = ss
	}
	stride := make([]int, n)
	D := 1
	for i := n - 1; i >= 0; i-- {
		stride[i] = D
		D *= lv[i]
	}
	H := make([][]complex128, D)
	for x := range H {
		H[x] = make([]complex128, D)
	}
	idx := make([]int, n)
	digits := func(x int) {
		for i := 0; i < n; i++ {
			idx[i] = x / stride[i] % lv[i]
		}
	}
	for x := 0; x < D; x++ {
		digits(x)
		for i := 0; i < n; i++ {
			H[x][x] += complex(subs[i].E[idx[i]], 0)
		}
		// Pair terms: change digits i and j only.
		for i := 0; i < n; i++ {
			for j := i + 1; j < n; j++ {
				cq, cl := k.Ci[i][j], k.Li[i][j]
				if cq == 0 && cl == 0 {
					continue
				}
				for a := 0; a < lv[i]; a++ {
					for b := 0; b < lv[j]; b++ {
						v := complex(cq, 0) * subs[i].Q[a][idx[i]] * subs[j].Q[b][idx[j]]
						if cl != 0 {
							v += complex(cl, 0) * subs[i].Phi[a][idx[i]] * subs[j].Phi[b][idx[j]]
						}
						if v == 0 {
							continue
						}
						y := x + (a-idx[i])*stride[i] + (b-idx[j])*stride[j]
						H[y][x] += v
					}
				}
			}
		}
	}
	return H, subs, stride, nil
}

// secondOrder is the effective exchange between |1_a⟩ and |1_b⟩ (every
// other node in its ground state) to second order in the couplings
// (Schrieffer–Wolff; Blais et al. 2021 eq. 3.33 in general form):
// V_AB + ½Σ_m V_Am V_mB (1/(E_A − E_m) + 1/(E_B − E_m)), m over every other
// product state: the direct term, the bus, the qubits' upper levels and
// the counter-rotating paths at once.
func secondOrder(H [][]complex128, subs []*subsystem, stride []int, qa, qb int) complex128 {
	A, B := stride[qa], stride[qb]
	diag := func(x int) float64 { return real(H[x][x]) }
	g := H[A][B]
	for m := range H {
		if m == A || m == B {
			continue
		}
		if H[A][m] == 0 || H[m][B] == 0 {
			continue
		}
		g += 0.5 * H[A][m] * H[m][B] * complex(1/(diag(A)-diag(m))+1/(diag(B)-diag(m)), 0)
	}
	return g
}

// pair returns the two qubit-like dressed levels: the eigenstates with the
// most weight on |1_a⟩ and |1_b⟩ (all else in its ground state).
func pair(w []float64, V [][]float64, stride []int, qa, qb int) (lo, hi float64) {
	D := len(w) / 2
	ia, ib := stride[qa], stride[qb]
	o := sortIdx(w)
	// Each level appears twice in the real form, and each of its two real
	// vectors carries the full |ψ_x|²; walk one of each pair.
	type cand struct {
		e, wt float64
	}
	var cs []cand
	for k := 0; k < len(o); k += 2 {
		v := o[k]
		wt := 0.0
		for _, x := range []int{ia, ib} {
			wt += V[x][v]*V[x][v] + V[x+D][v]*V[x+D][v]
		}
		cs = append(cs, cand{w[v], wt})
	}
	best, second := -1, -1
	for i, c := range cs {
		if best < 0 || c.wt > cs[best].wt {
			best, second = i, best
		} else if second < 0 || c.wt > cs[second].wt {
			second = i
		}
	}
	a, b := cs[best].e, cs[second].e
	return math.Min(a, b), math.Max(a, b)
}

// BusExchange computes the effective exchange coupling of the qubits on
// nodes a and b through the rest of the circuit (direct capacitors and
// inductors, a resonator bus, other nodes). Resistors and current sources
// are ignored; junctions must go to ground; every node needs capacitance.
func BusExchange(c *circuit.Circuit, a, b string, opt BusOptions) (*BusResult, error) {
	if c == nil {
		return nil, ErrNoModes
	}
	ia, ib := c.NodeIndex(a), c.NodeIndex(b)
	if ia <= 0 || ib <= 0 || ia == ib {
		return nil, fmt.Errorf("%w: qubit nodes %q, %q", ErrCoupling, a, b)
	}
	if opt.QubitLevels == 0 {
		opt.QubitLevels = 5
	}
	if opt.OtherLevels == 0 {
		opt.OtherLevels = 6
	}
	if opt.Tol == 0 {
		opt.Tol = 1e-3
	}
	k, err := newComposite(c, opt)
	if err != nil {
		return nil, err
	}
	qa, qb := ia-1, ib-1
	if len(k.jj[qa]) == 0 || len(k.jj[qb]) == 0 {
		return nil, fmt.Errorf("%w: a qubit node without a junction", ErrCoupling)
	}
	levels := func(extra int) []int {
		lv := make([]int, len(k.nodes))
		for i := range lv {
			lv[i] = opt.OtherLevels + extra
			if i == qa || i == qb {
				lv[i] = opt.QubitLevels + extra
			}
		}
		return lv
	}
	splitting := func(s float64, lv []int) (float64, float64, error) {
		w, V, _, stride, err := k.spectrum(qa, qb, s, lv)
		if err != nil {
			return 0, 0, err
		}
		lo, hi := pair(w, V, stride, qa, qb)
		e0 := w[sortIdx(w)[0]]
		return hi - lo, 0.5*(hi+lo) - e0, nil
	}
	// Golden-section search on u = ln s over [ln ½, ln 2] for the closest
	// approach (the splitting is unimodal through the anticrossing), then
	// a parabola through Δ² at the final bracket: near the crossing qubit
	// b's frequency is linear in u, so Δ² = (f_a − f_b(u))² + 4g² is
	// quadratic and its minimum is 4g².
	minimize := func(lv []int) (float64, float64, float64, error) {
		lo, hi := math.Log(0.5), math.Log(2)
		gr := (math.Sqrt(5) - 1) / 2
		x1, x2 := hi-gr*(hi-lo), lo+gr*(hi-lo)
		f1, _, err := splitting(math.Exp(x1), lv)
		if err != nil {
			return 0, 0, 0, err
		}
		f2, _, err := splitting(math.Exp(x2), lv)
		if err != nil {
			return 0, 0, 0, err
		}
		for it := 0; it < 14; it++ {
			if f1 < f2 {
				hi, x2, f2 = x2, x1, f1
				x1 = hi - gr*(hi-lo)
				if f1, _, err = splitting(math.Exp(x1), lv); err != nil {
					return 0, 0, 0, err
				}
			} else {
				lo, x1, f1 = x1, x2, f2
				x2 = lo + gr*(hi-lo)
				if f2, _, err = splitting(math.Exp(x2), lv); err != nil {
					return 0, 0, 0, err
				}
			}
		}
		if lo < math.Log(0.5)+1e-3 || hi > math.Log(2)-1e-3 {
			return 0, 0, 0, fmt.Errorf("%w: no anticrossing for qubit b's critical current within ×½…×2", ErrCoupling)
		}
		// Parabola through (x1, f1²), (x2, f2²) and the midpoint of the
		// wider bracket.
		xm := 0.5 * (lo + hi)
		fm, m, err := splitting(math.Exp(xm), lv)
		if err != nil {
			return 0, 0, 0, err
		}
		X := [3]float64{x1, xm, x2}
		Y := [3]float64{f1 * f1, fm * fm, f2 * f2}
		// Divided differences.
		d1 := (Y[1] - Y[0]) / (X[1] - X[0])
		d2 := (Y[2] - Y[1]) / (X[2] - X[1])
		a2 := (d2 - d1) / (X[2] - X[0])
		if !(a2 > 0) {
			return fm, m, math.Exp(xm), nil
		}
		b1 := d1 - a2*(X[0]+X[1])
		xs := -b1 / (2 * a2)
		ymin := Y[0] + d1*(xs-X[0]) + a2*(xs-X[0])*(xs-X[1])
		if !(ymin > 0) || ymin > fm*fm {
			return fm, m, math.Exp(xm), nil
		}
		return math.Sqrt(ymin), m, math.Exp(xs), nil
	}
	lv := levels(0)
	d, m, s, err := minimize(lv)
	if err != nil {
		return nil, err
	}
	r := &BusResult{G: d / (2 * Planck), Scale: s, F: m / Planck, Dim: 1}
	for _, l := range lv {
		r.Dim *= l
	}
	d2, _, _, err := minimize(levels(1))
	if err != nil {
		return nil, err
	}
	r.Convergence = math.Abs(d2-d) / d2
	if r.Convergence > opt.Tol {
		return r, fmt.Errorf("%w: g moved by %.2g with one more level per node", ErrNotConverged, r.Convergence)
	}
	// The circuit as given: dressed qubit frequencies and direct couplings.
	w, V, subs, stride, err := k.spectrum(qa, qb, 1, lv)
	if err != nil {
		return nil, err
	}
	e0 := w[sortIdx(w)[0]]
	// Dressed frequency of each qubit: the level with most weight on its
	// own first excitation.
	dressed := func(q int) float64 {
		D := len(w) / 2
		x := stride[q]
		best, bw := 0.0, -1.0
		for v := range w {
			wt := V[x][v]*V[x][v] + V[x+D][v]*V[x+D][v]
			if wt > bw {
				best, bw = w[v], wt
			}
		}
		return (best - e0) / Planck
	}
	r.Fa, r.Fb = dressed(qa), dressed(qb)
	r.Direct = map[string]float64{}
	for i := range k.nodes {
		if i == qa || i == qb {
			continue
		}
		for _, q := range []int{qa, qb} {
			v := complex(k.Ci[q][i], 0) * subs[q].Q[1][0] * subs[i].Q[1][0]
			if k.Li[q][i] != 0 {
				v += complex(k.Li[q][i], 0) * subs[q].Phi[1][0] * subs[i].Phi[1][0]
			}
			key := "a:"
			if q == qb {
				key = "b:"
			}
			r.Direct[key+c.NodeNames[k.nodes[i]]] = cmplx.Abs(v) / Planck
		}
	}
	H, _, st, err := k.hamiltonian(qb, r.Scale, lv)
	if err != nil {
		return nil, err
	}
	r.Dispersive = cmplx.Abs(secondOrder(H, subs, st, qa, qb)) / Planck
	return r, nil
}
