// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Package quantum quantizes circuits (doc/quantum-plan.md, stage Q1).
//
// In Kron's node-pair frame (Kron 1939 Ch. XIV p. 360, Y' = Aᵀ·Y·A) the
// unknowns are node potentials; their time integrals are the node fluxes
// Φ_n = ∫V_n dt. A lossless linear network then has the Lagrangian
//
//	L = ½ Φ̇ᵀ C Φ̇ − ½ Φᵀ K Φ,   C = Aᵀ diag(C_b) A,   K = Aᵀ Γ A,
//
// with Γ the inverse of the branch inductance matrix (self L on the
// diagonal, M = k√(L1L2) off it). The charges Q = C Φ̇ are conjugate to Φ,
// and canonical quantization [Φ_n, Q_m] = iħδ_nm gives
//
//	H = ½ Qᵀ C⁻¹ Q + ½ Φᵀ K Φ
//
// (M. H. Devoret, "Quantum fluctuations in electrical circuits", Les
// Houches LXIII, 1995, §3–4; G. Burkard, R. H. Koch, D. P. DiVincenzo,
// Phys. Rev. B 69, 064503, 2004). Its normal modes are the solutions of
// K x = ω² C x, the same poles the classical AC analysis finds; each mode
// is a harmonic oscillator with levels ħω(n + ½).
//
// Nodes without capacitance carry no kinetic term. Their flux follows the
// others instantaneously and is eliminated by Kron's reduction (Kron 1939
// Ch. X): K' = K_cc − K_cm K_mm⁻¹ K_mc.
//
// The package reads circuit only; it never runs inside the solver
// (CLAUDE.md §3b rule 3) and uses the standard library alone.
package quantum

import (
	"errors"
	"fmt"
	"math"
	"sort"

	"github.com/fdamador/kronspice/circuit"
)

// Physical constants, exact in the 2019 SI (BIPM, 9th ed.).
const (
	Planck    = 6.62607015e-34 // h [J·s]
	HBar      = Planck / (2 * math.Pi)
	Boltzmann = 1.380649e-23    // k_B [J/K]
	Charge    = 1.602176634e-19 // e [C]
)

// Errors returned by Quantize. They are sentinels for errors.Is, so the GA
// can map them to penalties.
var (
	// ErrNotLossless: the circuit has an element that dissipates or
	// supplies power (R, sources other than current sources, nonlinear or
	// active devices). Losses enter at stage Q4 (Lindblad).
	ErrNotLossless = errors.New("quantum: element not allowed in a lossless LC network")
	// ErrNoModes: no node carries capacitance, so there is nothing to
	// quantize.
	ErrNoModes = errors.New("quantum: no capacitive node")
	// ErrSingular: the inductance matrix or the reduced network is
	// singular (a cut set of coupled inductors with k = 1, or a node with
	// neither capacitance nor inductance after reduction).
	ErrSingular = errors.New("quantum: singular inductance or capacitance matrix")
	// ErrBadTemperature: a negative or non-finite temperature.
	ErrBadTemperature = errors.New("quantum: invalid temperature")
)

// Options controls Quantize.
type Options struct {
	// Temperature of the bath every mode is in equilibrium with [K];
	// 0 gives the ground state (zero-point fluctuations only).
	Temperature float64
	// ZeroModeTol: modes with ω² ≤ ZeroModeTol·max ω² are free (zero)
	// modes — a node or island with capacitance but no inductive path. 0
	// means 1e-12.
	ZeroModeTol float64
}

// Mode is one normal mode of the network.
type Mode struct {
	Omega float64 // angular frequency ω [rad/s]; 0 for a free mode
	// Shape is the mode's node-flux pattern over every node (index 0,
	// ground, is 0), normalized so that Shapeᵀ C Shape = 1 [F·(Wb/…)²],
	// i.e. the mode coordinate has unit "mass". Eliminated nodes follow
	// through the reduction.
	Shape []float64
	Free  bool // zero mode: no restoring force, no ground-state energy
	// Occupation ⟨n⟩ = 1/(exp(ħω/kT) − 1) at the given temperature.
	Occupation float64
}

// Element is one element's share of the quantum state.
type Element struct {
	Name string
	Kind circuit.Kind
	// VoltageVar is ⟨V²⟩ across a capacitor [V²], FluxVar ⟨Φ²⟩ across an
	// inductor [Wb²] and CurrentVar ⟨I²⟩ through it [A²]. Zero where not
	// meaningful.
	VoltageVar, FluxVar, CurrentVar float64
	// Energy is the element's mean stored energy [J]: ½C⟨V²⟩ for a
	// capacitor, ½⟨I·Λ⟩ (incl. its share of mutual energy) for an
	// inductor. It is stored energy, never an inflow (§3c, H24, H25).
	Energy float64
}

// Result is the quantized network.
type Result struct {
	NodeNames []string
	Modes     []Mode // ascending in ω; free modes first
	// FluxVar[n] = ⟨Φ_n²⟩ [Wb²], VoltageVar[n] = ⟨V_n²⟩ [V²] and
	// ChargeVar[n] = ⟨Q_n²⟩ [C²] (Q = CΦ̇, charge on node n's capacitors),
	// over the oscillating modes. Index 0 is ground.
	FluxVar, VoltageVar, ChargeVar []float64
	Elements                       []Element
	// Energy is Σ ħω(⟨n⟩ + ½) over oscillating modes [J]; ZeroPoint is
	// its T = 0 part Σ ħω/2.
	Energy, ZeroPoint float64
	// EnergyResidual is |Σ element energies − Energy| / Energy: the ledger
	// check that the zero-point and thermal energy sits in the elements.
	EnergyResidual float64
	Temperature    float64
}

// Levels returns the lowest n energy levels of the network above its
// ground state, Σ ħω_k n_k over all occupation patterns, in ascending order
// (free modes excluded). n is capped at 10 000.
func (r *Result) Levels(n int) []float64 {
	if n <= 0 {
		return nil
	}
	if n > 10000 {
		n = 10000
	}
	var w []float64
	for _, m := range r.Modes {
		if !m.Free {
			w = append(w, HBar*m.Omega)
		}
	}
	levels := []float64{0}
	// Breadth over modes: add each mode's ladder, keep the lowest n.
	for _, e := range w {
		var next []float64
		for _, base := range levels {
			for k := 0; k < n; k++ {
				v := base + float64(k)*e
				next = append(next, v)
				if len(next) > 4*n*n+n {
					break
				}
			}
		}
		sort.Float64s(next)
		if len(next) > n {
			next = next[:n]
		}
		levels = next
	}
	return levels
}

// Quantize builds the Hamiltonian of a lossless linear circuit (C, L, K;
// independent current sources are allowed and act as open circuits) and
// returns its normal modes, the thermal or zero-point fluctuations of every
// node and element, and the energy ledger.
func Quantize(c *circuit.Circuit, opt Options) (*Result, error) {
	if c == nil {
		return nil, ErrNoModes
	}
	T := opt.Temperature
	if T < 0 || math.IsNaN(T) || math.IsInf(T, 0) {
		return nil, fmt.Errorf("%w: %g K", ErrBadTemperature, T)
	}
	tol := opt.ZeroModeTol
	if tol <= 0 {
		tol = 1e-12
	}
	nn := c.NumNodes()
	n := nn - 1 // ground eliminated
	if n <= 0 {
		return nil, ErrNoModes
	}

	// Branch lists.
	var caps, inds []circuit.Element
	indIdx := map[string]int{}
	var muts []circuit.Element
	for _, e := range c.Elements {
		switch e.Kind {
		case circuit.Capacitor:
			if e.Value <= 0 || math.IsNaN(e.Value) || math.IsInf(e.Value, 0) {
				return nil, fmt.Errorf("%w: %s = %g", ErrNotLossless, e.Name, e.Value)
			}
			caps = append(caps, e)
		case circuit.Inductor:
			if e.Value <= 0 || math.IsNaN(e.Value) || math.IsInf(e.Value, 0) {
				return nil, fmt.Errorf("%w: %s = %g", ErrNotLossless, e.Name, e.Value)
			}
			indIdx[lower(e.Name)] = len(inds)
			inds = append(inds, e)
		case circuit.Josephson:
			// Linearized at φ = 0: the Josephson inductance Φ₀/(2πI_c) in
			// parallel with the junction capacitance. QuantizeJunctions adds
			// the rest of the cosine.
			jp, err := junctionParams(c, e)
			if err != nil {
				return nil, err
			}
			l := e
			l.Kind, l.Value = circuit.Inductor, jp.LJ()
			inds = append(inds, l)
			if jp.C > 0 {
				cp := e
				cp.Name, cp.Kind, cp.Value = e.Name+".cap", circuit.Capacitor, jp.C
				caps = append(caps, cp)
			}
		case circuit.Mutual:
			muts = append(muts, e)
		case circuit.CurrentSource:
			// Open circuit: no contribution to the Hamiltonian.
		default:
			return nil, fmt.Errorf("%w: %s (%v)", ErrNotLossless, e.Name, e.Kind)
		}
	}
	if c.ECE != nil {
		return nil, fmt.Errorf("%w: ECE terms (H48) are not quantized", ErrNotLossless)
	}

	// Node capacitance matrix Cn = Aᵀ diag(C) A.
	Cn := newMat(n)
	for _, e := range caps {
		stamp(Cn, e.Nodes[0], e.Nodes[1], e.Value)
	}
	// Branch inductance matrix and its inverse Γ.
	nl := len(inds)
	var gamma [][]float64
	if nl > 0 {
		Lb := newMat(nl)
		for i, e := range inds {
			Lb[i][i] = e.Value
		}
		for _, m := range muts {
			i, ok1 := indIdx[lower(m.Couples[0])]
			j, ok2 := indIdx[lower(m.Couples[1])]
			if !ok1 || !ok2 || i == j {
				return nil, fmt.Errorf("%w: %s couples unknown inductors", ErrNotLossless, m.Name)
			}
			M := m.Value * math.Sqrt(inds[i].Value*inds[j].Value)
			Lb[i][j] += M
			Lb[j][i] += M
		}
		var err error
		gamma, err = invSPD(Lb)
		if err != nil {
			return nil, fmt.Errorf("%w: branch inductance matrix: %v", ErrSingular, err)
		}
	}
	// Node stiffness K = Aᵀ Γ A.
	K := newMat(n)
	for i, a := range inds {
		for j, b := range inds {
			g := 0.0
			if gamma != nil {
				g = gamma[i][j]
			}
			if g == 0 {
				continue
			}
			addInc(K, a.Nodes, b.Nodes, g)
		}
	}

	// Split nodes into capacitive (kept) and massless (eliminated).
	scale := 0.0
	for i := 0; i < n; i++ {
		scale = math.Max(scale, math.Abs(Cn[i][i]))
	}
	if scale == 0 {
		return nil, ErrNoModes
	}
	var keep, drop []int
	for i := 0; i < n; i++ {
		if Cn[i][i] > 1e-15*scale {
			keep = append(keep, i)
		} else {
			drop = append(drop, i)
		}
	}
	nc := len(keep)
	Cr := sub(Cn, keep, keep)
	Kr := sub(K, keep, keep)
	// Kron's reduction of the massless nodes; R maps kept fluxes to the
	// eliminated ones: Φ_m = R Φ_c, R = −K_mm⁻¹ K_mc.
	var Rmap [][]float64
	if len(drop) > 0 {
		Kmm := sub(K, drop, drop)
		Kmc := sub(K, drop, keep)
		Kmm, err := cholesky(Kmm)
		if err != nil {
			return nil, fmt.Errorf("%w: node without capacitance or inductive path: %v", ErrSingular, err)
		}
		Rmap = make([][]float64, len(drop))
		for i := range Rmap {
			Rmap[i] = make([]float64, nc)
		}
		col := make([]float64, len(drop))
		for j := 0; j < nc; j++ {
			for i := range drop {
				col[i] = -Kmc[i][j]
			}
			cholSolve(Kmm, col)
			for i := range drop {
				Rmap[i][j] = col[i]
			}
		}
		// K' = K_cc + K_cm R.
		for a := 0; a < nc; a++ {
			for b := 0; b < nc; b++ {
				s := 0.0
				for i := range drop {
					s += Kmc[i][a] * Rmap[i][b]
				}
				Kr[a][b] += s
			}
		}
	}

	// Generalized eigenproblem K' x = ω² C x through C = GGᵀ:
	// (G⁻¹ K' G⁻ᵀ) y = ω² y, x = G⁻ᵀ y, so xᵀ C x = yᵀ y = 1.
	G, err := cholesky(Cr)
	if err != nil {
		return nil, fmt.Errorf("%w: capacitance matrix: %v", ErrSingular, err)
	}
	S := make([][]float64, nc)
	for i := range S {
		S[i] = make([]float64, nc)
	}
	tmp := make([][]float64, nc)
	for j := 0; j < nc; j++ { // tmp = G⁻¹ K'
		col := make([]float64, nc)
		for i := 0; i < nc; i++ {
			col[i] = Kr[i][j]
		}
		forward(G, col)
		for i := 0; i < nc; i++ {
			if tmp[i] == nil {
				tmp[i] = make([]float64, nc)
			}
			tmp[i][j] = col[i]
		}
	}
	for i := 0; i < nc; i++ { // S = tmp G⁻ᵀ = (G⁻¹ tmpᵀ)ᵀ
		row := append([]float64(nil), tmp[i]...)
		forward(G, row)
		for j := 0; j < nc; j++ {
			S[i][j] = row[j]
		}
	}
	for i := 0; i < nc; i++ { // symmetrize round-off
		for j := i + 1; j < nc; j++ {
			v := 0.5 * (S[i][j] + S[j][i])
			S[i][j], S[j][i] = v, v
		}
	}
	w2, Y, err := jacobiEigen(S)
	if err != nil {
		return nil, fmt.Errorf("%w: %v", ErrSingular, err)
	}
	maxw2 := 0.0
	for _, v := range w2 {
		maxw2 = math.Max(maxw2, v)
	}
	for _, v := range w2 {
		if v < -tol*maxw2*1e3 {
			return nil, fmt.Errorf("%w: negative ω² = %g (stiffness not positive)", ErrSingular, v)
		}
	}

	r := &Result{
		NodeNames:   append([]string(nil), c.NodeNames...),
		FluxVar:     make([]float64, nn),
		VoltageVar:  make([]float64, nn),
		ChargeVar:   make([]float64, nn),
		Temperature: T,
	}
	order := make([]int, nc)
	for i := range order {
		order[i] = i
	}
	sort.SliceStable(order, func(a, b int) bool { return w2[order[a]] < w2[order[b]] })
	for _, k := range order {
		y := make([]float64, nc)
		for i := 0; i < nc; i++ {
			y[i] = Y[i][k]
		}
		backT(G, y) // x = G⁻ᵀ y
		shape := make([]float64, nn)
		for a, node := range keep {
			shape[node+1] = y[a]
		}
		for i, node := range drop {
			s := 0.0
			for a := 0; a < nc; a++ {
				s += Rmap[i][a] * y[a]
			}
			shape[node+1] = s
		}
		m := Mode{Shape: shape}
		if w2[k] <= tol*maxw2 || maxw2 == 0 {
			m.Free = true
		} else {
			m.Omega = math.Sqrt(w2[k])
			if T > 0 {
				x := HBar * m.Omega / (Boltzmann * T)
				m.Occupation = 1 / math.Expm1(x)
			}
		}
		r.Modes = append(r.Modes, m)
	}

	// Fluctuations. For a unit-mass oscillator coordinate q of a mode,
	// ⟨q²⟩ = ħ/(2ω)·(2⟨n⟩+1), ⟨q̇²⟩ = ħω/2·(2⟨n⟩+1); modes are independent.
	type mstat struct{ qq, pp float64 }
	ms := make([]mstat, len(r.Modes))
	for k, m := range r.Modes {
		if m.Free {
			continue
		}
		f := 2*m.Occupation + 1
		ms[k] = mstat{HBar / (2 * m.Omega) * f, HBar * m.Omega / 2 * f}
		r.Energy += HBar * m.Omega * (m.Occupation + 0.5)
		r.ZeroPoint += HBar * m.Omega / 2
	}
	pair := func(a, b int, kind int) float64 { // variance of (Φ_a − Φ_b) or its rate
		s := 0.0
		for k, m := range r.Modes {
			d := m.Shape[a] - m.Shape[b]
			if kind == 0 {
				s += d * d * ms[k].qq
			} else {
				s += d * d * ms[k].pp
			}
		}
		return s
	}
	for node := 1; node < nn; node++ {
		r.FluxVar[node] = pair(node, 0, 0)
		r.VoltageVar[node] = pair(node, 0, 1)
		// Q_n = Σ_m C_nm Φ̇_m.
		s := 0.0
		for k, m := range r.Modes {
			q := 0.0
			for j := 1; j < nn; j++ {
				q += Cn[node-1][j-1] * m.Shape[j]
			}
			s += q * q * ms[k].pp
		}
		r.ChargeVar[node] = s
	}
	sum := 0.0
	for _, e := range caps {
		v := pair(e.Nodes[0], e.Nodes[1], 1)
		el := Element{Name: e.Name, Kind: e.Kind, VoltageVar: v, Energy: 0.5 * e.Value * v}
		sum += el.Energy
		r.Elements = append(r.Elements, el)
	}
	// Inductor currents I = Γ ψ (ψ branch flux); energy ½⟨ψᵀΓψ⟩ split
	// per branch as ½⟨ψ_i I_i⟩.
	for i, e := range inds {
		var fv, iv, en float64
		for k, m := range r.Modes {
			psi := func(b circuit.Element) float64 { return m.Shape[b.Nodes[0]] - m.Shape[b.Nodes[1]] }
			pi := psi(e)
			cur := 0.0
			for j, b := range inds {
				cur += gamma[i][j] * psi(b)
			}
			fv += pi * pi * ms[k].qq
			iv += cur * cur * ms[k].qq
			en += 0.5 * pi * cur * ms[k].qq
		}
		el := Element{Name: e.Name, Kind: e.Kind, FluxVar: fv, CurrentVar: iv, Energy: en}
		sum += el.Energy
		r.Elements = append(r.Elements, el)
	}
	if r.Energy > 0 {
		r.EnergyResidual = math.Abs(sum-r.Energy) / r.Energy
	}
	return r, nil
}

func lower(s string) string {
	b := []byte(s)
	for i, ch := range b {
		if ch >= 'A' && ch <= 'Z' {
			b[i] = ch + 'a' - 'A'
		}
	}
	return string(b)
}

func newMat(n int) [][]float64 {
	m := make([][]float64, n)
	for i := range m {
		m[i] = make([]float64, n)
	}
	return m
}

// stamp adds v·(e_a − e_b)(e_a − e_b)ᵀ over non-ground nodes.
func stamp(m [][]float64, a, b int, v float64) {
	addInc(m, [2]int{a, b}, [2]int{a, b}, v)
}

// addInc adds g·(e_a1 − e_a2)(e_b1 − e_b2)ᵀ (Aᵀ Γ A for one Γ entry).
func addInc(m [][]float64, a, b [2]int, g float64) {
	sa := [2]float64{1, -1}
	for p := 0; p < 2; p++ {
		for q := 0; q < 2; q++ {
			i, j := a[p], b[q]
			if i == 0 || j == 0 {
				continue
			}
			m[i-1][j-1] += sa[p] * sa[q] * g
		}
	}
}

func sub(m [][]float64, rows, cols []int) [][]float64 {
	out := make([][]float64, len(rows))
	for i, r := range rows {
		out[i] = make([]float64, len(cols))
		for j, c := range cols {
			out[i][j] = m[r][c]
		}
	}
	return out
}

// cholesky returns G with A = G Gᵀ (lower triangular).
func cholesky(a [][]float64) ([][]float64, error) {
	n := len(a)
	g := newMat(n)
	scale := 0.0
	for i := 0; i < n; i++ {
		scale = math.Max(scale, math.Abs(a[i][i]))
	}
	for j := 0; j < n; j++ {
		s := a[j][j]
		for k := 0; k < j; k++ {
			s -= g[j][k] * g[j][k]
		}
		if !(s > 1e-13*scale) {
			return nil, fmt.Errorf("not positive definite at row %d", j)
		}
		g[j][j] = math.Sqrt(s)
		for i := j + 1; i < n; i++ {
			t := a[i][j]
			for k := 0; k < j; k++ {
				t -= g[i][k] * g[j][k]
			}
			g[i][j] = t / g[j][j]
		}
	}
	return g, nil
}

func forward(g [][]float64, b []float64) { // solve G x = b in place
	for i := range b {
		s := b[i]
		for k := 0; k < i; k++ {
			s -= g[i][k] * b[k]
		}
		b[i] = s / g[i][i]
	}
}

func backT(g [][]float64, b []float64) { // solve Gᵀ x = b in place
	for i := len(b) - 1; i >= 0; i-- {
		s := b[i]
		for k := i + 1; k < len(b); k++ {
			s -= g[k][i] * b[k]
		}
		b[i] = s / g[i][i]
	}
}

func cholSolve(g [][]float64, b []float64) { forward(g, b); backT(g, b) }

func invSPD(a [][]float64) ([][]float64, error) {
	g, err := cholesky(a)
	if err != nil {
		return nil, err
	}
	n := len(a)
	inv := newMat(n)
	col := make([]float64, n)
	for j := 0; j < n; j++ {
		for i := range col {
			col[i] = 0
		}
		col[j] = 1
		cholSolve(g, col)
		for i := 0; i < n; i++ {
			inv[i][j] = col[i]
		}
	}
	return inv, nil
}

// jacobiEigen diagonalizes a symmetric matrix by cyclic Jacobi rotations
// (Golub & Van Loan, Matrix Computations, 4th ed., §8.5). Returns the
// eigenvalues and the eigenvectors as columns of V.
func jacobiEigen(a [][]float64) ([]float64, [][]float64, error) {
	n := len(a)
	A := make([][]float64, n)
	for i := range A {
		A[i] = append([]float64(nil), a[i]...)
	}
	V := newMat(n)
	for i := range V {
		V[i][i] = 1
	}
	for sweep := 0; sweep < 100; sweep++ {
		off, norm := 0.0, 0.0
		for i := 0; i < n; i++ {
			for j := 0; j < n; j++ {
				norm += A[i][j] * A[i][j]
				if i != j {
					off += A[i][j] * A[i][j]
				}
			}
		}
		if off <= 1e-30*norm || norm == 0 {
			w := make([]float64, n)
			for i := range w {
				w[i] = A[i][i]
			}
			return w, V, nil
		}
		for p := 0; p < n-1; p++ {
			for q := p + 1; q < n; q++ {
				if A[p][q] == 0 {
					continue
				}
				theta := (A[q][q] - A[p][p]) / (2 * A[p][q])
				t := math.Copysign(1, theta) / (math.Abs(theta) + math.Sqrt(theta*theta+1))
				cs := 1 / math.Sqrt(t*t+1)
				sn := t * cs
				for k := 0; k < n; k++ {
					akp, akq := A[k][p], A[k][q]
					A[k][p] = cs*akp - sn*akq
					A[k][q] = sn*akp + cs*akq
				}
				for k := 0; k < n; k++ {
					apk, aqk := A[p][k], A[q][k]
					A[p][k] = cs*apk - sn*aqk
					A[q][k] = sn*apk + cs*aqk
				}
				for k := 0; k < n; k++ {
					vkp, vkq := V[k][p], V[k][q]
					V[k][p] = cs*vkp - sn*vkq
					V[k][q] = sn*vkp + cs*vkq
				}
			}
		}
	}
	return nil, nil, errors.New("Jacobi eigen solver did not converge")
}
