// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

import (
	"errors"
	"fmt"
	"math"
	"math/cmplx"

	"github.com/fdamador/kronspice/circuit"
)

// Josephson-junction circuits (doc/quantum-plan.md, stage Q3).
//
// A junction stores E_J(1 − cos φ), E_J = I_cΦ₀/2π, with φ = 2πψ/Φ₀ and ψ
// the branch flux (the J element, device/josephson.go). Three solvers:
//
//   - QuantizeJunction: one node, capacitors and junctions to ground, no
//     inductor. The node phase is then compact and its conjugate is the
//     number of Cooper pairs n that crossed, an integer, so the charge
//     basis is exact: H = 4E_C(n − n_g)² − E_J cos φ, E_C = e²/2C_Σ, with
//     cos φ = ½(|n⟩⟨n+1| + h.c.) (Cooper-pair box and transmon; Bouchiat
//     et al., Phys. Scr. T76, 165, 1998; Koch et al., Phys. Rev. A 76,
//     042319, 2007).
//   - QuantizeNonlinear with junctions beside a linear inductor (rf SQUID,
//     fluxonium): the phase is extended and the oscillator basis applies;
//     NonlinearOptions.FluxBias threads an external flux through the loop.
//   - QuantizeJunctions: any number of nodes, the black-box method
//     (Nigg et al., Phys. Rev. Lett. 108, 240502, 2012): Q1's normal modes
//     with each junction linearized to L_J, then the rest of every cosine,
//     E_J(1 − cos φ_J − φ_J²/2), added in a product Fock basis. The cosine's
//     matrix elements are those of the displacement operator, exact in the
//     truncated basis (Cahill & Glauber, Phys. Rev. 177, 1857, 1969).

// ErrPeriodic is returned when a coordinate is compact (a node reached
// only through junctions and capacitors) and the chosen solver needs an
// extended one.
var ErrPeriodic = errors.New("quantum: node phase is periodic (only junctions to it); use QuantizeJunction")

const fluxQuantum = Planck / (2 * Charge)

// jjParams are one junction's RCSJ values with the area applied.
type jjParams struct{ Ic, R, C float64 }

// LJ is the Josephson inductance at φ = 0, Φ₀/(2πI_c).
func (p jjParams) LJ() float64 { return fluxQuantum / (2 * math.Pi * p.Ic) }

// EJ is the Josephson energy I_cΦ₀/2π.
func (p jjParams) EJ() float64 { return p.Ic * fluxQuantum / (2 * math.Pi) }

func junctionParams(c *circuit.Circuit, e circuit.Element) (jjParams, error) {
	m, ok := c.ModelFor(e)
	if !ok {
		return jjParams{}, fmt.Errorf("%w: %s has no JJ model", ErrNotLossless, e.Name)
	}
	a := e.Area
	if a == 0 {
		a = 1
	}
	p := jjParams{Ic: m.Params["icrit"] * a, C: m.Params["cap"] * a}
	if rn := m.Params["rn"]; rn > 0 {
		return p, fmt.Errorf("%w: %s has a shunt RN (losses are stage Q4); remove RN to quantize", ErrNotLossless, e.Name)
	}
	if !(p.Ic > 0) {
		return p, fmt.Errorf("%w: %s critical current %g", ErrNotLossless, e.Name, p.Ic)
	}
	return p, nil
}

// JunctionOptions controls QuantizeJunction.
type JunctionOptions struct {
	// OffsetCharge n_g, in Cooper pairs (2e): the charge a gate or stray
	// field induces on the island.
	OffsetCharge float64
	// Charges is the largest |n| kept (default 30; the basis is 2N + 1).
	Charges int
	// Levels wanted (default 6).
	Levels int
}

// JunctionResult is the spectrum of a single-node junction circuit.
type JunctionResult struct {
	Energies, Transitions []float64 // [J], [rad/s]
	Anharmonicity         float64   // (E₂ − E₁) − (E₁ − E₀) [J]
	EC, EJ                float64   // e²/2C_Σ and ΣI_cΦ₀/2π [J]
	// ChargeDispersion[m] = E_m(n_g = ½) − E_m(n_g = 0) [J]: the level's
	// sensitivity to offset charge (Koch 2007 eq. 2.17), the charge-noise
	// dephasing scale.
	ChargeDispersion []float64
	Convergence      float64 // largest level change from N to N + 10 charges
}

// QuantizeJunction solves a single node with capacitors and Josephson
// junctions to ground (Cooper-pair box, transmon) in the charge basis.
func QuantizeJunction(c *circuit.Circuit, opt JunctionOptions) (*JunctionResult, error) {
	if c == nil {
		return nil, ErrNoModes
	}
	if c.NumNodes() != 2 {
		return nil, fmt.Errorf("%w: %d nodes (use QuantizeJunctions)", ErrNonlinearTopology, c.NumNodes()-1)
	}
	var CS, EJ float64
	for _, e := range c.Elements {
		switch e.Kind {
		case circuit.Capacitor:
			if !(e.Value > 0) {
				return nil, fmt.Errorf("%w: %s", ErrNotLossless, e.Name)
			}
			CS += e.Value
		case circuit.Josephson:
			p, err := junctionParams(c, e)
			if err != nil {
				return nil, err
			}
			CS += p.C
			EJ += p.EJ()
		case circuit.CurrentSource:
		case circuit.Inductor, circuit.NonlinearInductor:
			return nil, fmt.Errorf("%w: %s makes the phase extended; use QuantizeNonlinear", ErrNonlinearTopology, e.Name)
		default:
			return nil, fmt.Errorf("%w: %s (%v)", ErrNotLossless, e.Name, e.Kind)
		}
	}
	if !(CS > 0) {
		return nil, ErrNoModes
	}
	if EJ == 0 {
		return nil, fmt.Errorf("%w: no junction", ErrNonlinearTopology)
	}
	N := opt.Charges
	if N <= 0 {
		N = 30
	}
	if N > 300 {
		N = 300
	}
	nl := opt.Levels
	if nl <= 0 {
		nl = 6
	}
	if nl > 2*N+1 {
		nl = 2*N + 1
	}
	EC := Charge * Charge / (2 * CS)
	levels := func(ng float64, N int) ([]float64, error) {
		d := 2*N + 1
		H := newMat(d)
		for i := 0; i < d; i++ {
			n := float64(i - N)
			H[i][i] = 4 * EC * (n - ng) * (n - ng)
			if i+1 < d {
				H[i][i+1], H[i+1][i] = -EJ/2, -EJ/2
			}
		}
		w, _, err := jacobiEigen(H)
		if err != nil {
			return nil, fmt.Errorf("%w: %v", ErrSingular, err)
		}
		idx := sortIdx(w)
		out := make([]float64, nl)
		for i := range out {
			out[i] = w[idx[i]]
		}
		return out, nil
	}
	E, err := levels(opt.OffsetCharge, N)
	if err != nil {
		return nil, err
	}
	E2, err := levels(opt.OffsetCharge, N+10)
	if err != nil {
		return nil, err
	}
	r := &JunctionResult{Energies: E, EC: EC, EJ: EJ}
	scale := math.Max(EC, EJ)
	for i := range E {
		r.Convergence = math.Max(r.Convergence, math.Abs(E[i]-E2[i])/scale)
	}
	for i := 0; i+1 < len(E); i++ {
		r.Transitions = append(r.Transitions, (E[i+1]-E[i])/HBar)
	}
	if len(E) >= 3 {
		r.Anharmonicity = (E[2] - E[1]) - (E[1] - E[0])
	}
	e0, err := levels(0, N)
	if err != nil {
		return nil, err
	}
	eh, err := levels(0.5, N)
	if err != nil {
		return nil, err
	}
	for i := range e0 {
		r.ChargeDispersion = append(r.ChargeDispersion, eh[i]-e0[i])
	}
	if r.Convergence > 1e-9 {
		return r, fmt.Errorf("%w: levels moved by %.2g of max(E_C, E_J) with 10 more charges", ErrNotConverged, r.Convergence)
	}
	return r, nil
}

// JunctionsOptions controls QuantizeJunctions.
type JunctionsOptions struct {
	// Cutoff is the number of Fock states kept per mode that a junction
	// participates in (default 12); modes no junction touches keep 2.
	Cutoff int
	// MaxDim bounds the product basis (default 800).
	MaxDim int
	// Levels wanted (default 6).
	Levels int
	// Tol is the relative convergence required of each level when every
	// participating mode's cutoff grows by 3 (default 1e-6).
	Tol float64
}

// JunctionsResult is the spectrum of a multi-node junction circuit.
type JunctionsResult struct {
	// Linear is Q1's quantization with every junction replaced by its
	// Josephson inductance: the modes the basis is built on.
	Linear *Result
	// Energies are the absolute levels [J], ascending; Transitions their
	// spacings [rad/s].
	Energies, Transitions []float64
	// Participation[j][k] is junction j's zero-point phase in mode k,
	// φ_zpf = (2π/Φ₀)(x_a − x_b)√(ħ/2ω_k) (the energy-participation
	// coordinate of black-box quantization).
	Participation [][]float64
	Dim           int
	// Cutoffs are the Fock states kept per mode.
	Cutoffs []int
	// Periodic reports a junction on an island: the result is then the
	// central-well (tight-binding) spectrum, missing only the charge
	// dispersion that QuantizeJunction computes for a single junction.
	Periodic    bool
	Convergence float64
}

// islands reports whether some node set is connected to the rest only
// through junctions and capacitors: the circuit with every junction cut to
// its capacitance has a free (zero-frequency) mode.
func islands(c *circuit.Circuit) (bool, error) {
	d := *c
	d.Elements = nil
	for _, e := range c.Elements {
		if e.Kind != circuit.Josephson {
			d.Elements = append(d.Elements, e)
			continue
		}
		p, err := junctionParams(c, e)
		if err != nil {
			return false, err
		}
		if p.C > 0 {
			e.Kind, e.Value, e.Model = circuit.Capacitor, p.C, ""
			d.Elements = append(d.Elements, e)
		}
	}
	r, err := Quantize(&d, Options{})
	if errors.Is(err, ErrNoModes) {
		return true, nil
	}
	if err != nil {
		return false, err
	}
	for _, m := range r.Modes {
		if m.Free {
			return true, nil
		}
	}
	return false, nil
}

// QuantizeJunctions quantizes a lossless circuit of capacitors, inductors
// and Josephson junctions on any number of nodes by black-box quantization.
// The phase of every node must be extended (each junction shunted by an
// inductive path or in the transmon regime E_J ≫ E_C, where the charge
// dispersion it neglects is exponentially small, Koch 2007 eq. 2.17).
func QuantizeJunctions(c *circuit.Circuit, opt JunctionsOptions) (*JunctionsResult, error) {
	lin, err := Quantize(c, Options{})
	if err != nil {
		return nil, err
	}
	for _, m := range lin.Modes {
		if m.Free {
			return nil, ErrPeriodic
		}
	}
	type jj struct {
		a, b int
		EJ   float64
	}
	var jjs []jj
	for _, e := range c.Elements {
		if e.Kind == circuit.Josephson {
			p, err := junctionParams(c, e)
			if err != nil {
				return nil, err
			}
			jjs = append(jjs, jj{e.Nodes[0], e.Nodes[1], p.EJ()})
		}
	}
	cut := opt.Cutoff
	if cut <= 0 {
		cut = 12
	}
	maxDim := opt.MaxDim
	if maxDim <= 0 {
		maxDim = 800
	}
	nl := opt.Levels
	if nl <= 0 {
		nl = 6
	}
	tol := opt.Tol
	if tol <= 0 {
		tol = 1e-6
	}
	K := len(lin.Modes)
	part := make([][]float64, len(jjs))
	active := make([]bool, K)
	for j, J := range jjs {
		part[j] = make([]float64, K)
		for k, m := range lin.Modes {
			d := m.Shape[J.a] - m.Shape[J.b]
			part[j][k] = 2 * math.Pi / fluxQuantum * d * math.Sqrt(HBar/(2*m.Omega))
			if math.Abs(part[j][k]) > 1e-3 {
				active[k] = true
			}
		}
	}
	// A junction on an island (no inductive path across it) has a periodic
	// phase: its potential has a copy of the central well every 2π. The
	// extended Fock basis then describes the central well only (the
	// tight-binding picture, exact up to the charge dispersion), and only
	// while its states stay inside it, so the cutoff of each mode is capped
	// where the junction's classical turning point √(2n+1)·|φ_zpf| reaches
	// the barrier at π.
	periodic, err := islands(c)
	if err != nil {
		return nil, err
	}
	cuts := make([]int, K)
	for k := range cuts {
		cuts[k] = 2
		if !active[k] {
			continue
		}
		cuts[k] = cut
		if periodic {
			pmax := 0.0
			for j := range jjs {
				pmax = math.Max(pmax, math.Abs(part[j][k]))
			}
			if n := int(((math.Pi/pmax)*(math.Pi/pmax) - 1) / 2); n < cuts[k] {
				cuts[k] = n
			}
			if cuts[k] < 5 {
				return nil, fmt.Errorf("%w: junction phase spread %.2f rad leaves no room in one well (E_J too small for the extended basis; use QuantizeJunction)", ErrPeriodic, pmax)
			}
		}
	}
	solve := func(cuts []int) ([]float64, int, error) {
		dims := make([]int, K)
		D := 1
		for k := range dims {
			dims[k] = cuts[k]
			D *= dims[k]
			if D > maxDim {
				return nil, D, fmt.Errorf("%w: product basis above %d states; lower Cutoff or raise MaxDim", ErrNotConverged, maxDim)
			}
		}
		if D < nl {
			return nil, D, fmt.Errorf("%w: basis of %d states for %d levels", ErrNotConverged, D, nl)
		}
		idx := make([][]int, D) // mixed-radix occupation of each basis state
		for s := 0; s < D; s++ {
			idx[s] = make([]int, K)
			r := s
			for k := K - 1; k >= 0; k-- {
				idx[s][k] = r % dims[k]
				r /= dims[k]
			}
		}
		H := newMat(D)
		for s := 0; s < D; s++ {
			for k, m := range lin.Modes {
				H[s][s] += HBar * m.Omega * (float64(idx[s][k]) + 0.5)
			}
		}
		for j, J := range jjs {
			dm := make([][][]complex128, K)
			X := make([][][]float64, K)
			X2 := make([][][]float64, K)
			for k := range dm {
				dm[k] = displacement(complex(0, part[j][k]), dims[k])
				X[k], X2[k] = quadrature(dims[k])
			}
			for s := 0; s < D; s++ {
				for t := s; t < D; t++ {
					prod := complex(1, 0)
					for k := 0; k < K; k++ {
						prod *= dm[k][idx[s][k]][idx[t][k]]
						if prod == 0 {
							break
						}
					}
					// φ² = Σ_kl p_k p_l X_k X_l on the product basis.
					phi2 := 0.0
					for k := 0; k < K; k++ {
						for l := 0; l < K; l++ {
							pk, pl := part[j][k], part[j][l]
							if pk == 0 || pl == 0 {
								continue
							}
							v := pk * pl
							ok := true
							for q := 0; q < K && ok; q++ {
								a, b := idx[s][q], idx[t][q]
								switch {
								case q == k && q == l:
									v *= X2[q][a][b]
								case q == k || q == l:
									v *= X[q][a][b]
								default:
									if a != b {
										ok = false
									}
								}
							}
							if ok {
								phi2 += v
							}
						}
					}
					val := -J.EJ * (real(prod) + 0.5*phi2)
					if s == t {
						val += J.EJ
					}
					H[s][t] += val
					if s != t {
						H[t][s] += val
					}
				}
			}
		}
		w, _, err := jacobiEigen(H)
		if err != nil {
			return nil, D, fmt.Errorf("%w: %v", ErrSingular, err)
		}
		o := sortIdx(w)
		out := make([]float64, nl)
		for i := range out {
			out[i] = w[o[i]]
		}
		return out, D, nil
	}
	E, D, err := solve(cuts)
	if err != nil {
		return nil, err
	}
	r := &JunctionsResult{Linear: lin, Energies: E, Participation: part, Dim: D, Periodic: periodic, Cutoffs: cuts}
	for i := 0; i+1 < len(E); i++ {
		r.Transitions = append(r.Transitions, (E[i+1]-E[i])/HBar)
	}
	// Convergence: every active mode three states smaller (never larger,
	// so a capped periodic basis is never pushed into the next well).
	less := make([]int, K)
	for k := range less {
		less[k] = cuts[k]
		if active[k] {
			less[k] -= 3
		}
	}
	E2, _, err := solve(less)
	if err != nil {
		return r, err
	}
	for i := range E {
		r.Convergence = math.Max(r.Convergence, math.Abs(E[i]-E2[i])/math.Abs(E[i]))
	}
	if r.Convergence > tol {
		return r, fmt.Errorf("%w: levels moved by %.2g between cutoffs %v and %v", ErrNotConverged, r.Convergence, less, cuts)
	}
	return r, nil
}

// displacement returns ⟨m|D(α)|n⟩ for m, n < N: for m ≥ n,
// √(n!/m!)·α^(m−n)·e^(−|α|²/2)·L_n^(m−n)(|α|²), and for m < n the same
// with (−α*)^(n−m) and L_m^(n−m) (Cahill & Glauber 1969, eq. 3.4). These are
// the exact matrix elements of the full operator, not of exp of a
// truncated one.
func displacement(alpha complex128, N int) [][]complex128 {
	x := real(alpha)*real(alpha) + imag(alpha)*imag(alpha)
	e := math.Exp(-x / 2)
	D := make([][]complex128, N)
	for m := range D {
		D[m] = make([]complex128, N)
	}
	for m := 0; m < N; m++ {
		for n := 0; n < N; n++ {
			lo, hi := n, m
			base := alpha
			if m < n {
				lo, hi = m, n
				base = -cmplx.Conj(alpha)
			}
			d := hi - lo
			lg1, _ := math.Lgamma(float64(lo + 1))
			lg2, _ := math.Lgamma(float64(hi + 1))
			ratio := math.Exp(0.5 * (lg1 - lg2))
			D[m][n] = complex(ratio*e*laguerre(lo, float64(d), x), 0) * cmplx.Pow(base, complex(float64(d), 0))
			if d == 0 {
				D[m][n] = complex(e*laguerre(lo, 0, x), 0)
			}
		}
	}
	return D
}

// laguerre is the generalized Laguerre polynomial L_n^(a)(x) by its
// three-term recurrence.
func laguerre(n int, a, x float64) float64 {
	if n == 0 {
		return 1
	}
	l0, l1 := 1.0, 1+a-x
	for k := 1; k < n; k++ {
		l0, l1 = l1, ((2*float64(k)+1+a-x)*l1-(float64(k)+a)*l0)/float64(k+1)
	}
	return l1
}

// quadrature returns X = a + a† and X² on N Fock states, X² exact (its last
// diagonal 2N − 1 includes the state beyond the cutoff).
func quadrature(N int) (X, X2 [][]float64) {
	X, X2 = newMat(N), newMat(N)
	for n := 0; n < N; n++ {
		if n+1 < N {
			v := math.Sqrt(float64(n + 1))
			X[n][n+1], X[n+1][n] = v, v
		}
		X2[n][n] = 2*float64(n) + 1
		if n+2 < N {
			v := math.Sqrt(float64((n + 1) * (n + 2)))
			X2[n][n+2], X2[n+2][n] = v, v
		}
	}
	return X, X2
}
