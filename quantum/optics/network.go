// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package optics

// A linear optical network in Kron's form.
//
// Each element (beam splitter, phase shifter, loss) is a primitive network
// acting on the amplitudes of one or two modes. The interconnected network
// is the change of frame U = U_n ⋯ U_2 U_1 on the mode creation operators,
//
//	b_j† = Σ_i U_ji a_i†,
//
// so a single photon entering mode i leaves in mode j with amplitude U_ji,
// just as Kron's connection tensor carries branch currents into mesh
// currents (Kron 1939 Ch. IV; Reck et al., PRL 73, 58, 1994, for the
// optical decomposition). The network is passive and lossless: U is
// unitary, so Σ photon number — the optical ledger — is conserved; loss is
// a beam splitter to an extra mode, which keeps the ledger closed.
//
// Photon-number states pass exactly: for input occupation s and output t
// (same total N), ⟨t|Û|s⟩ = Perm(U_{t,s}) / √(Π s_i! Π t_j!), with U_{t,s}
// the N×N matrix of rows repeated t_j times and columns s_i times
// (Scheel, quant-ph/0406127, eq. 7; Aaronson & Arkhipov, ToC 9, 143,
// 2013, Lemma 4.2). The permanent is Ryser's formula with Gray code.

import (
	"fmt"
	"math"
	"math/cmplx"
)

type element struct {
	kind  string
	i, j  int
	theta float64
	phi   float64
}

// Network is a linear optical network on a fixed number of modes.
type Network struct {
	Modes int
	elems []element
	err   error
}

// NewNetwork starts an empty network (identity) on m modes.
func NewNetwork(m int) *Network {
	n := &Network{Modes: m}
	if m < 1 {
		n.err = fmt.Errorf("%w: %d modes", ErrParam, m)
	}
	return n
}

func (n *Network) mode(k int) bool {
	if k < 0 || k >= n.Modes {
		if n.err == nil {
			n.err = fmt.Errorf("%w: %d (network has %d)", ErrMode, k, n.Modes)
		}
		return false
	}
	return true
}

// BeamSplitter adds a beam splitter between modes i and j with mixing
// angle θ (transmission cos²θ; θ = π/4 is 50:50) and phase φ:
//
//	U_ii = cos θ, U_ij = −e^(−iφ) sin θ, U_ji = e^(iφ) sin θ, U_jj = cos θ.
//
// On a polarization pair (H, V) of one beam it is a rotation of the
// polarization by θ (a half-wave plate at θ/2).
func (n *Network) BeamSplitter(i, j int, theta, phi float64) *Network {
	if n.mode(i) && n.mode(j) {
		if i == j && n.err == nil {
			n.err = fmt.Errorf("%w: beam splitter on one mode %d", ErrParam, i)
		}
		n.elems = append(n.elems, element{"bs", i, j, theta, phi})
	}
	return n
}

// PhaseShift adds a phase e^(iφ) to mode i (a delay line or path length).
func (n *Network) PhaseShift(i int, phi float64) *Network {
	if n.mode(i) {
		n.elems = append(n.elems, element{"ps", i, i, 0, phi})
	}
	return n
}

// Loss sends a fraction 1 − η of mode i into the vacuum mode `sink`
// (a beam splitter of transmission η), so absorbed photons stay booked.
func (n *Network) Loss(i, sink int, eta float64) *Network {
	if eta < 0 || eta > 1 || math.IsNaN(eta) {
		if n.err == nil {
			n.err = fmt.Errorf("%w: transmission %g", ErrParam, eta)
		}
		return n
	}
	return n.BeamSplitter(i, sink, math.Acos(math.Sqrt(eta)), 0)
}

// Unitary returns the m×m mode-transformation matrix U, row-major.
func (n *Network) Unitary() ([][]complex128, error) {
	if n.err != nil {
		return nil, n.err
	}
	m := n.Modes
	U := make([][]complex128, m)
	for i := range U {
		U[i] = make([]complex128, m)
		U[i][i] = 1
	}
	for _, e := range n.elems {
		switch e.kind {
		case "ps":
			ph := cmplx.Exp(complex(0, e.phi))
			for c := 0; c < m; c++ {
				U[e.i][c] *= ph
			}
		case "bs":
			c, s := math.Cos(e.theta), math.Sin(e.theta)
			eij := -cmplx.Exp(complex(0, -e.phi)) * complex(s, 0)
			eji := cmplx.Exp(complex(0, e.phi)) * complex(s, 0)
			for col := 0; col < m; col++ {
				a, b := U[e.i][col], U[e.j][col]
				U[e.i][col] = complex(c, 0)*a + eij*b
				U[e.j][col] = eji*a + complex(c, 0)*b
			}
		}
	}
	return U, nil
}

// Permanent returns perm(M) of a square complex matrix by Ryser's formula
// in Gray-code order (Nijenhuis & Wilf, Combinatorial Algorithms, 1978,
// ch. 23). Cost O(2^N·N); N ≤ 20.
func Permanent(M [][]complex128) (complex128, error) {
	N := len(M)
	if N == 0 {
		return 1, nil
	}
	if N > 20 {
		return 0, fmt.Errorf("%w: permanent of order %d", ErrParam, N)
	}
	for _, r := range M {
		if len(r) != N {
			return 0, ErrDim
		}
	}
	rowSum := make([]complex128, N)
	var total complex128
	var gray uint64
	for k := uint64(1); k < 1<<uint(N); k++ {
		ng := k ^ (k >> 1)
		diff := ng ^ gray
		col := 0
		for diff>>uint(col)&1 == 0 {
			col++
		}
		sign := complex(1, 0)
		if ng&diff == 0 {
			sign = -1
		}
		for r := 0; r < N; r++ {
			rowSum[r] += sign * M[r][col]
		}
		gray = ng
		p := complex(1, 0)
		for _, v := range rowSum {
			p *= v
		}
		bits := 0
		for x := ng; x != 0; x &= x - 1 {
			bits++
		}
		if bits%2 == 1 {
			total -= p
		} else {
			total += p
		}
	}
	if N%2 == 1 {
		total = -total
	}
	return total, nil
}

// Amplitude returns ⟨t|Û|s⟩ for occupation patterns s (in) and t (out).
func Amplitude(U [][]complex128, s, t []int) (complex128, error) {
	m := len(U)
	if len(s) != m || len(t) != m {
		return 0, ErrDim
	}
	var rows, cols []int
	norm := 1.0
	ns, nt := 0, 0
	for k := 0; k < m; k++ {
		if s[k] < 0 || t[k] < 0 {
			return 0, ErrParam
		}
		for x := 0; x < s[k]; x++ {
			cols = append(cols, k)
		}
		for x := 0; x < t[k]; x++ {
			rows = append(rows, k)
		}
		norm *= fact(s[k]) * fact(t[k])
		ns += s[k]
		nt += t[k]
	}
	if ns != nt {
		return 0, nil
	}
	M := make([][]complex128, ns)
	for a, r := range rows {
		M[a] = make([]complex128, ns)
		for b, c := range cols {
			M[a][b] = U[r][c]
		}
	}
	p, err := Permanent(M)
	if err != nil {
		return 0, err
	}
	return p / complex(math.Sqrt(norm), 0), nil
}

func fact(n int) float64 {
	f := 1.0
	for i := 2; i <= n; i++ {
		f *= float64(i)
	}
	return f
}

// FockOp returns the network as an operator on the space, which must
// cover the network's modes and be closed under it: for every basis state,
// every redistribution of its photons over the modes must be a basis state
// (true of Modes(m, nmax), and of any capped space with every Dims[k] >
// Cap). Extra modes beyond the network's (atoms, other beams) are left
// untouched only if the space has exactly the network's mode count; use
// Embed otherwise.
func (n *Network) FockOp(s *Space) (*Op, error) {
	U, err := n.Unitary()
	if err != nil {
		return nil, err
	}
	if len(s.Dims) != n.Modes {
		return nil, fmt.Errorf("%w: space has %d modes, network %d", ErrDim, len(s.Dims), n.Modes)
	}
	// Group basis states by total photon number; check closure.
	sectors := map[int][]int{}
	for i, b := range s.basis {
		N := 0
		for _, x := range b {
			N += x
		}
		sectors[N] = append(sectors[N], i)
	}
	for N, idx := range sectors {
		if want := compositions(N, n.Modes); want != len(idx) {
			return nil, fmt.Errorf("%w: %d of %d states with %d photons", ErrNotClosed, len(idx), want, N)
		}
	}
	op := NewOp(s.Dim())
	for _, idx := range sectors {
		for _, j := range idx {
			for _, i := range idx {
				a, err := Amplitude(U, s.basis[j], s.basis[i])
				if err != nil {
					return nil, err
				}
				op.Set(i, j, a)
			}
		}
	}
	return op, nil
}

// compositions returns C(N+m−1, m−1), the number of ways to put N photons
// in m modes.
func compositions(N, m int) int {
	r := 1.0
	for k := 1; k < m; k++ {
		r = r * float64(N+k) / float64(k)
	}
	return int(math.Round(r))
}

// Transform returns Û|ψ⟩ for a ket on the space.
func (n *Network) Transform(s *Space, psi []complex128) ([]complex128, error) {
	if len(psi) != s.Dim() {
		return nil, ErrDim
	}
	U, err := n.FockOp(s)
	if err != nil {
		return nil, err
	}
	return U.Apply(psi), nil
}
