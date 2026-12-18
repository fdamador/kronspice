// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package optics

// Quantized cavities and transmission lines as Kron networks.
//
// A transmission line (or a one-dimensional cavity) is Kron's ladder:
// N sections of shunt capacitance C and series inductance L (Kron,
// J. Appl. Phys. 16, 172, 1945; Paul 2008 §6.4 for the lumped line). The
// ladder is an ordinary kronspice circuit, so quantum.Quantize gives its
// normal modes, each a harmonic oscillator ħω_k(n_k + ½), and the
// zero-point voltage of every node in every mode,
//
//	V_zpf,k(j) = Shape_k(j)·√(ħω_k/2)       (Shapeᵀ C Shape = 1),
//
// i.e. circuit quantization (Devoret 1995; Blais et al., RMP 93, 025005,
// 2021, §III.B for the quantized line). For the open–open (λ/2) ladder of
// N nodes the modes are ω_k = (2/√(LC)) sin(kπ/2N), k = 0 … N−1, with
// shapes cos(kπ(j + ½)/N); for one end shorted (λ/4),
// ω_k = (2/√(LC)) sin((2k+1)π/(2(2N+1))). Both tend to the continuous
// line's kπv/ℓ and (2k+1)πv/2ℓ as N → ∞.
//
// An atom or qubit at node j with effective charge q couples to mode k
// with ħg_k = q·V_zpf,k(j) (Blais et al., PRA 69, 062320, 2004, eq. 3
// form; for a transmon q = 2eβ⟨1|n̂|0⟩). In the rotating-wave
// approximation this is the multimode Jaynes–Cummings Hamiltonian
// (Jaynes & Cummings, Proc. IEEE 51, 89, 1963), solved here by Master.

import (
	"fmt"
	"math"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/quantum"
)

// Ends selects the line's terminations.
type Ends int

const (
	OpenOpen  Ends = iota // λ/2 resonator: both ends open
	OpenShort             // λ/4 resonator: far end shorted to ground
)

// Line is a quantized lumped transmission line.
type Line struct {
	Sections int
	L, C     float64 // per section [H], [F]
	Ends     Ends

	Circuit *circuit.Circuit
	Result  *quantum.Result
	// Omega[k] and Vzpf[k][j]: frequency of the k-th oscillating mode and
	// its zero-point voltage at section node j (0 … Sections−1) [V].
	Omega []float64
	Vzpf  [][]float64
}

// NewLine builds the ladder, quantizes it at temperature T and returns its
// modes. Sections ≤ 400.
func NewLine(sections int, L, C float64, ends Ends, T float64) (*Line, error) {
	if sections < 2 || sections > 400 || !(L > 0) || !(C > 0) {
		return nil, fmt.Errorf("%w: %d sections, L %g, C %g", ErrParam, sections, L, C)
	}
	b := circuit.NewBuilder("line")
	name := func(j int) string { return fmt.Sprintf("n%d", j) }
	for j := 0; j < sections; j++ {
		b.Capacitor(fmt.Sprintf("C%d", j), name(j), "0", C)
		if j+1 < sections {
			b.Inductor(fmt.Sprintf("L%d", j), name(j), name(j+1), L)
		}
	}
	if ends == OpenShort {
		b.Inductor("Lend", name(sections-1), "0", L)
	}
	c, err := b.BuildTransient()
	if err != nil {
		return nil, err
	}
	r, err := quantum.Quantize(c, quantum.Options{Temperature: T})
	if err != nil {
		return nil, err
	}
	ln := &Line{Sections: sections, L: L, C: C, Ends: ends, Circuit: c, Result: r}
	for _, m := range r.Modes {
		if m.Free {
			continue
		}
		v := make([]float64, sections)
		s := math.Sqrt(quantum.HBar * m.Omega / 2)
		for j := 0; j < sections; j++ {
			v[j] = m.Shape[c.NodeIndex(name(j))] * s
		}
		ln.Omega = append(ln.Omega, m.Omega)
		ln.Vzpf = append(ln.Vzpf, v)
	}
	return ln, nil
}

// Analytic returns the k-th oscillating mode frequency of the lumped
// ladder in closed form (k counts from 0 over oscillating modes).
func (l *Line) Analytic(k int) float64 {
	w0 := 2 / math.Sqrt(l.L*l.C)
	N := float64(l.Sections)
	if l.Ends == OpenShort {
		return w0 * math.Sin(float64(2*k+1)*math.Pi/(2*(2*N+1)))
	}
	return w0 * math.Sin(float64(k+1)*math.Pi/(2*N))
}

// QED is the multimode Jaynes–Cummings system of a two-level atom on a
// line, in the frame rotating at the atom's frequency.
type QED struct {
	Space  *Space // mode 0: the atom (dim 2), modes 1…M: line modes
	H      *Op    // rad/s
	Sm     *Op    // atom σ₋
	A      []*Op  // line-mode annihilators
	G      []float64
	Detune []float64 // ω_k − ω_atom
}

// MultimodeQED couples an atom of frequency omegaAtom and effective charge
// q at node j to the lowest `modes` modes of the line, with at most `cap`
// excitations in total (the RWA conserves their number, so the cap is
// exact for initial states inside it).
func (l *Line) MultimodeQED(node int, q, omegaAtom float64, modes, cap int) (*QED, error) {
	if node < 0 || node >= l.Sections || modes < 1 || modes > len(l.Omega) || cap < 1 {
		return nil, fmt.Errorf("%w: node %d, %d modes, cap %d", ErrParam, node, modes, cap)
	}
	dims := []int{2}
	for k := 0; k < modes; k++ {
		dims = append(dims, cap+1)
	}
	s, err := NewSpace(dims, cap)
	if err != nil {
		return nil, err
	}
	sm, _ := s.Destroy(0)
	sp := sm.Dag()
	H := NewOp(s.Dim())
	qd := &QED{Space: s, Sm: sm}
	for k := 0; k < modes; k++ {
		a, _ := s.Destroy(k + 1)
		g := q * l.Vzpf[k][node] / quantum.HBar
		det := l.Omega[k] - omegaAtom
		n := a.Dag().Mul(a)
		H = H.Add(n.Scale(complex(det, 0)))
		H = H.Add(sp.Mul(a).Add(a.Dag().Mul(sm)).Scale(complex(g, 0)))
		qd.A = append(qd.A, a)
		qd.G = append(qd.G, g)
		qd.Detune = append(qd.Detune, det)
	}
	qd.H = H
	return qd, nil
}

// JaynesCummings returns the single-mode JC system in the frame rotating
// at the cavity frequency: H = Δ σ₊σ₋ + g(a σ₊ + a† σ₋), Δ = ω_a − ω_c,
// with the cavity truncated at nc photons (mode 0 atom, mode 1 cavity).
func JaynesCummings(nc int, delta, g float64) (*Space, *Op, *Op, *Op, error) {
	if nc < 1 {
		return nil, nil, nil, nil, ErrParam
	}
	s, err := NewSpace([]int{2, nc + 1}, -1)
	if err != nil {
		return nil, nil, nil, nil, err
	}
	sm, _ := s.Destroy(0)
	a, _ := s.Destroy(1)
	sp := sm.Dag()
	H := sp.Mul(sm).Scale(complex(delta, 0)).
		Add(sp.Mul(a).Add(a.Dag().Mul(sm)).Scale(complex(g, 0)))
	return s, H, a, sm, nil
}
