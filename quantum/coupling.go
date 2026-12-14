// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

// Two coupled qubits: the exchange coupling g between two single-node
// qubits (each a junction to ground with its capacitors and inductors),
// coupled by capacitors and inductors between their nodes.
//
// The Hamiltonian in node flux and charge (Devoret 1997; Krantz et al.,
// Appl. Phys. Rev. 6, 021318, 2019, §II.E) is
//
//	H = ½QᵀC⁻¹Q + ½ΦᵀL⁻¹Φ − Σ E_J cos φ_i,
//
// and the coupling is the off-diagonal part, (C⁻¹)_ab·Q_aQ_b (capacitive)
// and (L⁻¹)_ab·Φ_aΦ_b (inductive). Each bare qubit keeps the diagonal:
// charging energy from (C⁻¹)_ii, inductive energy from (L⁻¹)_ii (the
// coupling inductor to ground). With the bare 0→1 frequencies f_a, f_b and
// the full circuit's single-excitation levels f₁ < f₂, the exchange g is
// read from the avoided crossing,
//
//	f₂ − f₁ = √((f_a − f_b)² + (2g)²),
//
// exact for two coupled two-level systems and, in the transmon regime, to
// second order in g/(f_a − f_b − α) otherwise (Krantz eq. 31–34). Bare and
// coupled spectra come from the same solver, so its own error cancels in g.

import (
	"errors"
	"fmt"
	"math"

	"github.com/fdamador/kronspice/circuit"
)

// ErrCoupling reports a circuit that is not two single-node qubits.
var ErrCoupling = errors.New("quantum: not two coupled single-node qubits")

// CouplingOptions controls Exchange. Zero values take QuantizeJunctions'
// defaults except Cutoff (default 24), Levels (always 4) and MaxDim (default 1600).
type CouplingOptions struct {
	Cutoff, MaxDim int
	Tol            float64
}

// CouplingResult is the exchange coupling of two qubits.
type CouplingResult struct {
	// Fa, Fb are the bare 0→1 frequencies [Hz]; F1, F2 the coupled
	// circuit's single-excitation transitions [Hz]; G the exchange
	// coupling [Hz] (0 when the splitting is below the detuning).
	Fa, Fb, F1, F2, G float64
	// Capacitive and Inductive are (C⁻¹)_ab [1/F] and (L⁻¹)_ab [1/H].
	Capacitive, Inductive float64
	Dim                   int
}

// Exchange computes the coupling between the qubits on nodes a and b.
// Resistors are ignored (their losses are stage Q4); every other element
// must be a capacitor, an inductor or a junction on a, b and ground, with
// at least one junction on each qubit node.
func Exchange(c *circuit.Circuit, a, b string, opt CouplingOptions) (*CouplingResult, error) {
	ia, ib := c.NodeIndex(a), c.NodeIndex(b)
	if ia <= 0 || ib <= 0 || ia == ib {
		return nil, fmt.Errorf("%w: qubit nodes %q, %q", ErrCoupling, a, b)
	}
	if c.NumNodes() != 3 {
		return nil, fmt.Errorf("%w: %d nodes besides ground", ErrCoupling, c.NumNodes()-1)
	}
	if opt.MaxDim == 0 {
		opt.MaxDim = 1600
	}
	if opt.Cutoff == 0 {
		opt.Cutoff = 24
	}
	if opt.Tol == 0 {
		opt.Tol = 1e-6
	}
	// Capacitance and inverse-inductance matrices on (a, b); the lossless
	// circuit the full solve sees.
	slot := map[int]int{ia: 0, ib: 1}
	var C, G [2][2]float64
	add := func(m *[2][2]float64, e circuit.Element, v float64) {
		p, q := e.Nodes[0], e.Nodes[1]
		i, iok := slot[p]
		j, jok := slot[q]
		if iok {
			m[i][i] += v
		}
		if jok {
			m[j][j] += v
		}
		if iok && jok {
			m[i][j] -= v
			m[j][i] -= v
		}
	}
	full := *c
	full.Elements = nil
	jj := [2]int{}
	for _, e := range c.Elements {
		switch e.Kind {
		case circuit.Resistor:
			continue
		case circuit.Capacitor:
			add(&C, e, e.Value)
		case circuit.Inductor:
			add(&G, e, 1/e.Value)
		case circuit.Josephson:
			p, err := junctionParams(c, e)
			if err != nil {
				return nil, err
			}
			add(&C, e, p.C)
			if e.Nodes[0] != 0 && e.Nodes[1] != 0 {
				return nil, fmt.Errorf("%w: junction %s between the qubits", ErrCoupling, e.Name)
			}
			jj[slot[e.Nodes[0]+e.Nodes[1]]]++
		default:
			return nil, fmt.Errorf("%w: element %s", ErrCoupling, e.Name)
		}
		full.Elements = append(full.Elements, e)
	}
	if jj[0] == 0 || jj[1] == 0 {
		return nil, fmt.Errorf("%w: a qubit node without a junction", ErrCoupling)
	}
	det := C[0][0]*C[1][1] - C[0][1]*C[1][0]
	if !(det > 0) {
		return nil, fmt.Errorf("%w: capacitance matrix not positive definite", ErrCoupling)
	}
	Ci := [2][2]float64{{C[1][1] / det, -C[0][1] / det}, {-C[1][0] / det, C[0][0] / det}}
	r := &CouplingResult{Capacitive: Ci[0][1], Inductive: G[0][1]}

	jopt := JunctionsOptions{Cutoff: opt.Cutoff, MaxDim: opt.MaxDim, Levels: 4, Tol: opt.Tol}
	bare := func(k, node int) (float64, error) {
		d := circuit.Circuit{Title: c.Title, NodeNames: []string{"0", c.NodeNames[node]}, Models: c.Models}
		jc := 0.0
		for _, e := range full.Elements {
			if e.Kind != circuit.Josephson || e.Nodes[0]+e.Nodes[1] != node {
				continue
			}
			p, _ := junctionParams(c, e)
			jc += p.C
			e.Nodes = [2]int{1, 0}
			d.Elements = append(d.Elements, e)
		}
		cs := 1/Ci[k][k] - jc
		if !(cs > 0) {
			return 0, fmt.Errorf("%w: junction capacitance exceeds the qubit's", ErrCoupling)
		}
		d.Elements = append(d.Elements, circuit.Element{Name: "Cbare", Kind: circuit.Capacitor, Nodes: [2]int{1, 0}, Value: cs})
		if G[k][k] != 0 {
			d.Elements = append(d.Elements, circuit.Element{Name: "Lbare", Kind: circuit.Inductor, Nodes: [2]int{1, 0}, Value: 1 / G[k][k]})
		}
		q, err := QuantizeJunctions(&d, jopt)
		if err != nil {
			return 0, err
		}
		return (q.Energies[1] - q.Energies[0]) / Planck, nil
	}
	var err error
	if r.Fa, err = bare(0, ia); err != nil {
		return nil, err
	}
	if r.Fb, err = bare(1, ib); err != nil {
		return nil, err
	}
	q, err := QuantizeJunctions(&full, jopt)
	if err != nil {
		return nil, err
	}
	if len(q.Energies) < 3 {
		return nil, fmt.Errorf("%w: fewer than three levels", ErrCoupling)
	}
	r.Dim = q.Dim
	r.F1 = (q.Energies[1] - q.Energies[0]) / Planck
	r.F2 = (q.Energies[2] - q.Energies[0]) / Planck
	s, d := r.F2-r.F1, r.Fa-r.Fb
	if x := s*s - d*d; x > 0 {
		r.G = 0.5 * math.Sqrt(x)
	}
	return r, nil
}
