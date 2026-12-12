// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package evo

// Q7: objectives for superconducting qubit circuits, from the candidate's
// own spectrum (package quantum, stages Q1–Q4).

import (
	"errors"
	"fmt"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/quantum"
)

// ErrNoQubit reports a candidate without a qubit to measure (no junction,
// or a spectrum with fewer than three levels).
var ErrNoQubit = errors.New("evo: no qubit in the circuit")

// QubitSpectrum is what the qubit objectives read: the first transition
// f01 and the anharmonicity α = f12 − f01 [Hz], and the energy lifetime T1
// [s] the circuit's own resistors give the mode the qubit lives in
// (first-order participation, Purcell decay; +Inf without resistors).
//
// Dispersion is the charge dispersion of f01, |ε₁ − ε₀| with
// ε_m = E_m(n_g = ½) − E_m(n_g = 0) [Hz] (Koch et al. 2007 eq. 2.17): the
// peak-to-peak swing of f01 with offset charge, which sets charge-noise
// dephasing. It is computed for single-node qubits (charge basis) and is
// NaN for circuits solved by black-box quantization.
type QubitSpectrum struct {
	F01, Alpha, T1 float64
	Dispersion     float64
	Solver         string
}

// lossless returns c without its resistors.
func lossless(c *circuit.Circuit) (*circuit.Circuit, bool) {
	d := *c
	d.Elements = nil
	has := false
	for _, e := range c.Elements {
		if e.Kind == circuit.Resistor {
			has = true
			continue
		}
		d.Elements = append(d.Elements, e)
	}
	return &d, has
}

// Qubit measures the candidate once (memoized): a single node of
// capacitors and junctions is solved exactly in the charge basis at
// n_g = ¼ (the centre of the charge band); anything else by black-box
// quantization on the linear modes (quantum.QuantizeJunctions).
func Qubit(e *Eval) (*QubitSpectrum, error) {
	v, err := e.Memo("quantum qubit", func() (any, error) {
		c, lossy := lossless(e.Circuit)
		jj, ind := 0, false
		for _, el := range c.Elements {
			switch el.Kind {
			case circuit.Josephson:
				jj++
			case circuit.Inductor, circuit.NonlinearInductor:
				ind = true
			}
		}
		if jj == 0 {
			return nil, ErrNoQubit
		}
		q := &QubitSpectrum{T1: math.Inf(1), Dispersion: math.NaN()}
		var lev []float64
		if c.NumNodes() == 2 && !ind {
			r, err := quantum.QuantizeJunction(c, quantum.JunctionOptions{OffsetCharge: 0.25, Levels: 3})
			if err != nil {
				return nil, err
			}
			lev, q.Solver = r.Energies, "charge basis"
			q.Dispersion = math.Abs(r.ChargeDispersion[1]-r.ChargeDispersion[0]) / quantum.Planck
		} else {
			r, err := quantum.QuantizeJunctions(c, quantum.JunctionsOptions{Cutoff: 14, MaxDim: 300, Levels: 3, Tol: 1e-4})
			if err != nil {
				return nil, err
			}
			lev, q.Solver = r.Energies, "black box"
		}
		if len(lev) < 3 {
			return nil, ErrNoQubit
		}
		q.F01 = (lev[1] - lev[0]) / quantum.Planck
		q.Alpha = (lev[2]-lev[1])/quantum.Planck - q.F01
		if lossy {
			l, err := quantum.Losses(e.Circuit, quantum.LossOptions{})
			if err != nil {
				return nil, err
			}
			// The qubit's mode: the linear mode nearest its transition.
			best := math.Inf(1)
			for _, m := range l.Modes {
				f := m.Omega / (2 * math.Pi)
				if d := math.Abs(f - q.F01); d < best {
					best = d
					q.T1 = 1 / m.Kappa
				}
			}
		}
		return q, nil
	})
	if err != nil {
		return nil, err
	}
	return v.(*QubitSpectrum), nil
}

// QubitFrequency: relative error of f01 from target [Hz].
func QubitFrequency(target float64) Objective {
	return Objective{Name: fmt.Sprintf("qubit f01 %g Hz", target), Weight: 1, Eval: func(e *Eval) (float64, error) {
		q, err := Qubit(e)
		if err != nil {
			return 0, err
		}
		return math.Abs(q.F01-target) / target, nil
	}}
}

// QubitAnharmonicity: relative error of α = f12 − f01 from target [Hz]
// (negative for a transmon).
func QubitAnharmonicity(target float64) Objective {
	return Objective{Name: fmt.Sprintf("qubit α %g Hz", target), Weight: 1, Eval: func(e *Eval) (float64, error) {
		q, err := Qubit(e)
		if err != nil {
			return 0, err
		}
		return math.Abs(q.Alpha-target) / math.Abs(target), nil
	}}
}

// ErrNoDispersion reports a qubit whose charge dispersion is not
// computed (a multi-node circuit solved by black-box quantization).
// It wraps analysis.ErrNoMeasurement, so it takes that penalty class.
var ErrNoDispersion = fmt.Errorf("%w: charge dispersion needs a single-node qubit", analysis.ErrNoMeasurement)

// QubitChargeDispersion: excess of the charge dispersion of f01 over max
// [Hz] in decades (0 when at or below max). Pushes E_J/E_C up, against
// the anharmonicity objective, as in Koch's transmon design trade-off.
func QubitChargeDispersion(max float64) Objective {
	return Objective{Name: fmt.Sprintf("qubit charge dispersion ≤ %g Hz", max), Weight: 1, Eval: func(e *Eval) (float64, error) {
		q, err := Qubit(e)
		if err != nil {
			return 0, err
		}
		if math.IsNaN(q.Dispersion) {
			return 0, ErrNoDispersion
		}
		if q.Dispersion <= max {
			return 0, nil
		}
		return math.Log10(q.Dispersion / max), nil
	}}
}

// QubitT1: shortfall of T1 below min [s] in decades (0 when T1 ≥ min).
func QubitT1(min float64) Objective {
	return Objective{Name: fmt.Sprintf("qubit T1 ≥ %g s", min), Weight: 1, Eval: func(e *Eval) (float64, error) {
		q, err := Qubit(e)
		if err != nil {
			return 0, err
		}
		return math.Max(0, math.Log10(min/q.T1)), nil
	}}
}

// Coupling measures the exchange coupling g between the qubits on nodes a
// and b once (memoized per pair), by quantum.Exchange on the lossless
// circuit with a GA-sized basis.
func Coupling(e *Eval, a, b string) (*quantum.CouplingResult, error) {
	v, err := e.Memo("quantum coupling "+a+" "+b, func() (any, error) {
		c, _ := lossless(e.Circuit)
		return quantum.Exchange(c, a, b, quantum.CouplingOptions{Cutoff: 14, MaxDim: 400, Tol: 1e-4})
	})
	if err != nil {
		return nil, err
	}
	return v.(*quantum.CouplingResult), nil
}

// QubitCoupling: relative error of the exchange coupling g between the
// qubits on nodes a and b from target [Hz].
func QubitCoupling(a, b string, target float64) Objective {
	return Objective{Name: fmt.Sprintf("qubit coupling %s–%s %g Hz", a, b, target), Weight: 1, Eval: func(e *Eval) (float64, error) {
		r, err := Coupling(e, a, b)
		if err != nil {
			return 0, err
		}
		return math.Abs(r.G-target) / target, nil
	}}
}

// BusCoupling measures the effective exchange of the qubits on nodes a and
// b through the rest of the circuit (a resonator bus, other nodes) once
// (memoized per pair), by quantum.BusExchange with a GA-sized truncation.
func BusCoupling(e *Eval, a, b string) (*quantum.BusResult, error) {
	v, err := e.Memo("quantum bus coupling "+a+" "+b, func() (any, error) {
		c, _ := lossless(e.Circuit)
		return quantum.BusExchange(c, a, b, quantum.BusOptions{QubitLevels: 4, OtherLevels: 5, Tol: 1e-2})
	})
	if err != nil {
		return nil, err
	}
	return v.(*quantum.BusResult), nil
}

// QubitBusCoupling: relative error of the effective exchange between the
// qubits on nodes a and b, through any other nodes, from target [Hz].
func QubitBusCoupling(a, b string, target float64) Objective {
	return Objective{Name: fmt.Sprintf("qubit bus coupling %s–%s %g Hz", a, b, target), Weight: 1, Eval: func(e *Eval) (float64, error) {
		r, err := BusCoupling(e, a, b)
		if err != nil {
			return 0, err
		}
		return math.Abs(r.G-target) / target, nil
	}}
}
