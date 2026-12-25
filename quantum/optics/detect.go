// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package optics

// Detectors. A real photodetector of efficiency η is an ideal counter
// behind a beam splitter of transmission η (Loudon 2000, §6.10;
// Kok & Lovett, Introduction to Optical Quantum Information Processing,
// 2010, §6.1): n photons give k counts with probability
// C(n, k) ηᵏ(1 − η)^(n−k). A threshold detector (single-photon avalanche
// diode, superconducting nanowire without number resolution) only says
// "click" or "no click": P(no click | n) = (1 − d)(1 − η)ⁿ with dark-count
// probability d per gate. Both POVMs are diagonal in the Fock basis.

import (
	"fmt"
	"math"
)

// Detector is one detector watching one mode.
type Detector struct {
	Mode int
	Eta  float64 // efficiency, 0 … 1
	Dark float64 // dark-count (or afterpulse/background) probability per gate
}

func (d Detector) check(s *Space) error {
	if d.Mode < 0 || d.Mode >= len(s.Dims) {
		return ErrMode
	}
	if !(d.Eta >= 0 && d.Eta <= 1) || !(d.Dark >= 0 && d.Dark <= 1) {
		return fmt.Errorf("%w: η %g, dark %g", ErrParam, d.Eta, d.Dark)
	}
	return nil
}

// noClick returns P(no click | n photons).
func (d Detector) noClick(n int) float64 {
	return (1 - d.Dark) * math.Pow(1-d.Eta, float64(n))
}

// CountPOVM returns, for each basis state, the probability that a counter
// of efficiency η on mode k reads exactly `count` photons.
func CountPOVM(s *Space, k, count int, eta float64) ([]float64, error) {
	if k < 0 || k >= len(s.Dims) {
		return nil, ErrMode
	}
	if !(eta >= 0 && eta <= 1) || count < 0 {
		return nil, ErrParam
	}
	out := make([]float64, s.Dim())
	for i, b := range s.basis {
		n := b[k]
		if count > n {
			continue
		}
		out[i] = binom(n, count) * math.Pow(eta, float64(count)) * math.Pow(1-eta, float64(n-count))
	}
	return out, nil
}

func binom(n, k int) float64 {
	return math.Round(fact(n) / (fact(k) * fact(n-k)))
}

// Clicks returns the joint click probabilities of threshold detectors for
// a state with Fock-basis populations pop (Diagonal(ρ) or Populations(ψ)):
// out[mask] with bit d of mask set when detector d clicks. The total is
// Σ pop (the state's norm).
func Clicks(s *Space, pop []float64, dets []Detector) ([]float64, error) {
	if len(pop) != s.Dim() {
		return nil, ErrDim
	}
	if len(dets) > 16 {
		return nil, fmt.Errorf("%w: %d detectors", ErrParam, len(dets))
	}
	for _, d := range dets {
		if err := d.check(s); err != nil {
			return nil, err
		}
	}
	out := make([]float64, 1<<uint(len(dets)))
	q := make([]float64, len(dets))
	for i, b := range s.basis {
		p := pop[i]
		if p == 0 {
			continue
		}
		for di, d := range dets {
			q[di] = d.noClick(b[d.Mode])
		}
		for mask := range out {
			v := p
			for di := range dets {
				if mask>>uint(di)&1 == 1 {
					v *= 1 - q[di]
				} else {
					v *= q[di]
				}
			}
			out[mask] += v
		}
	}
	return out, nil
}

// Coincidence returns P(all of the listed detectors click), summed over
// the others.
func Coincidence(probs []float64, which ...int) float64 {
	var want int
	for _, w := range which {
		want |= 1 << uint(w)
	}
	s := 0.0
	for mask, p := range probs {
		if mask&want == want {
			s += p
		}
	}
	return s
}

// Correlation returns the polarization correlation of a Bell analyzer
// from four detectors [A+, A−, B+, B−] (indices into Clicks' mask):
// E = (C++ + C−− − C+− − C−+)/(C++ + C−− + C+− + C−+), counting only
// events where exactly one detector on each side clicked, as a
// coincidence counter does (Clauser, Horne, Shimony & Holt, PRL 23, 880,
// 1969; Aspect, Grangier & Roger, PRL 49, 91, 1982).
func Correlation(probs []float64, aPlus, aMinus, bPlus, bMinus int) (E, coinc float64) {
	pick := func(a, b int) float64 {
		s := 0.0
		for mask, p := range probs {
			on := func(k int) bool { return mask>>uint(k)&1 == 1 }
			if on(a) && on(b) && on(aPlus) != on(aMinus) && on(bPlus) != on(bMinus) {
				s += p
			}
		}
		return s
	}
	pp, mm := pick(aPlus, bPlus), pick(aMinus, bMinus)
	pm, mp := pick(aPlus, bMinus), pick(aMinus, bPlus)
	coinc = pp + mm + pm + mp
	if coinc == 0 {
		return 0, 0
	}
	return (pp + mm - pm - mp) / coinc, coinc
}
