// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
)

// The output coil stands between the HV coil and the series bifilar coils,
// grounded at its base: an electric shield, like a triode's grid between
// anode and cathode. GridMu is the screening factor of parallel wires of
// radius a at pitch p, a distance x from the anode (Vogdes & Elder, Phys.
// Rev. 24, 683, 1924, valid for thick wires):
//
//	μ = (2πx/p − ln cosh(2πa/p)) / ln coth(2πa/p).
//
// A field line of the HV coil gets past the winding once for every μ that
// end on it.
func (d Design) GridMu() float64 {
	p := Height / float64(d.NO)
	u := 2 * math.Pi * (WireO / 2) / p
	return (2*math.Pi*d.Gap/p - math.Log(math.Cosh(u))) / math.Log(1/math.Tanh(u))
}

// CLeak is the direct capacitance left between the HV coil and series coil
// B: the output coil's capacitance to B over μ.
func (d Design) CLeak() float64 { return d.eps() * coax(RB, RO, Height) / d.GridMu() }

// Shield compares what crosses between the HV and the high-current coils.
type Shield struct {
	Mu            float64
	CWith, CBare  float64 // direct capacitance HV → series coil B with and without the output coil [F]
	IWith, IBare  float64 // current it carries at the operating HV voltage [A rms]
	IOut          float64 // current the output coil's own voltage drives into B [A rms, mean potential V_out/2]
	KPS, KPO, KOS float64 // magnetic coupling HV–series, HV–output, output–series
}

func (st *Stack) coupling(p, q string) float64 {
	sum := func(a, b string) float64 {
		s := 0.0
		for i, x := range st.Sec {
			for j, y := range st.Sec {
				if x.coil == a && y.coil == b {
					s += x.sign * y.sign * st.M[i][j]
				}
			}
		}
		return s
	}
	return sum(p, q) / math.Sqrt(sum(p, p)*sum(q, q))
}

func (s *State) Shield(st *Stack) Shield {
	d := s.D
	w := 2 * math.Pi * d.F
	r := Shield{Mu: d.GridMu(), CWith: d.CLeak(), CBare: d.eps() * coax(RB, d.RP(), Height),
		KPS: st.coupling("P", "B"), KPO: st.coupling("P", "O"), KOS: st.coupling("O", "B")}
	r.IWith = w * r.CWith * s.VTop() / rt2
	r.IBare = w * r.CBare * s.VTop() / rt2
	r.IOut = w * d.eps() * coax(RB, RO, Height) * cmplx.Abs(s.V["out"]) / 2 / rt2
	return r
}
