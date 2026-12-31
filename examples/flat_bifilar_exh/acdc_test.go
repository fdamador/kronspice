// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
	"testing"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

// One coil on direct and the other on alternating current: no mean force
// whichever is which; the current induced in a closed coil against kronspice's
// coupled inductors; and E×H through a radius inside every turn against the
// loss of field energy within it.
func TestACDC(t *testing.T) {
	p := NewPair(awgWinding(), tubeWinding(0.080, 0.010, 0.12), 0.3, amps)
	r2 := math.Sqrt2
	a := &Drive{UpDC: p.I1, LowAC: complex(r2*p.I2, 0)}
	c := &Drive{UpAC: complex(r2*p.I1, 0), LowDC: p.I2}
	a.force(p.F1)
	c.force(p.F1)
	want := r2 * p.F1 * p.I1 * p.I2
	for _, d := range []*Drive{a, c} {
		if d.Mean != 0 || math.Abs(d.Max/want-1) > 1e-9 || math.Abs(d.Min/want+1) > 1e-6 {
			t.Errorf("force %g, %g … %g, want 0 and ±%g", d.Mean, d.Min, d.Max, want)
		}
	}

	w := 2 * math.Pi * mains
	L1, L2, M := mutual(p.Up, p.Up, 0), mutual(p.Low, p.Low, 0), mutual(p.Up, p.Low, p.Z)
	b := circuit.NewBuilder("coil closed over a coil on AC")
	b.Add(circuit.Element{Name: "I1", Kind: circuit.CurrentSource, ACMag: 1}, "0", "a") // 1 A into L2's dot
	b.Inductor("L2", "a", "0", L2)
	b.Inductor("L1", "b", "0", L1)
	b.Resistor("R1", "b", "0", p.Up.Ohms)
	b.Mutual("K1", "L1", "L2", M/math.Sqrt(L1*L2))
	ckt, err := b.Build()
	if err != nil {
		t.Fatal(err)
	}
	res, err := analysis.AC(ckt, analysis.ACSpec{Variation: "lin", Points: 1, FStart: mains, FStop: mains}, analysis.Options{})
	if err != nil {
		t.Fatal(err)
	}
	v, ok := res.NodeVoltage("b")
	if !ok {
		t.Fatal("no node b")
	}
	// v(b)/R leaves L1's dot, which is the opposed (repelling) sense.
	if i, k := v[0]/complex(p.Up.Ohms, 0), induced(w, M, p.Up.Ohms, L1); cmplx.Abs(i-k) > 1e-6*cmplx.Abs(k) {
		t.Errorf("induced %v, kronspice %v", k, i)
	}

	const r, wd = 0.4, 0.05
	energy := func(th float64) (u float64) {
		up, low, _, _ := a.at(th)
		const nr, nz = 8, 160
		lim := math.Asinh(60 / wd)
		dq := 2 * lim / nz
		for i := 0; i < nr; i++ {
			q := r * (float64(i) + 0.5) / nr
			for k := 0; k < nz; k++ {
				s := -lim + (float64(k)+0.5)*dq
				z, dz := wd*math.Sinh(s)-p.Z/2, wd*math.Cosh(s)*dq
				var br, bz float64
				for _, x := range p.Up.R {
					_, R, Z, _, _, _ := ring(x, q, z)
					br, bz = br+up*R, bz+up*Z
				}
				for _, x := range p.Low.R {
					_, R, Z, _, _, _ := ring(x, q, z+p.Z)
					br, bz = br-low*R, bz-low*Z
				}
				u += (br*br + bz*bz) / (8e-7 * math.Pi) * 2 * math.Pi * q * r / nr * dz
			}
		}
		return
	}
	x := p.radialFlow(a, r, 8)
	for _, k := range []int{1, 2, 3} {
		th, h := 2*math.Pi*float64(k)/8, 1e-3
		loss := -w * (energy(th+h) - energy(th-h)) / (2 * h)
		t.Logf("step %d: E×H %.4g W, energy lost %.4g W", k, x[k], loss)
		if math.Abs(x[k]-loss) > 0.01*math.Abs(x[1]) {
			t.Errorf("step %d: E×H %g W, energy lost %g W", k, x[k], loss)
		}
	}
}
