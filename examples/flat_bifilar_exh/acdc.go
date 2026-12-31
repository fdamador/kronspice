// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"math/cmplx"
)

// One coil on direct current, the other on alternating current. The force
// is F1·i_up·i_low (positive: up, for currents counted as opposed), so a
// steady current times an alternating one pushes up for half a cycle and
// down for the other half.

const mains = 50.0 // [Hz]

// Drive is the pair's currents: a direct part and a phasor (amplitude) in
// each coil, both counted in the repelling sense.
type Drive struct {
	Name           string
	UpDC, LowDC    float64
	UpAC, LowAC    complex128
	Volts          float64 // amplitude induced across the coil on direct current [V]
	Mean, Max, Min float64 // force [N]
}

func (d *Drive) at(th float64) (up, low, dup, dlow float64) { // currents, d/dθ
	e := cmplx.Exp(complex(0, th))
	return d.UpDC + real(d.UpAC*e), d.LowDC + real(d.LowAC*e), -imag(d.UpAC * e), -imag(d.LowAC * e)
}

func (d *Drive) force(f1 float64) {
	d.Mean = f1 * (d.UpDC*d.LowDC + real(d.UpAC*cmplx.Conj(d.LowAC))/2)
	d.Max, d.Min = math.Inf(-1), math.Inf(1)
	for k := 0; k < 3600; k++ {
		u, l, _, _ := d.at(2 * math.Pi * float64(k) / 3600)
		d.Max, d.Min = math.Max(d.Max, f1*u*l), math.Min(d.Min, f1*u*l)
	}
}

// induced is the current that 1 A in the other coil drives round a coil of
// resistance r and inductance l closed through its supply. In the repelling
// sense it is +jωM/(r + jωl).
func induced(w, m, r, l float64) complex128 { return complex(0, w*m) / complex(r, w*l) }

// radialFlow is E×H through the cylinder of radius r round both coils,
// ∫E_φH_z 2πr dz, over a cycle. The upper coil is at z = 0, the lower at
// −gap, in free space; one[c] is the field of coil c at 1 A.
func (p *Pair) radialFlow(d *Drive, r float64, steps int) []float64 {
	const w = 0.05
	n := 240
	lo, hi := math.Asinh(-60/w), math.Asinh(60/w)
	du := (hi - lo) / float64(n)
	var aa [2][2]float64 // ∫A_i·H_j 2πr dz
	for k := 0; k < n; k++ {
		u := lo + (float64(k)+0.5)*du
		z, dz := w*math.Sinh(u)-p.Z/2, w*math.Cosh(u)*du
		var a, h [2]float64
		for c, x := range []*Winding{p.Up, p.Low} {
			s, off := 1.0, 0.0
			if c == 1 {
				s, off = -1, p.Z // opposed sense
			}
			for _, q := range x.R {
				A, _, Bz, _, _, _ := ring(q, r, z+off)
				a[c] += s * A
				h[c] += s * Bz / (4e-7 * math.Pi)
			}
		}
		for i := range a {
			for j := range h {
				aa[i][j] += a[i] * h[j] * 2 * math.Pi * r * dz
			}
		}
	}
	om := 2 * math.Pi * mains
	out := make([]float64, steps)
	for k := range out {
		u, l, du, dl := d.at(2 * math.Pi * float64(k) / float64(steps))
		out[k] = -om * (du*(aa[0][0]*u+aa[0][1]*l) + dl*(aa[1][0]*u+aa[1][1]*l))
	}
	return out
}

func acdcPart(data string) error {
	p := NewPair(awgWinding(), tubeWinding(0.080, 0.010, 0.12), 0.3, amps)
	w := 2 * math.Pi * mains
	L1, L2, M := mutual(p.Up, p.Up, 0), mutual(p.Low, p.Low, 0), mutual(p.Up, p.Low, p.Z)
	r2 := math.Sqrt2
	fmt.Printf("ONE COIL ON DC, THE OTHER ON %.0f Hz: the 10 AWG coil 0.3 m over the ground coil, weight %.0f N; L %.1f and %.2f mH, M %.2f mH\n", mains, p.Weight, 1e3*L1, 1e3*L2, 1e3*M)
	ku, kl := induced(w, M, p.Up.Ohms, L1), induced(w, M, p.Low.Ohms, L2)
	ds := []*Drive{
		{Name: "both DC, opposed", UpDC: p.I1, LowDC: p.I2},
		{Name: "top DC, bottom AC, choke in the DC supply", UpDC: p.I1, LowAC: complex(r2*p.I2, 0), Volts: w * M * r2 * p.I2},
		{Name: "top AC, bottom DC, choke in the DC supply", UpAC: complex(r2*p.I1, 0), LowDC: p.I2, Volts: w * M * r2 * p.I1},
		{Name: "both AC, opposed", UpAC: complex(r2*p.I1, 0), LowAC: complex(r2*p.I2, 0)},
	}
	// No choke: the AC coil's current is set so that the mean lift is the weight.
	i2 := math.Sqrt(2 * p.Weight / (p.F1 * real(ku)))
	i1 := math.Sqrt(2 * p.Weight / (p.F1 * real(kl)))
	ds = append(ds,
		&Drive{Name: "top DC, bottom AC, no choke", UpDC: p.I1, UpAC: ku * complex(i2, 0), LowAC: complex(i2, 0)},
		&Drive{Name: "top AC, bottom DC, no choke", LowDC: p.I2, UpAC: complex(i1, 0), LowAC: kl * complex(i1, 0)})
	fmt.Println("  drive                                         top: DC + AC rms      bottom: DC + AC rms     force: mean      swings between          induced in the DC coil")
	var rows, flows [][]float64
	mid := (InnerR + OuterR) / 2
	type fl struct{ mean, peak float64 }
	fs := make([]fl, len(ds))
	for j, d := range ds {
		d.force(p.F1)
		v := "–"
		if d.Volts > 0 {
			v = fmt.Sprintf("%.0f V peak", d.Volts)
		}
		fmt.Printf("  %-44s %5.0f + %4.0f A        %6.0f + %4.0f A        %+6.0f N     %+7.0f … %+6.0f N       %s\n",
			d.Name, d.UpDC, cmplx.Abs(d.UpAC)/r2, d.LowDC, cmplx.Abs(d.LowAC)/r2, d.Mean, d.Min, d.Max, v)
		x := p.radialFlow(d, mid, 360)
		for k, y := range x {
			u, l, _, _ := d.at(2 * math.Pi * float64(k) / 360)
			fs[j].mean += y / 360
			fs[j].peak = math.Max(fs[j].peak, math.Abs(y))
			rows = append(rows, []float64{float64(j), float64(k), u, l, p.F1 * u * l, y})
		}
	}
	fmt.Printf("  E×H through the middle radius (%.2f m), all heights together:\n", mid)
	for j, d := range ds {
		fmt.Printf("    %-44s peak %9.1f kW, mean %+.2f kW\n", d.Name, fs[j].peak/1e3, fs[j].mean/1e3)
	}
	// The part of the flow that the direct current makes.
	a := *ds[1]
	a.UpDC = 0
	top := 0.0
	x, y := p.radialFlow(ds[1], mid, 360), p.radialFlow(&a, mid, 360)
	for k := range x {
		top = math.Max(top, math.Abs(x[k]-y[k]))
	}
	fmt.Printf("  top DC, bottom AC: the direct current adds a flow of %.1f kW peak at %.0f Hz to the AC coil's own at %.0f Hz; both average to nothing\n", top/1e3, mains, 2*mains)
	fmt.Printf("  a free coil would shake by only ±%.2f mm at %.0f Hz and fall\n\n", 1e3*(ds[1].Max/(p.Weight/Gravity))/(w*w), mains)
	for _, j := range []int{1, 2} {
		for r := 0.4; r < 6.6; r += 0.2 {
			for k, v := range p.radialFlow(ds[j], r, 72) {
				flows = append(flows, []float64{float64(j), r, float64(k), v})
			}
		}
	}
	if err := writeCSV(data, "acdc_flow", "case,r,step,p", flows); err != nil {
		return err
	}
	return writeCSV(data, "acdc", "case,deg,up,low,f,p", rows)
}
