// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"math/cmplx"
)

// withLoad is the same bench with another resistor at the far end; the
// geometry and its integrals are shared.
func (b *Bench) withLoad(r float64) *Bench {
	c := *b.C
	c.Load = r
	s := *b.S
	s.c = &c
	im := *b.Im
	im.c = &c
	return &Bench{&c, &s, &im}
}

// standingPart shows the wave on the open coil, which stands, beside the
// wave on the same coil with a load that takes it in, which travels.
func standingPart(b *Bench, data string) error {
	fmt.Println("STANDING AND TRAVELLING WAVES (bifilar, driven at the centre)")
	const lo, n = 10e3, 296
	fs, g := make([]float64, n), make([]float64, n)
	gain := func(f float64) float64 {
		p, err := b.C.AC(f)
		if err != nil {
			return 0
		}
		return b.C.Gain(p)
	}
	parallel(n, func(i int) { fs[i] = lo * math.Pow(10, float64(i)/200); g[i] = gain(fs[i]) })
	fmt.Println("  far end    frequency   gain   zeros of the current along the wire   peak flow / mean flow, middle   energy flowing back")
	type wave struct {
		name string
		b    *Bench
		p    *Phasors
	}
	var ws []wave
	for _, pk := range refine(fs, g, gain) {
		p, err := b.C.AC(pk[0])
		if err != nil {
			return err
		}
		if len(ws) < 4 {
			ws = append(ws, wave{fmt.Sprintf("open%d", len(ws)+1), b, p})
		}
	}
	// The load that lets the least energy back through the middle at f1.
	f1 := ws[0].p.F
	back := func(r float64) float64 {
		l := b.withLoad(r)
		q, err := l.C.AC(f1)
		if err != nil {
			return -1
		}
		_, _, x := l.S.cycle(q)
		return -x
	}
	rs, y := make([]float64, 61), make([]float64, 61)
	parallel(len(rs), func(i int) { rs[i] = 100 * math.Pow(10, float64(i)/20); y[i] = back(rs[i]) })
	k := 1
	for i := 1; i+1 < len(y); i++ {
		if y[i] > y[k] {
			k = i
		}
	}
	l := b.withLoad(golden(rs[k-1], rs[k+1], 28, back))
	q, err := l.C.AC(f1)
	if err != nil {
		return err
	}
	ws = append(ws, wave{"load", l, q})
	var rows, wire, volts [][]float64
	for w, x := range ws {
		mean, swing, back := x.b.S.cycle(x.p)
		zero := 0
		top := 0.0
		for _, i := range x.p.I {
			top = math.Max(top, cmplx.Abs(i))
		}
		// sign changes of the current at the instant it is largest
		k := 0
		for i, v := range x.p.I {
			if cmplx.Abs(v) > cmplx.Abs(x.p.I[k]) {
				k = i
			}
		}
		rot := cmplx.Conj(x.p.I[k]) / complex(cmplx.Abs(x.p.I[k]), 0)
		last := 0.0
		for i, v := range x.p.I {
			r := real(v * rot)
			if math.Abs(r) > 0.02*top {
				if last*r < 0 {
					zero++
				}
				last = r
			}
			wire = append(wire, []float64{float64(w), float64(i), real(v * rot), imag(v * rot)})
		}
		for t, pos := range x.b.C.Pos { // turn along the wire, radius, voltage
			volts = append(volts, []float64{float64(w), float64(t), x.b.C.R[pos], real(x.p.V[pos]), imag(x.p.V[pos])})
		}
		end := "open"
		if x.b.C.Load > 0 {
			end = fmt.Sprintf("%.0f Ω", x.b.C.Load)
		}
		fmt.Printf("  %-8s   %6.2f kHz  %5.1f                   %d                              %7.1f                      %5.1f %%\n",
			end, x.p.F/1e3, x.b.C.Gain(x.p), zero, (mean+swing)/mean, 100*back)
		const steps = 72
		for k := 0; k < steps; k++ {
			th := math.Pi * float64(k) / steps
			s := x.b.S.Instant(x.p, th)
			for g, r := range x.b.S.R {
				if r < 7 {
					rows = append(rows, []float64{float64(w), th * 180 / math.Pi, r, flow(s, g)})
				}
			}
		}
	}
	fmt.Println()
	if err := writeCSV(data, "wave_wire", "case,branch,re,im", wire); err != nil {
		return err
	}
	if err := writeCSV(data, "wave_volts", "case,turn,r,re,im", volts); err != nil {
		return err
	}
	return writeCSV(data, "wave_flow", "case,deg,r,p", rows)
}
