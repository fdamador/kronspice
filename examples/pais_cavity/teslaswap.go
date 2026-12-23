// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"encoding/json"
	"fmt"
	"io"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/output"
)

// The Tesla column with primary and load interchangeable (user, 2026-12-22):
// load at the top for E×B up, load at the bottom for E×B down. Moving the load
// alone is not enough, since E×B runs from the drive to the load, so the drive
// moves too: each end has the same two-way converter, which either drives the
// column or absorbs the arriving wave and returns its power to a DC bus.
//
// The absorbing converter is controlled to look like the natural impedance Z0;
// the driving one is modeled as an EMF 2·Vp behind Z0. Z0 is the controller's
// characteristic, not a resistor, so port power goes to and from the bus
// (converter losses left out).
//
// The cabin is shielded by a metal deck and a sleeve round the column. The
// sleeve is closer than the hull, which would lower Z0 there and reflect the
// wave; the winding above the deck is wound denser so that Z0 stays the same.

// SwapColumn is TeslaColumn (its Turns set the pitch below the deck) with the
// shield and the exchange.
type SwapColumn struct {
	TeslaColumn
	Deck   float64 // height of the cabin deck [m]
	Sleeve float64 // sleeve radius above it [m]
	Cycles int     // cycles in each direction
}

// DefaultSwapColumn has the deck half way up and a 0.75 m sleeve.
func DefaultSwapColumn() SwapColumn {
	t := DefaultTeslaColumn()
	return SwapColumn{TeslaColumn: t, Deck: 2.5, Sleeve: 0.75, Cycles: 5}
}

// above returns the column seen by the sleeve, with the turns that keep Z0.
func (s SwapColumn) above() TeslaColumn {
	t := s.TeslaColumn
	t.Hull = s.Sleeve
	_, _, want, _ := s.Line()
	lo, hi := t.Turns, 10*t.Turns
	for range 100 {
		t.Turns = (lo + hi) / 2
		if _, _, z, _ := t.Line(); z < want {
			lo = t.Turns
		} else {
			hi = t.Turns
		}
	}
	return t
}

// Freq makes the whole column a quarter wave long.
func (s SwapColumn) Freq() float64 {
	_, _, _, v1 := s.Line()
	_, _, _, v2 := s.above().Line()
	return 1 / (4 * (s.Deck/v1 + (s.Len-s.Deck)/v2))
}

// SwapRun is the transient: drive at the foot for Cycles, then at the top.
type SwapRun struct {
	F                  float64
	T                  []float64
	Flow               []float64 // upward power V·I just below the deck [W]
	Foot, Top          []float64 // power into the column from each converter [W]
	VMax               float64   // highest voltage on the column [V]
	Loss               []float64 // winding loss [W]
	sections, deckNode int
}

// Run simulates both directions in one transient.
func (s SwapColumn) Run() (*SwapRun, error) {
	l1, c1, z0, _ := s.Line()
	l2, c2, _, _ := s.above().Line()
	f := s.Freq()
	dz := s.Len / float64(s.N)
	nd := func(k int) string { return fmt.Sprintf("n%d", k) }
	b := circuit.NewBuilder("Tesla column, primary and load interchangeable")
	sin := func(name, p, m string, amp, delay float64) {
		b.Add(circuit.Element{Name: name, Kind: circuit.VoltageSource,
			Wave: circuit.Waveform{Kind: circuit.WaveSin, Args: []float64{0, amp, f, delay}}}, p, m)
	}
	swap := float64(s.Cycles) / f
	// Foot: on from 0, cancelled from swap on (a whole number of cycles later).
	sin("VF1", "fa", "pl", 2*s.VPeak, 0)
	sin("VF2", "fb", "fa", -2*s.VPeak, swap)
	b.Resistor("RF", "fb", nd(0), z0)
	b.Capacitor("CB", "pl", "0", s.CPlates())
	b.Resistor("RB", "pl", "0", 1e9)
	run := &SwapRun{F: f, sections: s.N}
	for k := 0; k < s.N; k++ {
		l, c := l1, c1
		if (float64(k)+0.5)*dz > s.Deck {
			l, c = l2, c2
		} else {
			run.deckNode = k
		}
		m := fmt.Sprintf("m%d", k)
		b.Resistor(fmt.Sprintf("R%d", k), nd(k), m, 2*math.Pi*f*l/s.Q*dz)
		b.Inductor(fmt.Sprintf("L%d", k), m, nd(k+1), l*dz)
		b.Capacitor(fmt.Sprintf("C%d", k), nd(k+1), "0", c*dz)
	}
	sin("VT", "ta", "0", 2*s.VPeak, swap)
	b.Resistor("RT", "ta", nd(s.N), z0)
	ck, err := b.Build()
	if err != nil {
		return nil, err
	}
	step := 1 / f / 400
	w, err := analysis.Tran(ck, analysis.TranSpec{Step: step, Stop: 2 * swap, MaxStep: step}, analysis.TranOptions{})
	if err != nil {
		return nil, err
	}
	return run, run.fill(w)
}

func (r *SwapRun) fill(w *output.Waveforms) error {
	var bad error
	v := func(n string) []float64 {
		x, ok := w.NodeVoltage(n)
		if !ok && bad == nil {
			bad = fmt.Errorf("no voltage at %s", n)
		}
		return x
	}
	i := func(n string) []float64 {
		x, ok := w.ElementCurrent(n)
		if !ok && bad == nil {
			bad = fmt.Errorf("no current in %s", n)
		}
		return x
	}
	n := r.sections
	vk, ik := make([][]float64, n+1), make([][]float64, n)
	vm := make([][]float64, n)
	for k := 0; k <= n; k++ {
		vk[k] = v(fmt.Sprintf("n%d", k))
	}
	for k := 0; k < n; k++ {
		ik[k], vm[k] = i(fmt.Sprintf("L%d", k)), v(fmt.Sprintf("m%d", k))
	}
	pl, iF, iT := v("pl"), i("RF"), i("RT")
	if bad != nil {
		return bad
	}
	r.T = w.Time
	d := r.deckNode
	for j := range r.T {
		r.Flow = append(r.Flow, (vk[d][j]+vk[d+1][j])/2*ik[d][j])
		r.Foot = append(r.Foot, (vk[0][j]-pl[j])*iF[j])
		r.Top = append(r.Top, vk[n][j]*iT[j])
		loss := 0.0
		for k := 0; k < n; k++ {
			loss += (vk[k][j] - vm[k][j]) * ik[k][j]
			r.VMax = math.Max(r.VMax, math.Abs(vk[k][j]))
		}
		r.Loss = append(r.Loss, loss)
	}
	return nil
}

// Mean averages x over cycle c (0-based), by trapezoids.
func (r *SwapRun) Mean(x []float64, c int) float64 {
	t0, t1 := float64(c)/r.F, float64(c+1)/r.F
	sum, span := 0.0, 0.0
	for j := 1; j < len(r.T); j++ {
		if r.T[j-1] >= t0-1e-12 && r.T[j] <= t1+1e-12 {
			h := r.T[j] - r.T[j-1]
			sum += h * (x[j] + x[j-1]) / 2
			span += h
		}
	}
	return sum / span
}

// Range returns the least and greatest of x over cycle c.
func (r *SwapRun) Range(x []float64, c int) (lo, hi float64) {
	lo, hi = math.Inf(1), math.Inf(-1)
	for j, t := range r.T {
		if t >= float64(c)/r.F && t <= float64(c+1)/r.F {
			lo, hi = math.Min(lo, x[j]), math.Max(hi, x[j])
		}
	}
	return lo, hi
}

func writeTeslaSwap(out io.Writer) error {
	s := DefaultSwapColumn()
	r, err := s.Run()
	if err != nil {
		return err
	}
	_, _, z0, _ := s.Line()
	up := s.above()
	fmt.Fprintf(out, "Tesla column with the primary and the load interchangeable, cabin shielded\n")
	fmt.Fprintf(out, "  deck at %.3g m; sleeve radius %.3g m; %.0f turns/m below the deck, %.0f above, so Z0 = %.4g kΩ all along\n", s.Deck, s.Sleeve, s.Turns/s.Len, up.Turns/s.Len, z0/1e3)
	fmt.Fprintf(out, "  quarter wave at %.4g kHz; field at the winding inside the sleeve %.3g MV/m at 1 MV\n", r.F/1e3, s.VPeak/(s.A*math.Log(s.Sleeve/s.A))/1e6)
	for _, c := range []struct {
		name string
		k    int
	}{{"load at the top, primary at the bottom", s.Cycles - 1}, {"load at the bottom, primary at the top", 2*s.Cycles - 1}} {
		lo, hi := r.Range(r.Flow, c.k)
		foot, top, loss := r.Mean(r.Foot, c.k), r.Mean(r.Top, c.k), r.Mean(r.Loss, c.k)
		fmt.Fprintf(out, "\n%s (cycle %d)\n", c.name, c.k+1)
		fmt.Fprintf(out, "  E×B flow upward at the deck %.4g to %.4g MW, mean %.4g MW\n", lo/1e6, hi/1e6, r.Mean(r.Flow, c.k)/1e6)
		fmt.Fprintf(out, "  converter power into the column: bottom %+.4g MW, top %+.4g MW; winding loss %.4g MW; residual %.2g of the input\n",
			foot/1e6, top/1e6, loss/1e6, (foot+top-loss)/math.Max(foot, top))
	}
	fmt.Fprintf(out, "\nhighest voltage on the column through the change-over %.4g kV\n", r.VMax/1e3)
	return nil
}

func writeTeslaSwapJSON(out io.Writer) error {
	r, err := DefaultSwapColumn().Run()
	if err != nil {
		return err
	}
	cyc := make([]float64, len(r.T))
	for j := range cyc {
		cyc[j] = r.T[j] * r.F
	}
	return json.NewEncoder(out).Encode(map[string]any{"cycles": cyc, "flow": r.Flow})
}
