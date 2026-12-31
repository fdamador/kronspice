// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"sort"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

// PulseVolts is the amplitude of the one-sign pulses [V]. The network is
// linear, so every voltage scales with it and every energy with its square.
const PulseVolts = 50e3

// Pulse is one experiment: `Count` pulses of width `Width` at period
// `Period`, with edges `Edge`.
type Pulse struct {
	Name                      string
	Width, Period, Edge, Stop float64
	Count                     int
	Samples                   int       // time steps
	Frames                    int       // instants at which the fields are evaluated
	PWL                       []float64 // t, v pairs of an arbitrary waveform, used instead of the pulses
}

// Trace is the coil through one pulse.
type Trace struct {
	Pulse
	Wave            *Wave
	T, Vs, VEnd, I0 []float64
	St              []State
	RMag, REl, RTot []float64
	ESurf           float64 // largest surface field of any turn [V/m]
	VTurn           float64 // largest voltage between neighbouring turns [V]
}

// args is the pulse train as a PWL waveform.
func (p Pulse) args() []float64 {
	if p.PWL != nil {
		return p.PWL
	}
	a := []float64{0, 0}
	for k := 0; k < max(1, p.Count); k++ {
		t := float64(k) * p.Period
		if k > 0 {
			a = append(a, t, 0)
		}
		a = append(a, t+p.Edge, PulseVolts, t+p.Width, PulseVolts, t+p.Width+p.Edge, 0)
	}
	return a
}

func pwl(a []float64, t float64) float64 {
	k := 2 * sort.Search(len(a)/2, func(i int) bool { return a[2*i] >= t })
	if k == 0 {
		return a[1]
	}
	if k >= len(a) {
		return a[len(a)-1]
	}
	return a[k-1] + (a[k+1]-a[k-1])*(t-a[k-2])/(a[k]-a[k-2])
}

// Wave is a transient of the network: turn voltages by position and branch
// currents along the wire.
type Wave struct {
	T, Vs                          []float64
	V, I                           [][]float64
	EIn, EOut, EHeat, ES, Mismatch float64 // source energy out and back, heat, stored at the end [J]
}

// Spice runs the pulse in kronspice.
func (c *Coil) Spice(p Pulse) (*Wave, error) {
	src := circuit.Element{Kind: circuit.VoltageSource, Wave: circuit.Waveform{Kind: circuit.WavePWL, Args: p.args()}}
	ckt, err := c.Circuit(src, c.Ohms(1/(2*p.Width)))
	if err != nil {
		return nil, err
	}
	step := p.Stop / float64(p.Samples)
	w, err := analysis.Tran(ckt, analysis.TranSpec{Step: step, Stop: p.Stop, MaxStep: step},
		analysis.TranOptions{Options: analysis.Options{AbsTol: 1e-4, VnTol: 1e-1}, ChgTol: 1e-10})
	if err != nil {
		return nil, err
	}
	l := w.Ledger
	out := &Wave{T: w.Time, V: make([][]float64, c.N()), I: make([][]float64, c.Branches()),
		EIn: l.EnergyIn, EOut: l.EnergyOut, EHeat: l.EnergyDissipated, ES: l.StoredEnd - l.StoredStart, Mismatch: l.IntegrationMismatch}
	for t, pos := range c.Pos {
		out.V[pos], _ = w.NodeVoltage(fmt.Sprintf("n%d", t+1))
	}
	for k := range out.I {
		var ok bool
		if out.I[k], ok = w.ElementCurrent(fmt.Sprintf("L%d", k)); !ok {
			return nil, fmt.Errorf("current of L%d missing", k)
		}
	}
	out.Vs, _ = w.NodeVoltage("s")
	return out, nil
}

// Linear runs the same network with the trapezoidal rule at a fixed step.
// The network is linear, so its matrix is factored once; kronspice, which
// factors at every step, is the twin (TestPulse). With branch currents i
// and turn charges q,
//
//	L di/dt = e + Dᵀ·P·q − R·i,   dq/dt = −D·i.
func (c *Coil) Linear(p Pulse) *Wave {
	n, nb := c.N(), c.Branches()
	h := p.Stop / float64(p.Samples)
	r := c.branchOhms(c.Ohms(1 / (2 * p.Width)))
	r[0] += SourceOhms
	if c.Load > 0 {
		r[n] += c.Load
	}
	// Pw is the potential matrix along the wire; branch b sees V(b−1) − V(b).
	pt := func(a, b int) float64 {
		if a < 0 || b < 0 || a >= n || b >= n {
			return 0
		}
		return c.P[c.Pos[a]][c.Pos[b]]
	}
	L := c.branchL()
	A, X := square(nb), square(nb)
	for a := range A {
		for b := range A {
			k := pt(a-1, b-1) - pt(a-1, b) - pt(a, b-1) + pt(a, b)
			A[a][b] = L[a][b] + h*h/4*k
			X[a][b] = k
		}
		A[a][a] += h / 2 * r[a]
	}
	inv := invert(A)
	i, q, v := make([]float64, nb), make([]float64, n), make([]float64, n) // along the wire
	w := &Wave{V: make([][]float64, n), I: make([][]float64, nb)}
	args := p.args()
	rec := func(t, e float64) {
		w.T, w.Vs = append(w.T, t), append(w.Vs, e)
		for k, pos := range c.Pos {
			w.V[pos] = append(w.V[pos], v[k])
		}
		for k := range i {
			w.I[k] = append(w.I[k], i[k])
		}
	}
	e0 := pwl(args, 0)
	rec(0, e0)
	rhs := make([]float64, nb)
	for s := 1; s <= p.Samples; s++ {
		t := float64(s) * h
		e1 := pwl(args, t)
		// L·Δi = h·(ē + Dᵀv − R·i) − (h²/4)·K·(2i + Δi) − (h/2)·R·Δi
		for a := range rhs {
			va, vb := 0.0, 0.0
			if a > 0 {
				va = v[a-1]
			}
			if a < n {
				vb = v[a]
			}
			rhs[a] = h*(va-vb-r[a]*i[a]) - h*h/2*dot(X[a], i)
		}
		rhs[0] += h * (e0 + e1) / 2
		in := i[0]
		for a := range i {
			d := dot(inv[a], rhs)
			w.EHeat += h * r[a] * sq(i[a]+d/2)
			rec := i[a] + d/2
			if a < n {
				q[a] += h * rec
			}
			if a > 0 {
				q[a-1] -= h * rec
			}
			i[a] += d
		}
		for a := range v {
			v[a] = 0
			for b := range q {
				v[a] += pt(a, b) * q[b]
			}
		}
		if x := h * (e0 + e1) / 2 * (in + i[0]) / 2; x > 0 {
			w.EIn += x
		} else {
			w.EOut -= x
		}
		e0 = e1
		rec(t, e0)
	}
	w.ES = dot(q, v) / 2
	for a := range i {
		w.ES += i[a] * dot(L[a], i) / 2
	}
	w.Mismatch = w.EIn - w.EOut - w.EHeat - w.ES
	return w
}

// Run simulates the pulse and evaluates its fields.
func (b *Bench) Run(p Pulse) *Trace { return b.Evaluate(p, b.C.Linear(p)) }

// Evaluate computes the fields at Frames+1 equally spaced times.
func (b *Bench) Evaluate(p Pulse, w *Wave) *Trace {
	c := b.C
	step := p.Stop / float64(p.Frames)
	tr := &Trace{Pulse: p, Wave: w}
	n, nb := c.N(), c.Branches()
	v, cur, vs := w.V, w.I, w.Vs
	at := func(y []float64, t float64) float64 { // linear interpolation
		lo, hi := 0, len(w.T)-1
		for hi-lo > 1 {
			if m := (lo + hi) / 2; w.T[m] <= t {
				lo = m
			} else {
				hi = m
			}
		}
		if w.T[hi] == w.T[lo] {
			return y[lo]
		}
		return y[lo] + (y[hi]-y[lo])*(t-w.T[lo])/(w.T[hi]-w.T[lo])
	}
	snap := func(t float64) (V, J, Q, I []float64) {
		V, Q, I = make([]float64, n), make([]float64, n), make([]float64, nb)
		ci := make([]complex128, nb)
		for i := range V {
			V[i] = at(v[i], t)
		}
		for k := range I {
			I[k] = at(cur[k], t)
			ci[k] = complex(I[k], 0)
		}
		J, _ = parts(c.turnCurrents(ci))
		for i := range Q {
			Q[i] = dot(c.C[i], V)
		}
		return
	}
	for k := range w.T {
		for i := range v {
			q := 0.0
			for j := range v {
				q += c.C[i][j] * v[j][k]
			}
			tr.ESurf = math.Max(tr.ESurf, c.SurfaceField(i, q))
			if i > 0 {
				tr.VTurn = math.Max(tr.VTurn, math.Abs(v[i][k]-v[i-1][k]))
			}
		}
	}
	m := p.Frames + 1
	tr.T, tr.Vs, tr.VEnd, tr.I0 = make([]float64, m), make([]float64, m), make([]float64, m), make([]float64, m)
	tr.RMag, tr.REl, tr.RTot, tr.St = make([]float64, m), make([]float64, m), make([]float64, m), make([]State, m)
	far := c.Pos[n-1]
	parallel(m, func(k int) {
		t := float64(k) * step
		V, J, Q, I := snap(t)
		h := p.Stop / float64(p.Samples)
		t0, t1 := math.Max(0, t-h), math.Min(p.Stop, t+h)
		_, ja, _, _ := snap(t0)
		_, jb, _, _ := snap(t1)
		dJ := make([]float64, n)
		for i := range dJ {
			dJ[i] = (jb[i] - ja[i]) / (t1 - t0)
		}
		dQ := make([]float64, n)
		for t, pos := range c.Pos {
			dQ[pos] = I[t]
			if t+1 < nb {
				dQ[pos] -= I[t+1]
			}
		}
		st := b.S.State(V, J, dJ, Q, dQ, I, c.Ohms(1/(2*p.Width)))
		tr.T[k], tr.Vs[k], tr.VEnd[k], tr.I0[k], tr.St[k] = t, at(vs, t), V[far], I[0], st
		if tot, all := st.Total(); all > 0 {
			tr.RMag[k], tr.REl[k], tr.RTot[k] = b.S.Half(st.Wm, st.Tm), b.S.Half(st.We, st.Te), b.S.Half(tot, all)
		}
	})
	return tr
}

// Residual is the largest imbalance of Poynting's theorem over all shells
// and samples, as a share of the largest flow: the change of the energy
// inside a shell over an interval, plus the flow out, less the supply.
func (tr *Trace) Residual() float64 {
	bad, big := 0.0, 0.0
	for k := 1; k+1 < len(tr.T); k++ {
		a, b, m := tr.St[k-1], tr.St[k+1], tr.St[k]
		dt := tr.T[k+1] - tr.T[k-1]
		for g := range m.Wm {
			dw := (b.Wm[g] + b.We[g] - a.Wm[g] - a.We[g]) / dt
			f := func(s State) float64 { return flow(s, g) - s.Supply[g] }
			bad = math.Max(bad, math.Abs(dw+(f(a)+4*f(m)+f(b))/6)) // Simpson
			big = math.Max(big, math.Abs(flow(m, g)))
		}
	}
	return bad / big
}
