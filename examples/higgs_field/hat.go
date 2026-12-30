// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/device"
	"github.com/fdamador/kronspice/output"
)

// The hat as a delta of three identical branches.
//
// Round a closed delta the three branch voltages sum to zero (KVL), so with
// no flux trapped in the loop the branch fluxes φ_k = ∫v_k dt do too. Three
// numbers with zero sum are the projections of one plane vector on axes
// 120° apart,
//
//	φ_k = Φ·cos(θ − 2πk/3),   Σφ_k² = (3/2)Φ²,   Σφ_k⁴ = (9/8)Φ⁴.
//
// Neither sum depends on θ. Three branches C ∥ (i = −aφ + bφ³) therefore
// store exactly the short's potential V = −½μ²Φ² + ¼λΦ⁴, times 3C/2, with
//
//	μ² = a/C,  λ = 3b/(4C),  v² = 4a/(3b),  ω_h² = 2μ² = 2a/C.

// Branch elements: the saturable reactor i = aφ + bφ³ is the same in the bowl
// and in the hat. The hat adds a negative inductance −1/(2a) beside it, which
// changes one sign: +a becomes −a. The negative inductance is an ordinary
// inductor 1/(2a) fed a copy of the branch voltage by an E source, its
// current returned with the opposite sign by an F source: an idealized
// active element, booked as model-supplied. JunctionDelta does the same job
// with a passive part.

// Hat is the circuit in the scale 1 GeV ↔ 1 kHz (rate) and 1 GeV ↔ 1 µWb
// (field strength).
type Hat struct {
	C, A, B float64 // branch capacitance [F]; i = ∓Aφ + Bφ³
	V       float64 // valley radius [Wb]
	Wh      float64 // small ringing across the valley [rad/s]
	Points  int     // reactor curve samples per side (0: 1200)
}

// NewHat fits the branch to a Higgs mass and field strength in GeV.
func NewHat(mh, v float64) Hat {
	h := Hat{C: 10e-9, V: v * 1e-6, Wh: 2 * math.Pi * mh * 1e3}
	h.A = h.Wh * h.Wh * h.C / 2
	h.B = 4 * h.A / (3 * h.V * h.V)
	return h
}

// U is the potential of the delta at field (x, y) [J]; sign +1 bowl, −1 hat.
func (h Hat) U(x, y, sign float64) float64 {
	r2 := x*x + y*y
	return sign*0.75*h.A*r2 + 9.0/32*h.B*r2*r2
}

func axis(k int) (c, s float64) {
	return math.Cos(2 * math.Pi * float64(k) / 3), math.Sin(2 * math.Pi * float64(k) / 3)
}

// Start is a field and its rate of change.
type Start struct{ X, Y, VX, VY float64 }

// reactor samples i = aφ + bφ³ for the smooth flux law, on ±span.
func (h Hat) reactor(span float64) []float64 {
	n := h.Points
	if n == 0 {
		n = 1200
	}
	var c []float64
	for i := -n; i <= n; i++ {
		p := span * float64(i) / float64(n)
		c = append(c, h.A*p+h.B*p*p*p, p)
	}
	return c
}

var corners = [4]string{"a", "b", "0", "a"} // the delta, corner c grounded

// Build makes the delta. r is a loss resistor across each branch (0: none).
func (h Hat) Build(hat bool, r float64, s Start) (*circuit.Circuit, error) {
	b := circuit.NewBuilder("Higgs potential as a delta of three branches")
	curve := h.reactor(2.5 * h.V)
	for k := 0; k < 3; k++ {
		c, sn := axis(k)
		phi, v := c*s.X+sn*s.Y, c*s.VX+sn*s.VY
		p, n, id := corners[k], corners[k+1], fmt.Sprint(k)
		b.CapacitorIC("C"+id, p, n, h.C, v)
		b.Add(circuit.Element{Name: "L" + id, Kind: circuit.NonlinearInductor, Curve: curve, Smooth: true,
			IC: h.A*phi + h.B*phi*phi*phi, HasIC: true}, p, n)
		if r > 0 {
			b.Resistor("R"+id, p, n, r)
		}
		// Flux meter in both circuits; the hat returns its current negated.
		b.VCVS("E"+id, "x"+id, "0", p, n, 1)
		b.InductorIC("LN"+id, "x"+id, "y"+id, 1/(2*h.A), 2*h.A*phi)
		b.VoltageSource("VN"+id, "y"+id, "0", 0)
		if hat {
			b.CCCS("F"+id, p, n, "VN"+id, -1)
		}
	}
	return b.BuildTransient()
}

// Trace is a run seen as the field's path.
type Trace struct {
	T, X, Y []float64
	W       *output.Waveforms
}

func (h Hat) Run(hat bool, r float64, s Start, stop, step float64) (*Trace, error) {
	c, err := h.Build(hat, r, s)
	if err != nil {
		return nil, err
	}
	w, err := analysis.Tran(c, analysis.TranSpec{Step: step, Stop: stop, MaxStep: step, UIC: true}, tight())
	if err != nil {
		return nil, err
	}
	t := &Trace{T: w.Time, W: w}
	i0, _ := w.ElementCurrent("LN0")
	i1, _ := w.ElementCurrent("LN1")
	i2, _ := w.ElementCurrent("LN2")
	for j := range w.Time {
		x, y := clarke(i0[j]/(2*h.A), i1[j]/(2*h.A), i2[j]/(2*h.A))
		t.X, t.Y = append(t.X, x), append(t.Y, y)
	}
	return t, nil
}

func tight() analysis.TranOptions {
	return analysis.TranOptions{Options: analysis.Options{RelTol: 1e-9, AbsTol: 1e-14, VnTol: 1e-12, ITL4: 60}, Method: device.Trapezoidal, TrTol: 1e6}
}

// clarke turns three branch values into the plane vector they project.
func clarke(p0, p1, p2 float64) (x, y float64) {
	return (2*p0 - p1 - p2) / 3, (p1 - p2) / math.Sqrt(3)
}

// Tone is the frequency of y about its mean from upward crossings,
// interpolated, over all whole periods in the record.
func Tone(t, y []float64, mid float64) float64 {
	var first, last float64
	n := 0
	for i := 1; i < len(y); i++ {
		if y[i-1] < mid && y[i] >= mid {
			tc := t[i-1] + (mid-y[i-1])/(y[i]-y[i-1])*(t[i]-t[i-1])
			if n == 0 {
				first = tc
			}
			last = tc
			n++
		}
	}
	if n < 2 {
		return math.NaN()
	}
	return float64(n-1) / (last - first)
}

// ExactRing is the frequency [Hz] of a radial swing released at Φ = v(1 + e),
// by quadrature of the one-dimensional motion between its turning points
// (u = (Φ/v)²: the released point and its partner satisfy u1 + u2 = 2).
func (h Hat) ExactRing(e float64) float64 {
	u1 := (1 + e) * (1 + e)
	hi, lo := math.Sqrt(u1), math.Sqrt(2-u1)
	mid, amp := (hi+lo)/2, (hi-lo)/2
	// ẋ² = (ω_h²/4)(hi² − x²)(x² − lo²) with x = Φ/v.
	const n = 4000
	sum := 0.0
	for i := 0; i < n; i++ {
		x := mid + amp*math.Cos(math.Pi*(float64(i)+0.5)/n)
		sum += 1 / math.Sqrt((hi+x)*(x+lo))
	}
	period := 2 * sum * math.Pi / n * 2 / h.Wh
	return 1 / period
}

// --- the same hat from passive parts -------------------------------------

// Junction is a delta whose negative inductance is a Josephson junction
// resting half a flux quantum round its cycle (phase π), where its current
// is −I_c·sin(2πφ/Φ0): each branch is C ∥ L ∥ J. Its potential
//
//	U = Σ_k [φ_k²/2L + E_J·cos(2πφ_k/Φ0)]
//
// is a hat when β = 2πL·I_c/Φ0 > 1 and round up to the sixth power of the
// field, where the three axes first show.
type Junction struct{ C, L, Ic float64 }

func (j Junction) Beta() float64 { return 2 * math.Pi * j.L * j.Ic / device.FluxQuantum }

func (j Junction) U(x, y float64) float64 {
	k0 := 2 * math.Pi / device.FluxQuantum
	u := 0.0
	for k := 0; k < 3; k++ {
		c, s := axis(k)
		p := c*x + s*y
		u += p*p/(2*j.L) + j.Ic/k0*(math.Cos(k0*p)-1)
	}
	return u
}

// Valley finds the lowest radius along direction th.
func (j Junction) Valley(th float64) (r, u float64) {
	c, s := math.Cos(th), math.Sin(th)
	lo, hi := 0.02*device.FluxQuantum, 0.6*device.FluxQuantum
	g := (math.Sqrt(5) - 1) / 2
	for i := 0; i < 120; i++ {
		a, b := hi-g*(hi-lo), lo+g*(hi-lo)
		if j.U(a*c, a*s) < j.U(b*c, b*s) {
			hi = b
		} else {
			lo = a
		}
	}
	r = (lo + hi) / 2
	return r, j.U(r*c, r*s)
}

// Tones are the two small-swing frequencies [Hz] at the valley point (r, th):
// across and along, from the second derivatives of U over the mass 3C/2.
func (j Junction) Tones(r, th float64) (across, along float64) {
	k0 := 2 * math.Pi / device.FluxQuantum
	var rr, tt float64
	for k := 0; k < 3; k++ {
		a := th - 2*math.Pi*float64(k)/3
		u2 := 1/j.L - j.Ic*k0*math.Cos(k0*r*math.Cos(a))
		rr += u2 * math.Cos(a) * math.Cos(a)
		tt += u2 * math.Sin(a) * math.Sin(a)
	}
	f := func(k float64) float64 { return math.Sqrt(math.Max(k, 0)/(1.5*j.C)) / (2 * math.Pi) }
	return f(rr), f(tt)
}

func (j Junction) Build(r float64, s Start) (*circuit.Circuit, error) {
	b := circuit.NewBuilder("Hat from three pi-biased Josephson branches")
	b.Model("jpi", "jj", map[string]float64{"icrit": j.Ic})
	for k := 0; k < 3; k++ {
		c, sn := axis(k)
		phi, v := c*s.X+sn*s.Y, c*s.VX+sn*s.VY
		p, n, id := corners[k], corners[k+1], fmt.Sprint(k)
		b.CapacitorIC("C"+id, p, n, j.C, v)
		b.InductorIC("L"+id, p, n, j.L, phi/j.L)
		b.JosephsonIC("J"+id, p, n, "jpi", math.Pi+2*math.Pi*phi/device.FluxQuantum)
		if r > 0 {
			b.Resistor("R"+id, p, n, r)
		}
	}
	return b.BuildTransient()
}

func (j Junction) Run(r float64, s Start, stop, step float64) (*Trace, error) {
	c, err := j.Build(r, s)
	if err != nil {
		return nil, err
	}
	o := tight()
	o.AbsTol, o.VnTol = 1e-18, 1e-16
	w, err := analysis.Tran(c, analysis.TranSpec{Step: step, Stop: stop, MaxStep: step, UIC: true}, o)
	if err != nil {
		return nil, err
	}
	t := &Trace{T: w.Time, W: w}
	i0, _ := w.ElementCurrent("L0")
	i1, _ := w.ElementCurrent("L1")
	i2, _ := w.ElementCurrent("L2")
	for n := range w.Time {
		x, y := clarke(i0[n]*j.L, i1[n]*j.L, i2[n]*j.L)
		t.X, t.Y = append(t.X, x), append(t.Y, y)
	}
	return t, nil
}
