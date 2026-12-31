// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/output"
)

const (
	mains = 50.0 // Hz: the source, the gap's firing rate and the tank, as drawn
	mu0   = 4e-7 * math.Pi
	bSat  = 0.45 // T, manganese-zinc power ferrite at 25 °C (declared)
)

// Design is the drawing with a value for every part. Printed on the drawing:
// source 1–3 kV, C1 0.1 µF, C2 20 µF 1000 V, tank at 50 Hz, gap firing at
// 50 Hz, five cores, rods 10 m apart. Everything else is declared here.
type Design struct {
	VS     float64 // source, V rms (0: pulser off)
	RS     float64 // source winding resistance, Ω
	ISC    float64 // source short-circuit current, A rms (sets its leakage)
	LB, RB float64 // fluorescent-lamp ballast choke
	C1     float64
	Fire   float64 // when in each cycle the gap fires, s
	Burn   float64 // how long it stays conducting: past the end of the follow current, s
	U0     float64 // arc voltage once burning, V
	LP, RP float64 // primary loop: stray inductance and resistance

	Cores  int     // TVS cores in the stack
	Ae, Le float64 // one core's area and magnetic path
	NP, NS float64 // turns, as drawn 1 and 3

	LW       float64 // heavy wire over the ground, both sides, H
	RodR     float64 // one rod's resistance, less the mutual term, Ω
	VG       float64 // 50 Hz EMF already present between the rods, V rms
	VGPhase  float64 // degrees
	OneWay   bool    // not in the drawing: a diode in the heavy wire
	C2       float64
	TankHz   float64 // tank resonance, 0 for the drawing's 50 Hz
	RSec     float64 // resistance of added secondary turns, Ω
	Ratio    float64 // power transformer turns ratio
	K        float64 // its coupling
	RFe      float64 // iron loss seen from the tank side, Ω
	RW1, RW2 float64 // its winding resistances
	RL       float64
}

// Rod is the resistance one of two equal rods adds to the loop: Dwight's
// driven rod, ρ/2πl·(ln(8l/d) − 1), less the mutual term ρ/2πs of the other
// rod carrying the opposite current at distance s.
func Rod(rho, l, d, s float64) float64 {
	return rho/(2*math.Pi*l)*(math.Log(8*l/d)-1) - rho/(2*math.Pi*s)
}

// Drawn is the drawing at a source of vs volts rms.
func Drawn(vs float64) Design {
	return Design{VS: vs, RS: 100, ISC: 1, LB: 1.2, RB: 40, C1: 0.1e-6, Fire: 6e-3, Burn: 10e-3, U0: 60,
		LP: 1e-6, RP: 0.05, Cores: 5, Ae: 2e-4, Le: 0.2, NP: 1, NS: 3,
		LW: 15e-6, RodR: Rod(100, 1.5, 0.016, 10),
		C2: 20e-6, Ratio: 220.0 / 60, K: 0.987, RFe: 800, RW1: 0.5, RW2: 0.03, RL: 3.6}
}

// Peak is the source's peak voltage.
func (d Design) Peak() float64 { return d.VS * math.Sqrt2 }

// L2 is the transformer inductance that tunes the tank, to 50 Hz as drawn.
func (d Design) L2() float64 {
	f := d.TankHz
	if f == 0 {
		f = mains
	}
	return 1 / (sq(2*math.Pi*f) * d.C2)
}

// LS is the source's leakage inductance, from its short-circuit current.
func (d Design) LS() float64 {
	return math.Sqrt(math.Max(0, sq(d.VS/d.ISC)-sq(d.RS))) / (2 * math.Pi * mains)
}

// EMFBound is the largest 50 Hz amplitude the stack can put in the heavy
// wire, NS·ω·(4/π)·Bsat·A: the flux stays between ±Bsat·A, and a square wave
// has the largest fundamental of any wave between two limits.
func (d Design) EMFBound() float64 {
	return d.NS * 2 * math.Pi * mains * 4 / math.Pi * bSat * d.Ae * float64(d.Cores)
}

// Circuit builds the drawing. The two sides touch only through the cores.
func (d Design) Circuit() (*circuit.Circuit, error) {
	b := circuit.NewBuilder("Kapanadze drawing: gap pulser, core stack, 50 Hz tank between two earth rods")
	b.Model("DHV", "D", map[string]float64{"is": 1e-9, "n": 5, "rs": 2})
	if d.VS > 0 {
		b.VoltageWave("VS", "a", "s", sine(d.VS, 0))
		b.Resistor("RS", "s", "s1", d.RS)
		b.Diode("D1", "a", "0", "DHV")
		b.Inductor("LB", "h", "h1", d.LB+d.LS())
		b.Resistor("RB", "h1", "s1", d.RB)
		// The gap: closed over 20 ns by the 50 Hz firing the drawing
		// prescribes, then an arc of nearly constant voltage.
		b.VoltageWave("VF", "f", "0", circuit.Waveform{Kind: circuit.WavePulse, Args: []float64{0, 1, d.Fire, 2e-8, 1e-4, d.Burn, 1 / mains}})
		b.Model("GAP", "SW", map[string]float64{"ron": 0.02, "roff": 1e10, "vt": 0.5, "vh": -0.4})
		b.VSwitch("SGAP", "h", "q", "f", "0", "GAP")
		b.NonlinearCC("BARC", "q", "0", []float64{-1e4, -d.U0 - 10, -0.5, -d.U0, 0.5, d.U0, 1e4, d.U0 + 10})
		b.Capacitor("C1", "h", "p", d.C1)
		b.Inductor("LP", "p", "p1", d.LP)
		b.Resistor("RP", "p1", "p2", d.RP)
		b.Core("UT", []string{"p2", "0", "w0", "w1"}, map[string]float64{
			"ms": bSat / mu0, "a": 60, "k": 15, "c": 0.2, "area": d.Ae * float64(d.Cores), "len": d.Le, "n1": d.NP, "n2": d.NS})
	} else { // the idle stack is a few µH in a loop of tens of ohms
		b.Resistor("RT", "w0", "w1", 1e-3)
	}
	if d.VG > 0 {
		b.VoltageWave("VG", "g", "0", sine(d.VG, d.VGPhase))
		b.Resistor("RE1", "g", "w0", d.RodR)
	} else {
		b.Resistor("RE1", "0", "w0", d.RodR)
	}
	if d.RSec > 0 {
		b.Inductor("LW", "w1", "w3", d.LW)
		b.Resistor("RSEC", "w3", "w2", d.RSec)
	} else {
		b.Inductor("LW", "w1", "w2", d.LW)
	}
	t := "w2"
	if d.OneWay {
		b.Model("DW", "D", map[string]float64{"is": 1e-9, "n": 5, "rs": 0.05, "cjo": 1e-9})
		b.Diode("D2", "w2", "t", "DW")
		t = "t"
	}
	b.Capacitor("C2", t, "e", d.C2)
	b.Resistor("RFE", t, "e", d.RFe)
	b.Resistor("RW1", t, "t1", d.RW1)
	b.Inductor("L2A", "t1", "e", d.L2())
	b.Inductor("L2B", "o1", "0", d.L2()/sq(d.Ratio))
	b.Mutual("K2", "L2A", "L2B", d.K)
	b.Resistor("RW2", "o1", "o", d.RW2)
	b.Resistor("RL", "o", "0", d.RL)
	b.Resistor("RE2", "e", "0", d.RodR)
	return b.BuildTransient()
}

func sine(rms, deg float64) circuit.Waveform {
	return circuit.Waveform{Kind: circuit.WaveSin, Args: []float64{0, rms * math.Sqrt2, mains, 0, 0, deg}}
}

// Run is a transient and its books over the last whole cycles.
type Run struct {
	D        Design
	W        *output.Waveforms
	From, To float64
}

// Simulate runs the drawing for the given cycles and measures the last ones.
func (d Design) Simulate(ctx context.Context, cycles, last int, maxStep float64) (*Run, error) {
	return d.simulate(ctx, cycles, last, 0, maxStep, 1e-4, 1e-9, 1e-6)
}

func (d Design) simulate(ctx context.Context, cycles, last int, start, maxStep, rel, abs, vn float64) (*Run, error) {
	c, err := d.Circuit()
	if err != nil {
		return nil, err
	}
	T := 1 / mains
	w, err := analysis.Tran(c, analysis.TranSpec{Start: start, Step: maxStep, Stop: float64(cycles) * T, MaxStep: maxStep, UIC: true},
		analysis.TranOptions{Options: analysis.Options{Context: ctx, RelTol: rel, AbsTol: abs, VnTol: vn},
			ChgTol: 1e-10, MinStep: 1e-16, MaxSteps: 20_000_000})
	if err != nil {
		return nil, err
	}
	return &Run{d, w, float64(cycles-last) * T, float64(cycles) * T}, nil
}

func sq(x float64) float64 { return x * x }

// integral is ∫y dt over the measured window (trapezoidal, solver points).
func (r *Run) integral(y []float64) float64 {
	s, t := 0.0, r.W.Time
	for k := 1; k < len(t); k++ {
		a, b := math.Max(t[k-1], r.From), math.Min(t[k], r.To)
		if b <= a {
			continue
		}
		at := func(x float64) float64 { return y[k-1] + (y[k]-y[k-1])*(x-t[k-1])/(t[k]-t[k-1]) }
		s += 0.5 * (at(a) + at(b)) * (b - a)
	}
	return s
}

// Power is the mean power the named elements absorb over the window.
func (r *Run) Power(names ...string) float64 {
	p := 0.0
	for _, n := range names {
		for i, e := range r.W.ElementNames {
			if e == n {
				p += r.integral(r.W.P[i])
			}
		}
	}
	return p / (r.To - r.From)
}

// stored is the change of stored energy over the window.
func (r *Run) stored() float64 {
	e := r.W.Ledger.StoredEnergy
	return output.Interp(r.W.Time, e, r.To) - output.Interp(r.W.Time, e, r.From)
}

// Residual is |inflow − heat − change of stored energy| over inflow in the window.
func (r *Run) Residual() float64 {
	l := r.W.Ledger
	in := r.integral(l.Inflow) - r.integral(l.Outflow)
	return math.Abs(in-r.integral(l.Dissipation)-r.stored()) / math.Abs(in)
}

func (r *Run) diff(a, b string) []float64 {
	x, _ := r.W.NodeVoltage(a)
	y, _ := r.W.NodeVoltage(b)
	v := make([]float64, len(x))
	for i := range v {
		v[i] = x[i] - y[i]
	}
	return v
}

// tank is the voltage across C2.
func (r *Run) tank() []float64 {
	if r.D.OneWay {
		return r.diff("t", "e")
	}
	return r.diff("w2", "e")
}

func (r *Run) amps(n string) []float64 {
	x, _ := r.W.ElementCurrent(n)
	return x
}

// Fundamental is the 50 Hz amplitude of y in the window.
func (r *Run) Fundamental(y []float64) float64 {
	c, s := make([]float64, len(y)), make([]float64, len(y))
	for i, t := range r.W.Time {
		c[i], s[i] = y[i]*math.Cos(2*math.Pi*mains*t), y[i]*math.Sin(2*math.Pi*mains*t)
	}
	return 2 / (r.To - r.From) * math.Hypot(r.integral(c), r.integral(s))
}

// Peak is the largest |y| in the window.
func (r *Run) Peak(y []float64) float64 {
	m := 0.0
	for i, t := range r.W.Time {
		if t >= r.From && t <= r.To {
			m = math.Max(m, math.Abs(y[i]))
		}
	}
	return m
}

// Charge is C1's voltage just before each firing in the window, averaged.
func (r *Run) Charge() float64 {
	v, s, n := r.diff("h", "p"), 0.0, 0
	for t := r.D.Fire; t < r.To; t += 1 / mains {
		if t > r.From {
			s, n = s+output.Interp(r.W.Time, v, t-1e-6), n+1
		}
	}
	return s / float64(n)
}

// Bank is the power C1 hands over at one shot a cycle, ½·C1·V²·50 Hz: the
// most any circuit behind the gap could receive.
func (r *Run) Bank() float64 { return 0.5 * r.D.C1 * sq(r.Charge()) * mains }

// EMF50 is the 50 Hz amplitude the pulser puts in the heavy wire, read from
// the load voltage through the linear tank side.
func (r *Run) EMF50() (float64, error) {
	p, _, _, err := r.D.Linear(1)
	if err != nil {
		return 0, err
	}
	return r.Fundamental(r.diff("o", "0")) / math.Sqrt(p*r.D.RL), nil
}

// BestLoad is the load that takes the most 50 Hz power from the heavy wire.
func (d Design) BestLoad() (float64, error) {
	lo, hi := math.Log(0.01), math.Log(1e4)
	f := func(x float64) (float64, error) {
		d.RL = math.Exp(x)
		p, _, _, err := d.Linear(1)
		return p, err
	}
	for hi-lo > 1e-5 {
		a, b := lo+(hi-lo)*0.382, lo+(hi-lo)*0.618
		pa, err := f(a)
		if err != nil {
			return 0, err
		}
		pb, err := f(b)
		if err != nil {
			return 0, err
		}
		if pa > pb {
			hi = b
		} else {
			lo = a
		}
	}
	return math.Exp((lo + hi) / 2), nil
}

// GroundCircuit is the tank side with vg volts rms at 50 Hz between the rods
// and the pulser off; phasors come out in volts rms.
func (d Design) GroundCircuit(vg float64) (*circuit.Circuit, error) {
	d.VS, d.VG = 0, vg
	c, err := d.Circuit()
	if err != nil {
		return nil, err
	}
	for i := range c.Elements {
		if c.Elements[i].Name == "VG" {
			c.Elements[i].ACMag = vg
		}
	}
	return c, nil
}

// Linear solves GroundCircuit at 50 Hz: load power, power taken from the
// ground voltage, and the loop current, A rms.
func (d Design) Linear(vg float64) (load, taken, loop float64, err error) {
	c, err := d.GroundCircuit(vg)
	if err != nil {
		return 0, 0, 0, err
	}
	r, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 1, FStart: mains, FStop: mains}, analysis.Options{})
	if err != nil {
		return 0, 0, 0, err
	}
	o, _ := r.NodeVoltage("o")
	g, _ := r.NodeVoltage("g")
	w, _ := r.NodeVoltage("w0")
	i := (g[0] - w[0]) / complex(d.RodR, 0)
	return sq(abs(o[0])) / d.RL, real(g[0])*real(i) + imag(g[0])*imag(i), abs(i), nil
}

func abs(z complex128) float64 { return math.Hypot(real(z), imag(z)) }
