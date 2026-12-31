// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"math"
	"math/cmplx"
	"testing"
)

func near(t *testing.T, what string, got, want, rel float64) {
	t.Helper()
	if math.Abs(got-want) > rel*math.Abs(want) {
		t.Errorf("%s = %.9g, want %.9g within %.1e", what, got, want, rel)
	}
}

func operate(t *testing.T, d Design) (Design, *Stack, *Pair, *State) {
	t.Helper()
	st, p, s, err := d.Operate()
	if err != nil {
		t.Fatal(err)
	}
	return s.D, st, p, s
}

// The compact network that tunes, evolves and controls the machine is the
// same circuit as kronspice's own AC analysis, and that analysis' energy
// ledger closes with nothing beyond the drives' power.
func TestNetTwin(t *testing.T) {
	for _, w := range []HVWinding{ParallelSame, ParallelOpposed, OpposedClosed} {
		d := KVA()
		d.HV = w
		d, st, _, s := operate(t, d)
		x, err := d.solve(st, d.drives())
		if err != nil {
			t.Fatal(err)
		}
		// Milliohm resistances beside reactances of 1e4 Ω, and 37
		// tightly coupled windings: 1e-6 is the arithmetic's own margin.
		near(t, w.String()+": load power", s.Watts(), x.Watts(), 1e-6)
		near(t, w.String()+": half-bridge power", s.PL(), x.PL(), 1e-6)
		near(t, w.String()+": HV coil voltage", s.VTop(), x.VTop(), 1e-6)
		near(t, w.String()+": HV coil current", cmplx.Abs(s.cur("VAMP")), cmplx.Abs(x.cur("VAMP")), 1e-6)
		near(t, w.String()+": ledger inflow", x.Inflow, s.PH()+s.PL(), 1e-6)
		near(t, w.String()+": dissipation", x.Diss, x.Inflow, 1e-7)
		if x.Residual > 1e-9 {
			t.Errorf("%v: ledger residual %g", w, x.Residual)
		}
		if x.Watts() > x.Inflow {
			t.Errorf("%v: %g W out of %g W in", w, x.Watts(), x.Inflow)
		}
	}
}

// The reference designs give what the README says, inside every rating.
func TestReferenceDesigns(t *testing.T) {
	for _, q := range []struct {
		d       Design
		v, i, w float64
	}{{KVA(), 1011, 1.011, 1023}, {Balanced(), 1485, 0.495, 735}} {
		_, _, p, s := operate(t, q.d)
		near(t, "volts", s.Volts(), q.v, 2e-3)
		near(t, "amps", s.Amps(), q.i, 2e-3)
		near(t, "watts", s.Watts(), q.w, 2e-3)
		if s.Over() > 1e-3 {
			t.Errorf("over the ratings by %g", s.Over())
		}
		// In step the two contributions add as amplitudes.
		h, l := s.D, s.D
		h.VB, l.VH = 0, 0
		near(t, "added in step", sq(math.Sqrt(p.At(h).Watts())+math.Sqrt(p.At(l).Watts())), s.Watts(), 1e-9)
	}
}

// The load sees one source: an EMF behind one impedance predicts every load,
// and the phase that puts the drives in step does not depend on the load.
func TestOneSource(t *testing.T) {
	d, st, _, _ := operate(t, KVA())
	th, err := d.Thevenin(st)
	if err != nil {
		t.Fatal(err)
	}
	if e := cmplx.Abs(th.VocH/th.IscH-th.VocL/th.IscL) / cmplx.Abs(th.Z); e > 1e-6 {
		t.Errorf("the two drives see different source impedances (%g)", e)
	}
	n, err := d.Net(st)
	if err != nil {
		t.Fatal(err)
	}
	v := d.drives()
	for _, rl := range []float64{10, 300, 1000, 30000} {
		x := d
		x.RL = rl
		p, err := n.units(x)
		if err != nil {
			t.Fatal(err)
		}
		r := complex(rl, 0)
		near(t, "load voltage", p.At(x).Volts(), cmplx.Abs((th.VocH*v.h+th.VocL*v.a)*r/(r+th.Z))/rt2, 1e-6)
		if e := math.Remainder(p.BestPhase()-d.Phase, 360); math.Abs(e) > 1e-3 {
			t.Errorf("%g Ω: best phase moved %g°", rl, e)
		}
	}
}

// 1000 V / 1 mA and 10 V / 100 A: no connection gives more than 1001 W, and
// a shared core gives all of it at any turns ratio.
func TestQuestion(t *testing.T) {
	q, err := question()
	if err != nil {
		t.Fatal(err)
	}
	for i, j := range q {
		if j.P > j.PMax*(1+1e-6) {
			t.Errorf("%s: %g W from sources of %g W", j.Name, j.P, j.PMax)
		}
		if i >= 3 {
			near(t, j.Name, j.P, 1001, 1e-3)
		}
	}
}

// The output coil screens the electric field and not the magnetic one.
func TestShield(t *testing.T) {
	_, st, _, s := operate(t, KVA())
	h := s.Shield(st)
	if h.Mu < 1e3 || h.CWith > h.CBare/1e3 {
		t.Errorf("electric screening μ %g, %g F against %g F", h.Mu, h.CWith, h.CBare)
	}
	if h.KPS < 0.1 {
		t.Errorf("magnetic coupling HV–series %g: expected no magnetic screening", h.KPS)
	}
	// Thin wires far from the anode: μ → 2πd/(p·ln(p/2πa)).
	d := KVA()
	d.NO = 5 // pitch 40 mm, wire Ø1.5 mm
	p := Height / 5
	near(t, "thin-wire limit", d.GridMu(), 2*math.Pi*d.Gap/(p*math.Log(p/(math.Pi*WireO))), 0.05)
}

// The largest current that can cross the oil depends on the field and the
// frequency, not on the distance.
func TestGapCurrent(t *testing.T) {
	d := KVA()
	d.F = 175e3
	want := 2 * math.Pi * d.F * 8.8541878128e-12 * EpsOil * 2 * math.Pi * RO * Height * EOil
	for _, g := range []float64{5e-3, 20e-3, 80e-3} {
		d.Gap = g
		near(t, "largest gap current", d.MaxInjected(), want, 1e-6)
	}
}

// With constant drives the envelope model settles on the AC solution.
func TestPlantSettles(t *testing.T) {
	d, _, _, s := operate(t, KVA())
	r, err := Control(context.Background(), d, Tuned, Scenario{Stop: 0.03, Set: s.Volts()})
	if err != nil {
		t.Fatal(err)
	}
	z := r[len(r)-1]
	near(t, "load voltage", z.V, s.Volts(), 1e-5)
	near(t, "HV coil voltage", z.VTop, s.VTop(), 1e-5)
	near(t, "series coil current", z.IA, s.coilAmps("A"), 1e-2) // bridge current against the largest section current
}

// The HV coil is moved 3 mm: with the loops the two sources come back into
// step and the load voltage holds; without them they stay far apart.
func TestFeedback(t *testing.T) {
	if testing.Short() {
		t.Skip()
	}
	d, _, _, _ := operate(t, KVA())
	run := func(loops bool) Sample {
		sc := Scenario{Stop: 0.2, Set: 800, VLoop: true, Loops: loops, Events: []Event{
			{T: 0.02, RL: 700}, {T: 0.03, Dur: 0.04, Gap: d.Gap - 3e-3}}}
		r, err := Control(context.Background(), d, Tuned, sc)
		if err != nil {
			t.Fatal(err)
		}
		return r[len(r)-1]
	}
	on, off := run(true), run(false)
	near(t, "regulated load voltage", on.V, 800, 5e-3)
	if math.Abs(on.Err) > 12 || math.Abs(off.Err) < 50 {
		t.Errorf("out of step by %.1f° with the loops, %.1f° without", on.Err, off.Err)
	}
}

// Real half-bridges on a DC bus against the sinusoidal model.
func TestBridge(t *testing.T) {
	if testing.Short() {
		t.Skip()
	}
	d, st, _, s := operate(t, KVA())
	r, _, err := d.RunBridge(context.Background(), st, 50, 100)
	if err != nil {
		t.Fatal(err)
	}
	near(t, "load voltage", r.Volts, s.Volts(), 0.01)
	if r.Residual > 1e-9 || math.Abs(r.Mismatch) > 1e-3 {
		t.Errorf("ledger residual %g, mismatch %g", r.Residual, r.Mismatch)
	}
	if r.Watts > r.PBus+r.PHV {
		t.Errorf("%g W out of %g W in", r.Watts, r.PBus+r.PHV)
	}
}

// The control panel's port equations against the whole circuit in kronspice.
func TestPanel(t *testing.T) {
	for _, gap := range []float64{10e-3, 57e-3} {
		d := KVA()
		d.Gap = gap
		p, err := d.Port()
		if err != nil {
			t.Fatal(err)
		}

		if _, _, _, err := d.Operate(); err != nil {
			t.Fatal(err)
		}
		for _, q := range [][2]Feed{{{1000, 1e-3, 0}, {10, 100, 0}}, {{10e3, 50e-3, 70}, {25, 50, -20}}} {
			got, err := p.Out(q[0], q[1], 1000)
			if err != nil {
				t.Fatal(err)
			}
			want, err := d.direct(q[0], q[1], 1000)
			if err != nil {
				t.Fatal(err)
			}
			if cmplx.Abs(got-want) > 1e-6*cmplx.Abs(want) {
				t.Errorf("gap %g: %v, kronspice %v", gap, got, want)
			}
			if pw := sq(cmplx.Abs(got)) / 1000; pw > q[0].V*q[0].I+q[1].V*q[1].I {
				t.Errorf("%g W out of sources of %g W", pw, q[0].V*q[0].I+q[1].V*q[1].I)
			}
			t.Logf("gap %g: %.4f V at %.2f°", gap, cmplx.Abs(got), cmplx.Phase(got)*180/math.Pi)
		}
	}
}

// No operating point, search or feedback run may drive below 33 kHz.
func TestMinFrequency(t *testing.T) {
	low := KVA()
	low.F, low.Hold, low.VH = 0.99*MinFreq, true, 0
	if _, _, _, err := low.Operate(); err == nil {
		t.Error("an operating point below 33 kHz was accepted")
	}
	for _, no := range []bool{false, true} {
		for _, g := range (Search{NoHV: no}).space() {
			if g.Name == "f" && g.Min < MinFreq {
				t.Errorf("the search may go down to %g Hz", g.Min)
			}
		}
	}
	for g := 5e-3; g < 81e-3; g += 25e-3 {
		d := KVA()
		d.Gap = g
		if d, _, _, _ = operate(t, d); d.F < MinFreq {
			t.Errorf("gap %g m: %g Hz", g, d.F)
		}
	}
}

// Maxwell's equations on a grid: a distant load does not change what a source
// sends; the load receives both fields at once; in step it takes more than
// the two loads alone, and what it gains is missing from what escapes.
func TestRadiation(t *testing.T) {
	if testing.Short() {
		t.Skip()
	}
	const rl = 73
	s, err := shots([]Shot{{I1: 1, Dist: radFar}, {I1: 1, RL: rl, Dist: radFar}, {I3: 0.35, RL: rl, Dist: radFar}, {I1: 1, I3: 0.35, RL: rl, Dist: radFar}})
	if err != nil {
		t.Fatal(err)
	}
	near(t, "energy sent with and without the load", s[1].Sent, s[0].Sent, 1e-4)
	if e := rmsDiff(s[3].V, s[1].V, s[2].V); e > 1e-12 {
		t.Errorf("load voltage differs from the sum of both by %g", e)
	}
	// 3e-4 is the echo of the absorbing edge half a wavelength away; it falls
	// when the edge is moved out.
	near(t, "energy sent by both", s[3].Sent, s[1].Sent+s[2].Sent, 1e-3)
	for _, x := range s {
		if math.Abs(x.Residual) > 1e-12*x.Sent {
			t.Errorf("ledger residual %g of %g J", x.Residual, x.Sent)
		}
	}
}
