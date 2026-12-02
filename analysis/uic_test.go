// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package analysis

import (
	"errors"
	"math"
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/device"
)

// seriesCaps is two capacitors in series fed through a choke, returning to
// ground through rRet: at the UIC point the choke is an open current
// source, so the capacitors' common mode is set by rRet alone
// (examples/stanley_meyer/expansion, E2c: the oxide film and the double
// layer of a cell behind Meyer's chokes, "singular matrix" at UIC).
func seriesCaps(t *testing.T, rRet float64) *circuit.Circuit {
	t.Helper()
	c, err := circuit.NewBuilder("series caps").
		VoltageSource("V1", "1", "0", 10).
		InductorIC("L1", "1", "2", 10e-3, 0).
		CapacitorIC("C1", "2", "3", 1e-6, 1).
		CapacitorIC("C2", "3", "4", 10e-6, 0.5).
		Resistor("R1", "4", "0", rRet).
		BuildTransient()
	if err != nil {
		t.Fatal(err)
	}
	return c
}

// With a 100 kΩ return the 1e9 S pins leave a 1e-5 pivot in a 2e9 column:
// singular to working precision. The exact pins start the run, and the
// imposed point carries the ICs exactly with the cluster at the return's
// potential (no current flows at t = 0).
func TestUICSeriesCapacitorsWeakReturn(t *testing.T) {
	for _, r := range []float64{1e5, 1e9} {
		wf, err := Tran(seriesCaps(t, r), TranSpec{Step: 1e-6, Stop: 1e-4, UIC: true}, TranOptions{})
		if err != nil {
			t.Fatalf("R = %g: %v", r, err)
		}
		for node, want := range map[string]float64{"2": 1.5, "3": 0.5, "4": 0} {
			v, ok := wf.NodeVoltage(node)
			if !ok {
				t.Fatalf("no node %s", node)
			}
			if v[0] != want {
				t.Errorf("R = %g: V(%s) at t = 0 is %.17g, want %g", r, node, v[0], want)
			}
		}
		if m := math.Abs(wf.Ledger.IntegrationMismatch); m > 1e-3*wf.Ledger.StoredStart {
			t.Errorf("R = %g: integration mismatch %g J of %g J stored", r, m, wf.Ledger.StoredStart)
		}
	}
}

// Where the pinned solve works, the exact one is its limit: the two agree to
// the pin's error, I/1e9, here far below 1e-9 V.
func TestUICMergedEqualsPinned(t *testing.T) {
	c := seriesCaps(t, 1e3)
	start := func() (*Sim, *TranOptions) {
		s, err := newSim(c, 1e-6, 1e-4)
		if err != nil {
			t.Fatal(err)
		}
		opt := &TranOptions{}
		opt.defaults(TranSpec{Step: 1e-6, Stop: 1e-4})
		for _, d := range s.devs {
			if ic, ok := d.(device.InitialConditioner); ok {
				ic.SetInitialCondition()
			}
		}
		s.lc.Mode, s.lc.InitJct = device.ModeUICInit, true
		return s, opt
	}
	sp, op := start()
	if err := sp.newton(op.ITL1, &op.Options); err != nil {
		t.Fatal(err)
	}
	sm, om := start()
	if err := sm.uicMerged(&om.Options); err != nil {
		t.Fatal(err)
	}
	for k := range sp.x {
		if d := math.Abs(sp.x[k] - sm.x[k]); d > 1e-9 {
			t.Errorf("unknown %d: pinned %.12g, exact %.12g", k, sp.x[k], sm.x[k])
		}
	}
}

// A capacitor loop is imposed through a spanning set of pins: a third
// capacitor across the pair is dropped when its IC agrees and reported when
// it does not.
func TestUICCapacitorLoop(t *testing.T) {
	build := func(ic float64) *circuit.Circuit {
		c, err := circuit.NewBuilder("cap loop").
			VoltageSource("V1", "1", "0", 1).
			InductorIC("L1", "1", "2", 1e-3, 0).
			CapacitorIC("C1", "2", "3", 1e-6, 1).
			CapacitorIC("C2", "3", "4", 1e-6, 0.5).
			CapacitorIC("C3", "2", "4", 1e-6, ic).
			Resistor("R1", "4", "0", 1e6).
			BuildTransient()
		if err != nil {
			t.Fatal(err)
		}
		return c
	}
	if _, err := Tran(build(1.5), TranSpec{Step: 1e-6, Stop: 1e-5, UIC: true}, TranOptions{}); err != nil {
		t.Errorf("consistent loop: %v", err)
	}
	_, err := Tran(build(2), TranSpec{Step: 1e-6, Stop: 1e-5, UIC: true}, TranOptions{})
	if !errors.Is(err, ErrInconsistentIC) {
		t.Errorf("inconsistent loop: got %v, want ErrInconsistentIC", err)
	}
}

// Series capacitors between two chokes have no DC path to ground at the UIC
// point (the chokes carry their initial current): the cluster's common mode
// is undefined there and set by the gauge. Nothing after t = 0 may depend
// on it: a 100 V source behind 1 TΩ (0.1 nA into the cell) moves the gauge's
// common mode by 100 V at t = 0 and leaves every later point unchanged to
// that current's own effect (≤ 0.1 nA × L/h = 1 µV on the first step), and
// the ledger closes.
func TestUICFloatingClusterGauge(t *testing.T) {
	build := func(ref bool) *circuit.Circuit {
		b := circuit.NewBuilder("floating cell").
			VoltageWave("V1", "1", "0", circuit.Waveform{Kind: circuit.WaveSin, Args: []float64{0, 10, 10e3, 0, 0, 0}}).
			Resistor("RS", "1", "p", 1).
			InductorIC("L1", "p", "a", 1e-3, 0.01).
			CapacitorIC("C1", "a", "m", 1e-6, 2).
			Resistor("RO", "a", "m", 1e6).
			CapacitorIC("C2", "m", "k", 10e-6, 0.5).
			Resistor("RW", "m", "k", 0.01).
			InductorIC("L2", "k", "q", 1e-3, 0.01).
			Resistor("R2", "q", "0", 1)
		if ref {
			b.VoltageSource("VREF", "h", "0", 100).Resistor("RREF", "h", "a", 1e12)
		}
		c, err := b.BuildTransient()
		if err != nil {
			t.Fatal(err)
		}
		return c
	}
	spec := TranSpec{Step: 1e-6, Stop: 5e-4, MaxStep: 1e-6, UIC: true}
	g, err := Tran(build(false), spec, TranOptions{})
	if err != nil {
		t.Fatal(err)
	}
	r, err := Tran(build(true), spec, TranOptions{})
	if err != nil {
		t.Fatalf("with reference source: %v", err)
	}
	g0, _ := g.NodeVoltage("a")
	r0, _ := r.NodeVoltage("a")
	if math.Abs(g0[0]-r0[0]) < 10 {
		t.Errorf("V(a) at t = 0: %g and %g; the reference should move the gauge", g0[0], r0[0])
	}
	t.Logf("V(a) at t = 0: gauge %g, with reference %g", g0[0], r0[0])
	if len(g.Time) != len(r.Time) {
		t.Fatalf("%d points against %d", len(g.Time), len(r.Time))
	}
	for _, node := range []string{"a", "m", "k"} {
		vg, _ := g.NodeVoltage(node)
		vr, _ := r.NodeVoltage(node)
		for i := 1; i < len(vg); i++ {
			if d := math.Abs(vg[i] - vr[i]); d > 1e-5*math.Max(1, math.Abs(vr[i])) {
				t.Fatalf("V(%s) at t = %g: gauge %.9g, with reference %.9g", node, g.Time[i], vg[i], vr[i])
			}
		}
	}
	if m := math.Abs(g.Ledger.IntegrationMismatch); m > 1e-3*g.Ledger.StoredStart {
		t.Errorf("integration mismatch %g J of %g J stored", m, g.Ledger.StoredStart)
	}
}
