// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package evo

import (
	"context"
	"errors"
	"math"
	"os"
	"path/filepath"
	"testing"
	"time"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/netlist"
	"github.com/fdamador/kronspice/quantum"
)

func qubitCircuit(t *testing.T, f func(b *circuit.Builder)) *circuit.Circuit {
	t.Helper()
	b := circuit.NewBuilder("qubit")
	f(b)
	c, err := b.Build()
	if err != nil {
		t.Fatal(err)
	}
	return c
}

// The objectives read the candidate's spectrum: a transmon on one node in
// the charge basis, with T1 = RC from a resistor across it; with a
// resonator the black-box path; without a junction an error.
func TestQubitSpectrum(t *testing.T) {
	C, R, Ic := 80e-15, 1e9, 30e-9
	c := qubitCircuit(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": Ic}).
			Josephson("J1", "a", "0", "q").Capacitor("C1", "a", "0", C).Resistor("R1", "a", "0", R)
	})
	q, err := Qubit(&Eval{Ctx: context.Background(), Circuit: c})
	if err != nil {
		t.Fatal(err)
	}
	EC := quantum.Charge * quantum.Charge / (2 * C) / quantum.Planck
	EJ := Ic * 2.067833848e-15 / (2 * math.Pi) / quantum.Planck
	koch := math.Sqrt(8*EJ*EC) - EC
	if q.Solver != "charge basis" || math.Abs(q.F01-koch)/koch > 0.01 || math.Abs(q.Alpha+EC)/EC > 0.15 {
		t.Errorf("transmon: %+v (Koch f01 %g, −E_C %g)", q, koch, -EC)
	}
	if math.Abs(q.T1-R*C)/(R*C) > 1e-12 {
		t.Errorf("T1 %g, RC %g", q.T1, R*C)
	}
	cr := qubitCircuit(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": Ic}).
			Josephson("J1", "a", "0", "q").Capacitor("C1", "a", "0", C).
			Capacitor("CG", "a", "r", 3e-15).Capacitor("CR", "r", "0", 0.4e-12).Inductor("LR", "r", "0", 1.2e-9)
	})
	qr, err := Qubit(&Eval{Ctx: context.Background(), Circuit: cr})
	if err != nil {
		t.Fatal(err)
	}
	if qr.Solver != "black box" || math.Abs(qr.F01-q.F01)/q.F01 > 0.05 || math.IsInf(qr.T1, -1) {
		t.Errorf("with resonator: %+v", qr)
	}
	lc := qubitCircuit(t, func(b *circuit.Builder) {
		b.Capacitor("C1", "a", "0", C).Inductor("L1", "a", "0", 1e-9)
	})
	if _, err := Qubit(&Eval{Ctx: context.Background(), Circuit: lc}); !errors.Is(err, ErrNoQubit) {
		t.Errorf("no junction: %v", err)
	}
}

// A transmon grows from an island and its environment: f01 = 5 GHz,
// α = −250 MHz and T1 ≥ 50 µs, met by a capacitor and a junction of the
// right size (examples/transmon_topology).
func TestTransmonTopology(t *testing.T) {
	if raceOn {
		t.Skip("one-minute evolution; run without -race")
	}
	ex, err := LoadExperiment(filepath.Join("..", "examples", "transmon_topology", "config.json"))
	if err != nil {
		t.Fatal(err)
	}
	ex.Options.Timeout = 30 * time.Second
	rd, err := NewRunDir(t.TempDir(), ex, time.Date(2026, 12, 12, 0, 0, 0, 0, time.UTC))
	if err != nil {
		t.Fatal(err)
	}
	st, err := Run(context.Background(), ex.Problem, ex.Options, nil, rd.Observe)
	if err != nil {
		t.Fatal(err)
	}
	rd.Close()
	for _, h := range st.History {
		if h.TimedOut != 0 {
			t.Fatalf("generation %d: %d candidates timed out", h.Generation, h.TimedOut)
		}
	}
	src, err := os.ReadFile(filepath.Join(rd.Path, "best.cir"))
	if err != nil {
		t.Fatal(err)
	}
	d, err := netlist.ParseString(string(src))
	if err != nil {
		t.Fatalf("%v\n%s", err, src)
	}
	c, err := circuit.FromDeck(d)
	if err != nil {
		t.Fatal(err)
	}
	q, err := Qubit(&Eval{Ctx: context.Background(), Circuit: c})
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(q.F01-5e9)/5e9 > 0.01 || math.Abs(q.Alpha+2.5e8)/2.5e8 > 0.03 || q.T1 < 5e-5 {
		t.Errorf("grown qubit %+v\n%s", q, src)
	}
	t.Logf("grown transmon: f01 %.4f GHz, α %.1f MHz, T1 %.1f µs (%s)\n%s", q.F01/1e9, q.Alpha/1e6, q.T1*1e6, q.Solver, src)
}

// The GA's coupling objective reads quantum.Exchange on the lossless
// circuit: resistors are dropped, the GA-sized basis agrees with the
// converged one to 1 %, and the config builds the objective.
func TestQubitCoupling(t *testing.T) {
	Ic, C, Cg := 30e-9, 80e-15, 4e-15
	c := qubitCircuit(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": Ic}).
			Josephson("JA", "a", "0", "q").Capacitor("CA", "a", "0", C).Resistor("RA", "a", "0", 1e9).
			Josephson("JB", "b", "0", "q").Capacitor("CB", "b", "0", C).
			Capacitor("CG", "a", "b", Cg)
	})
	e := &Eval{Ctx: context.Background(), Circuit: c}
	r, err := Coupling(e, "a", "b")
	if err != nil {
		t.Fatal(err)
	}
	ll, _ := lossless(c)
	ref, err := quantum.Exchange(ll, "a", "b", quantum.CouplingOptions{})
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(r.G-ref.G)/ref.G > 0.01 {
		t.Errorf("GA basis g %g Hz, converged %g Hz", r.G, ref.G)
	}
	ob := QubitCoupling("a", "b", ref.G)
	v, err := ob.Eval(e)
	if err != nil || v > 0.01 {
		t.Errorf("objective %g, %v", v, err)
	}
	if _, err := Coupling(e, "a", "x"); !errors.Is(err, quantum.ErrCoupling) {
		t.Errorf("missing node: %v", err)
	}
	t.Logf("g %.4f MHz (converged %.4f), fa %.4f fb %.4f GHz", r.G/1e6, ref.G/1e6, r.Fa/1e9, r.Fb/1e9)
}

// Charge dispersion against Koch et al. 2007 eq. 2.17,
// ε_m ≈ (−1)^m E_C 2^(4m+5)/m! √(2/π) (E_J/2E_C)^(m/2+3/4) e^(−√(8E_J/E_C)),
// and the objective's decades of excess.
func TestQubitChargeDispersion(t *testing.T) {
	for _, Ic := range []float64{15e-9, 30e-9, 60e-9} {
		C := 80e-15
		c := qubitCircuit(t, func(b *circuit.Builder) {
			b.Model("q", "jj", map[string]float64{"icrit": Ic}).
				Josephson("J1", "a", "0", "q").Capacitor("C1", "a", "0", C)
		})
		e := &Eval{Ctx: context.Background(), Circuit: c}
		q, err := Qubit(e)
		if err != nil {
			t.Fatal(err)
		}
		EC := quantum.Charge * quantum.Charge / (2 * C) / quantum.Planck
		EJ := Ic * 2.067833848e-15 / (2 * math.Pi) / quantum.Planck
		eps := func(m int, fact float64) float64 {
			return EC * math.Pow(2, float64(4*m+5)) / fact * math.Sqrt(2/math.Pi) *
				math.Pow(EJ/(2*EC), float64(m)/2+0.75) * math.Exp(-math.Sqrt(8*EJ/EC))
		}
		koch := eps(1, 1) + eps(0, 1) // ε₁ and ε₀ have opposite signs
		// Asymptotic in √(E_C/E_J): allow the next order.
		if d := math.Abs(q.Dispersion-koch) / koch; d > 2*math.Sqrt(EC/EJ) {
			t.Errorf("E_J/E_C %.1f: dispersion %g Hz, Koch %g Hz", EJ/EC, q.Dispersion, koch)
		}
		v, err := QubitChargeDispersion(q.Dispersion / 10).Eval(e)
		if err != nil || math.Abs(v-1) > 1e-12 {
			t.Errorf("objective %g, %v", v, err)
		}
		if v, _ := QubitChargeDispersion(q.Dispersion * 2).Eval(e); v != 0 {
			t.Errorf("below max: %g", v)
		}
		t.Logf("E_J/E_C %.1f: f01 %.4f GHz, dispersion %.4g Hz (Koch %.4g)", EJ/EC, q.F01/1e9, q.Dispersion, koch)
	}
	cr := qubitCircuit(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": 30e-9}).
			Josephson("J1", "a", "0", "q").Capacitor("C1", "a", "0", 80e-15).
			Capacitor("CG", "a", "r", 3e-15).Capacitor("CR", "r", "0", 0.4e-12).Inductor("LR", "r", "0", 1.2e-9)
	})
	if _, err := QubitChargeDispersion(1).Eval(&Eval{Ctx: context.Background(), Circuit: cr}); !errors.Is(err, ErrNoDispersion) {
		t.Errorf("black box: %v", err)
	}
}

// The bus objective reads quantum.BusExchange with a GA-sized truncation:
// within 1 % of the converged value.
func TestQubitBusCoupling(t *testing.T) {
	EC := quantum.Charge * quantum.Charge / (2 * 77e-15)
	ic := func(r float64) float64 { return r * EC * 2 * math.Pi / 2.067833848e-15 }
	Lr := 1 / (math.Pow(2*math.Pi*7e9, 2) * 400e-15)
	c := qubitCircuit(t, func(b *circuit.Builder) {
		b.Model("qa", "jj", map[string]float64{"icrit": ic(50)}).
			Model("qb", "jj", map[string]float64{"icrit": ic(55)}).
			Josephson("JA", "a", "0", "qa").Capacitor("CA", "a", "0", 77e-15).
			Josephson("JB", "b", "0", "qb").Capacitor("CB", "b", "0", 77e-15).Resistor("RB", "b", "0", 1e9).
			Capacitor("CGA", "a", "r", 3e-15).Capacitor("CGB", "b", "r", 3e-15).
			Capacitor("CR", "r", "0", 400e-15).Inductor("LR", "r", "0", Lr)
	})
	e := &Eval{Ctx: context.Background(), Circuit: c}
	r, err := BusCoupling(e, "a", "b")
	if err != nil {
		t.Fatal(err)
	}
	ll, _ := lossless(c)
	ref, err := quantum.BusExchange(ll, "a", "b", quantum.BusOptions{})
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(r.G-ref.G)/ref.G > 0.01 {
		t.Errorf("GA truncation g %g Hz, converged %g Hz", r.G, ref.G)
	}
	if v, err := QubitBusCoupling("a", "b", ref.G).Eval(e); err != nil || v > 0.01 {
		t.Errorf("objective %g, %v", v, err)
	}
	t.Logf("bus g_eff %.4f MHz (converged %.4f)", r.G/1e6, ref.G/1e6)
}
