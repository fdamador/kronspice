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
