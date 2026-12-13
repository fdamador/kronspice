// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package analysis

import (
	"path/filepath"
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/netlist"
)

// TestTranNoSliverBeforeBreakpoint: a diode charging a water cell whose
// double layer is a piecewise-linear charge law. The law cuts steps to land
// on its knots and registers each landing as a breakpoint; when another
// element's LTE proposal was a hair smaller, the step ended ~5e-13 s short
// of the knot, and the sliver step onto it made Newton cycle across the
// kink until the step fell below MinStep ("timestep too small" at
// t = 4.408 ms). With the remaining distance split into two equal steps the
// run completes and no step is of round-off size.
func TestTranNoSliverBeforeBreakpoint(t *testing.T) {
	if testing.Short() {
		t.Skip("3 s transient")
	}
	d, err := netlist.ParseFile(filepath.Join("testdata", "sliver_knot.cir"))
	if err != nil {
		t.Fatal(err)
	}
	c, err := circuit.FromDeck(d)
	if err != nil {
		t.Fatal(err)
	}
	wf, err := Tran(c, TranSpec{Step: 1e-6, Stop: 4.5e-3, MaxStep: 1e-6}, TranOptions{})
	if err != nil {
		t.Fatalf("transient: %v", err)
	}
	// Before the guard the smallest accepted step was 1.6e-14 s; the knot
	// landings now need nothing below ~1e-10 s.
	if wf.Stats.MinStep < 1e-12 {
		t.Errorf("smallest accepted step %.3g s: a sliver step survived", wf.Stats.MinStep)
	}
}
