// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// The tabled force against the exact one at a crooked position; the craft
// let go against e-fold growth at its own stiffness, and with finer steps;
// and a sideways error under steering.
func TestSteer(t *testing.T) {
	k := NewCraft(1000, true)
	p := Pose{X: 0.03, Y: -0.02, Z: -0.03, Tilt: 0.004, Roll: -0.003, Yaw: 0.004}
	fast, f := k.split(p), k.C.Forces(p)
	exact := f.mean(k.I, nil)
	var w Wrench
	w.add(fast[0][0], k.I.CUp*k.I.CLow)
	for g := 1; g <= petals; g++ {
		w.add(fast[1][g], k.I.RUp*k.I.RLow)
	}
	for d := range w {
		scale := exact[2]
		if d > 2 {
			scale *= ringR
		}
		if math.Abs(w[d]-exact[d]) > 1e-3*scale {
			t.Errorf("wrench %d: table %g, exact %g", d, w[d], exact[d])
		}
	}
	trials := []Trial{
		{Start: Pose{X: 0.005}, Free: true, Stop: 0.5},
		{Start: Pose{X: 0.005}, Free: true, Stop: 0.5, Refresh: 1e-3},
		{Start: Pose{X: 0.02, Yaw: 0.02 / ringR}, Stop: 0.6},
	}
	fl := make([]*Flight, len(trials))
	parallel(len(trials), func(n int) { fl[n] = k.Fly(trials[n]) })
	x := func(n int) float64 { r := fl[n].Rows; return r[len(r)-1][1] }
	want := 0.005 * math.Cosh(0.5*math.Sqrt(-k.K[0]/k.Mass[0]))
	if math.Abs(x(0)/want-1) > 0.03 {
		t.Errorf("let go: %g m after 0.5 s, want %g", x(0), want)
	}
	if math.Abs(x(1)/x(0)-1) > 0.01 {
		t.Errorf("half the step: %g m, was %g", x(1), x(0))
	}
	if math.Abs(x(2)) > 0.012 || fl[2].Lost > 0 {
		t.Errorf("steered: %g m left of 0.02 after 0.6 s", x(2))
	}
	if math.Abs(fl[2].Books) > 1e-9 {
		t.Errorf("energy books: %g", fl[2].Books)
	}
}
