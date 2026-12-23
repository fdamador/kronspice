// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"errors"
	"math"
	"testing"

	"github.com/fdamador/kronspice/em"
)

// The four pushes: E along the push for qE, and for −q_m v×E/c² with the
// ship flying toward the viewer E left, right, down, up; both fields put
// back into em.LorentzTensor give the push, and the v×E term does no work.
func TestThrustFields(t *testing.T) {
	d, err := ThrustFields(hypo, DefaultShip, 1, 30e3)
	if err != nil {
		t.Fatal(err)
	}
	want := map[string][2]float64{"up": {-1, 0}, "down": {1, 0}, "left": {0, -1}, "right": {0, 1}}
	if len(d.Pushes) != len(want) {
		t.Fatalf("%d pushes", len(d.Pushes))
	}
	for _, p := range d.Pushes {
		if p.CheckQ > 1e-12 || p.CheckVxE > 1e-12 {
			t.Errorf("%s: misses the push by %g, %g", p.Name, p.CheckQ, p.CheckVxE)
		}
		n := math.Hypot(p.EbyVxE[0], p.EbyVxE[1])
		if u := want[p.Name]; math.Hypot(p.EbyVxE[0]/n-u[0], p.EbyVxE[1]/n-u[1]) > 1e-12 {
			t.Errorf("%s: E direction %v", p.Name, p.EbyVxE)
		}
		if dot := p.EbyQ[0]*p.F[0] + p.EbyQ[1]*p.F[1]; rel(dot, d.Force*d.Force/d.Q) > 1e-12 {
			t.Errorf("%s: qE field is not along the push", p.Name)
		}
		if _, w, err := OnShip(hypo, 0, d.QmAm, [3]float64{0, 0, d.Speed}, p.EbyVxE, [3]float64{}); err != nil || math.Abs(w) > 1e-9*d.Force*d.Speed {
			t.Errorf("%s: v×E term works at %g W, %v", p.Name, w, err)
		}
	}
	if _, err := ThrustFields(em.Hypothetical{}, DefaultShip, 1, 30e3); !errors.Is(err, em.ErrHypotheticalDisabled) {
		t.Errorf("gate: %v", err)
	}
	// No field of this kind pushes along the motion, or a ship at rest.
	if _, ok := FieldForVxE(1, [3]float64{0, 0, 1}, [3]float64{0, 0, 1}); ok {
		t.Error("push along v accepted")
	}
	if _, ok := FieldForVxE(1, [3]float64{}, [3]float64{1, 0, 0}); ok {
		t.Error("push at rest accepted")
	}
}

// Known values: the Sun's pull is 5.930e-3 m/s² at 1 AU; the sweeps scale
// as 1/V and 1/v, agree with ThrustFields, and cross at c²q/q_m.
func TestThrustSweep(t *testing.T) {
	s := DefaultShip
	if rel(SunPull(1), 5.930e-3) > 1e-3 {
		t.Errorf("Sun's pull %g", SunPull(1))
	}
	d, err := ThrustFields(hypo, s, 1, 30e3)
	if err != nil {
		t.Fatal(err)
	}
	a, b := SweepQE(s, []float64{1e6, 1e7}), SweepVxE(s, []float64{3e4, 3e5})
	if rel(a[0].G1, d.Pushes[0].EbyQ[1]) > 1e-12 || rel(b[0].G1, -d.Pushes[0].EbyVxE[0]) > 1e-12 {
		t.Errorf("sweep %g, %g V/m; diagram %v", a[0].G1, b[0].G1, d.Pushes[0])
	}
	if rel(a[0].G1, 10*a[1].G1) > 1e-12 || rel(b[0].G1, 10*b[1].G1) > 1e-12 {
		t.Error("sweeps do not scale as 1/V, 1/v")
	}
	if x := SweepVxE(s, []float64{CrossoverSpeed(s.Q(), s.Qm())}); rel(x[0].G1, a[0].G1) > 1e-12 {
		t.Errorf("crossover: %g against %g V/m", x[0].G1, a[0].G1)
	}
}
