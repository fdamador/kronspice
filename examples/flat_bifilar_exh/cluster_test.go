// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// The thirteen pairs: the centre against the coaxial pair, a neighbour's
// push against the slope of the mutual inductance, reciprocity, Earnshaw's
// sum, the alternation that cancels the centre's shaking, and the steering
// trims against the wrench they were asked for.
func TestCluster(t *testing.T) {
	c := NewCluster(0.3, offset, true)
	f := c.Forces(Pose{})
	for a := range c.G {
		for b := 0; b < a; b++ {
			d := math.Hypot(c.G[a][0]-c.G[b][0], c.G[a][1]-c.G[b][1])
			if out := c.Low[a].R[len(c.Low[a].R)-1] + c.Low[b].R[len(c.Low[b].R)-1] + 2*c.Low[a].A; d < out {
				t.Errorf("ground coils %d and %d overlap: %g m apart, need %g", a, b, d, out)
			}
		}
	}
	near := func(name string, got, want, tol float64) {
		t.Helper()
		if math.Abs(got-want) > tol*math.Abs(want) {
			t.Errorf("%s: %g, want %g", name, got, want)
		}
	}
	p, _ := Push(c.Up[0], c.Low[0], c.Z)
	near("centre", f[0][0][2], p, 1e-4)
	near("coaxial linkage", linkage(c.Low[1], c.Up[1], 0, 0.3), mutual(c.Up[1], c.Low[1], 0.3), 1e-6)
	near("reciprocity", linkage(c.Low[0], c.Up[1], ringR, 0.3), linkage(c.Up[1], c.Low[0], ringR, 0.3), 1e-3)
	const h = 1e-3
	slope := -(linkage(c.Low[0], c.Up[1], ringR, 0.3+h) - linkage(c.Low[0], c.Up[1], ringR, 0.3-h)) / (2 * h)
	near("centre under a ring coil", f[1][0][2], slope, 1e-3)

	fine := *c
	fine.N = 96
	i := Feed{55, 2515, 55, 2500}
	w, v := f.mean(i, nil), fine.Forces(Pose{}).mean(i, nil)
	near("points round a turn", w[2], v[2], 1e-3)
	for _, k := range []int{0, 1, 3, 4, 5} {
		if math.Abs(w[k]) > 1e-3*w[2] {
			t.Errorf("wrench %d is %g, want 0 beside the lift %g", k, w[k], w[2])
		}
	}
	sum, big := 0.0, 0.0
	for k, q := range []Pose{{X: h}, {Y: h}, {Z: h}} {
		m := q
		m.X, m.Y, m.Z = -q.X, -q.Y, -q.Z
		d := (c.Forces(q).mean(i, nil)[k] - c.Forces(m).mean(i, nil)[k]) / (2 * h)
		sum, big = sum+d, math.Max(big, math.Abs(d))
	}
	if math.Abs(sum) > 5e-3*big {
		t.Errorf("Earnshaw: stiffnesses add to %g beside %g", sum, big)
	}
	net := 0.0
	for k := 1; k <= petals; k++ {
		net += f[k][0][2]
	}
	if math.Abs(net) > 1e-6*math.Abs(f[1][0][2]) {
		t.Errorf("the centre shakes the whole craft: %g beside %g on one coil", net, f[1][0][2])
	}
	want := Wrench{0: 50, 5: 20}
	got := f.mean(i, f.steer(i, want))
	got.add(w, -1)
	for k := range got {
		if math.Abs(got[k]-want[k]) > 1e-6 {
			t.Errorf("steering wrench %d: %g, want %g", k, got[k], want[k])
		}
	}
}
