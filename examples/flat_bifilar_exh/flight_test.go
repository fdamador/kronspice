// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// The mass matrix with an off-centre load against Newton's laws for the two
// bodies; the craft resting on its stops; the current that carries it lower
// down against the exact force; and a load that jumps off centre: the edge
// under it dips and comes back.
func TestFlight(t *testing.T) {
	k := NewCraft(1000, true)
	k.levels()
	r := [3]float64{0.5, -0.3, 1}
	inv := k.body(r)
	push := [6]float64{100, -50, 200, 300, -150, 80}
	var acc [6]float64
	for d := range acc {
		for e, p := range push {
			acc[d] += inv[d][e] * p
		}
	}
	// load: acceleration a + α × r, momentum and moment back to the push
	a, w := acc[:3], acc[3:]
	l := [3]float64{a[0] + w[1]*r[2] - w[2]*r[1], a[1] + w[2]*r[0] - w[0]*r[2], a[2] + w[0]*r[1] - w[1]*r[0]}
	mc := k.Mass[0] - k.Load
	for d := 0; d < 3; d++ {
		if f := mc*a[d] + k.Load*l[d]; math.Abs(f-push[d]) > 1e-6 {
			t.Errorf("force %d: %g, want %g", d, f, push[d])
		}
	}
	moment := [3]float64{r[1]*l[2] - r[2]*l[1], r[2]*l[0] - r[0]*l[2], r[0]*l[1] - r[1]*l[0]}
	for d := range moment {
		if m := k.Mass[3+d]*w[d] + k.Load*moment[d]; math.Abs(m-push[3+d]) > 1e-6 {
			t.Errorf("moment %d: %g, want %g", d, m, push[3+d])
		}
	}

	low := k.Low[0]
	i := k.I
	i.RLow = low.I
	if f := k.C.Forces(Pose{Z: -rise}).mean(i, nil)[2]; math.Abs(f/k.Weight-1) > 5e-3 {
		t.Errorf("on the stops %g A lift %g N, weight %g", low.I, f, k.Weight)
	}

	tr := []Trial{{Flight: true, Stop: 0.3}, {At: [3]float64{0.6, 0, 0}, Learn: true, Stop: 2}}
	fl := make([]*Flight, len(tr))
	parallel(len(tr), func(n int) { fl[n] = k.Fly(tr[n]) })
	rest := fl[0].Rows[len(fl[0].Rows)-1]
	if deep := -rise - rest[3]; math.Abs(deep/(k.Weight/(petals*padK))-1) > 0.05 {
		t.Errorf("sits %g m into the stops", deep)
	}
	tilt := func(n int) float64 { return fl[1].Rows[n][5] }
	dip := 0.0
	for n := range fl[1].Rows {
		dip = math.Max(dip, tilt(n))
	}
	if end := tilt(len(fl[1].Rows) - 1); dip*ringR < 0.01 || math.Abs(end) > dip/3 {
		t.Errorf("edge under the load dips %g m and ends %g m down", dip*ringR, end*ringR)
	}
}
