// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
	"math/rand/v2"
	"testing"
)

// The panel's reduced machine equals the full network at points it was not
// built on.
func TestReduced(t *testing.T) {
	t.Parallel()
	q, err := Matched()
	if err != nil {
		t.Fatal(err)
	}
	n := q.Net()
	r, err := n.Reduce()
	if err != nil {
		t.Fatal(err)
	}
	worst := 0.0
	rnd := rand.New(rand.NewPCG(77, 1))
	for range 200 {
		f, rl, dr := redPoint(rnd, q)
		want, err := n.AtDrift(f, rl, dr)
		if err != nil {
			t.Fatal(err)
		}
		got, err := r.At(f, rl, dr)
		if err != nil {
			t.Fatal(err)
		}
		for k := range got {
			for _, c := range [][2]complex128{{got[k].Out, want[k].V["out"]}, {got[k].Free, want[k].V[q.node(0, q.N)]}, {got[k].Ih, want[k].Ih}, {got[k].Ia, want[k].Ia}} {
				worst = max(worst, cmplx.Abs(c[0]/c[1]-1))
			}
		}
	}
	t.Logf("%d of %d equations, worst difference %.1e", len(r.Out), len(n.names)+len(n.l)+3, worst)
	if worst > 1e-5 {
		t.Errorf("reduced and full network differ by %.1e", worst)
	}
}

// Coil by coil, the watts are those of the full network, and what is left
// over is the oil's own loss.
func TestCoilWatts(t *testing.T) {
	t.Parallel()
	q, err := Matched()
	if err != nil {
		t.Fatal(err)
	}
	n := q.Net()
	r, err := n.Reduce()
	if err != nil {
		t.Fatal(err)
	}
	rnd := rand.New(rand.NewPCG(78, 1))
	for i := range 40 {
		f, rl, dr := q.F, q.RL, Drift{1, 1}
		h, a := cmplx.Rect(252, 19*math.Pi/180), complex(255, 0)
		if i > 0 {
			f, rl, dr = redPoint(rnd, q)
			h = cmplx.Rect(255*rnd.Float64(), 2*math.Pi*rnd.Float64())
		}
		x, err := n.full(f, rl, dr)
		if err != nil {
			t.Fatal(err)
		}
		at := func(k int) complex128 { return h*x[0][k] + a*x[1][k] }
		v := func(s string) complex128 {
			if k, ok := n.id[s]; ok {
				return at(k)
			}
			return 0
		}
		var want CoilWatts
		for k := range n.l {
			w := n.ws[k/q.N]
			want.Heat[min(k/q.N, 2)] += sq(cmplx.Abs(at(len(n.names)+k))) / 2 * w.ohm * w.n * 2 * math.Pi * w.r / float64(q.N)
		}
		for _, c := range n.cs {
			want.Oil += sq(cmplx.Abs(v(c.a)-v(c.b))) / 2 * 2 * math.Pi * q.F * dr.Oil * c.c * TanDelta
		}
		want.Load = sq(cmplx.Abs(v("out"))) / 2 / rl
		s, err := r.At(f, rl, dr)
		if err != nil {
			t.Fatal(err)
		}
		got := r.Watts(s, h, a, rl)
		if i == 0 {
			t.Logf("%+v", got)
		}
		all := math.Abs(got.In1) + math.Abs(got.In3)
		for _, c := range [][2]float64{{got.Heat[0], want.Heat[0]}, {got.Heat[1], want.Heat[1]}, {got.Heat[2], want.Heat[2]}, {got.Load, want.Load}, {got.Oil, want.Oil}} {
			if math.Abs(c[0]-c[1]) > 1e-4*all {
				t.Errorf("%d: %.4f W, full network %.4f W\n%+v\n%+v", i, c[0], c[1], got, want)
			}
		}
		if got.Feed < 0 {
			t.Errorf("%d: the feed gains %.3f W", i, -got.Feed)
		}
	}
}
