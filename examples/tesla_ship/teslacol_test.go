// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
	"testing"
)

// Open top: a standing wave, V = Vp·sin(πz/2ℓ), I = (Vp/Z0)·cos(πz/2ℓ), a
// quarter cycle apart, so the flow reverses. Matched top: V/I = Z0 all along,
// so it never reverses.
func TestTeslaColumn(t *testing.T) {
	tc := DefaultTeslaColumn()
	_, _, z0, _ := tc.Line()
	open, err := tc.Solve(ColumnDrive{})
	if err != nil {
		t.Fatal(err)
	}
	for k := range open.V {
		x := math.Pi / 2 * (float64(k) + 0.5) / float64(tc.N)
		if d := math.Abs(cmplx.Abs(open.V[k])/tc.VPeak - math.Sin(x)); d > 0.01 {
			t.Errorf("open V at section %d off by %.3g", k, d)
		}
		if d := math.Abs(cmplx.Abs(open.I[k])*z0/tc.VPeak - math.Cos(x)); d > 0.01 {
			t.Errorf("open I at section %d off by %.3g", k, d)
		}
	}
	mid := tc.N / 2
	if m, s := open.Flow(mid); m-s > -0.98*s {
		t.Errorf("standing wave should reverse almost fully: mean %.3g swing %.3g", m, s)
	}
	match, err := tc.Solve(ColumnDrive{TopLoad: z0})
	if err != nil {
		t.Fatal(err)
	}
	for k := range match.V {
		m, s := match.Flow(k)
		if m-s < -2e-4*s {
			t.Errorf("matched flow reverses at section %d: %.3g to %.3g", k, m-s, m+s)
		}
	}
	if m, _ := match.Flow(mid); math.Abs(m*2*z0/(tc.VPeak*tc.VPeak)-1) > 0.01 {
		t.Errorf("matched power %.4g W, want V²/2Z0 = %.4g", m, tc.VPeak*tc.VPeak/2/z0)
	}
}

// A load at the foot takes its power straight from the primary beside it: the
// column above still carries only its winding loss. Fed from the top into a
// matched foot, the flow is the mirror image: always down.
func TestTeslaColumnFootLoad(t *testing.T) {
	tc := DefaultTeslaColumn()
	_, _, z0, _ := tc.Line()
	mid := tc.N / 2
	open, err := tc.Solve(ColumnDrive{})
	if err != nil {
		t.Fatal(err)
	}
	foot, err := tc.Solve(ColumnDrive{FootLoad: 1e3})
	if err != nil {
		t.Fatal(err)
	}
	a, _ := open.Flow(mid)
	b, _ := foot.Flow(mid)
	if math.Abs(b/a-1) > 1e-3 {
		t.Errorf("foot load changed the flow half way up: %.4g vs %.4g W", b, a)
	}
	down, err := tc.Solve(ColumnDrive{FootLoad: z0, FromTop: true})
	if err != nil {
		t.Fatal(err)
	}
	if m, s := down.Flow(mid); m >= 0 || m+s > 0.02*s {
		t.Errorf("fed from the top the flow should run down: %.3g to %.3g W", m-s, m+s)
	}
}
