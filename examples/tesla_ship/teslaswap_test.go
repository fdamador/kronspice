// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"
)

// Swapping drive and load reverses the flow, which then never turns back in
// either direction, and the converters' net power is the winding loss.
func TestTeslaSwap(t *testing.T) {
	s := DefaultSwapColumn()
	r, err := s.Run()
	if err != nil {
		t.Fatal(err)
	}
	_, _, z0, _ := s.Line()
	want := s.VPeak * s.VPeak / (2 * z0)
	for _, c := range []struct {
		cycle int
		sign  float64
	}{{s.Cycles - 1, 1}, {2*s.Cycles - 1, -1}} {
		if m := r.Mean(r.Flow, c.cycle); math.Abs(c.sign*m/want-1) > 0.02 {
			t.Errorf("cycle %d mean flow %.4g W, want %.4g", c.cycle, m, c.sign*want)
		}
		lo, hi := r.Range(r.Flow, c.cycle)
		back := -lo
		if c.sign < 0 {
			back = hi
		}
		if back > 0.01*want {
			t.Errorf("cycle %d turns back by %.3g W", c.cycle, back)
		}
		net := r.Mean(r.Foot, c.cycle) + r.Mean(r.Top, c.cycle) - r.Mean(r.Loss, c.cycle)
		if math.Abs(net) > 1e-3*want {
			t.Errorf("cycle %d books open by %.3g W", c.cycle, net)
		}
	}
	if r.VMax > 1.05*s.VPeak {
		t.Errorf("change-over peak %.4g V", r.VMax)
	}
}
