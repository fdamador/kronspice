// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"testing"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

// Turning the amplitude up raises the gas rate (Faraday: current), the
// limiter takes most of the input, and no point beats the ceiling.
func TestAmplitudeKnob(t *testing.T) {
	var last float64
	for _, v := range []float64{13, 52} {
		r := base(common.Tap, 1.0/16, true)
		r.V = v
		res, err := r.Steady(analysis.Options{})
		if err != nil {
			t.Fatal(err)
		}
		if res.Ifaradaic <= last {
			t.Errorf("%g V: I_F %g A not above %g A", v, res.Ifaradaic, last)
		}
		last = res.Ifaradaic
		if res.Yield.LitresPerKJ > common.FaradayCeiling() {
			t.Errorf("%g V: %g L/kJ above the ceiling", v, res.Yield.LitresPerKJ)
		}
		s := common.EnergySplit(res)
		if s.Limiter < 0.5*res.Pgen {
			t.Errorf("%g V: limiter %g W of %g W", v, s.Limiter, res.Pgen)
		}
	}
}

// A wider gap gives less gas at the same drive (the patent's statement):
// the water's resistance grows with the gap.
func TestGap(t *testing.T) {
	a, err := base(common.Tap, 1.0/16, true).Steady(analysis.Options{})
	if err != nil {
		t.Fatal(err)
	}
	b, err := base(common.Tap, 1.0/4, true).Steady(analysis.Options{})
	if err != nil {
		t.Fatal(err)
	}
	if b.Ifaradaic >= a.Ifaradaic {
		t.Errorf("1/4 in gap %g A not below 1/16 in %g A", b.Ifaradaic, a.Ifaradaic)
	}
}
