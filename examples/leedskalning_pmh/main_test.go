// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"math"
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/internal/export"
)

func sim(t *testing.T, h Holder, s Script, step float64) *Run {
	t.Helper()
	r, err := h.Simulate(context.Background(), s, step)
	if err != nil {
		t.Fatal(err)
	}
	return r
}

func near(t *testing.T, what string, got, want, rel float64) {
	t.Helper()
	if math.Abs(got-want) > rel*math.Abs(want) {
		t.Errorf("%s = %.5g, want %.5g within %g", what, got, want, rel)
	}
}

// The separately written solver gives the same held flux, bulb current and
// bulb energy.
func TestTwin(t *testing.T) {
	t.Parallel()
	h, s := AsBuilt(), Pull(3)
	r, w := sim(t, h, s, 1e-3), h.Twin(s, 1e-4, nil)
	at := func(x float64) float64 {
		for k := range w.T {
			if w.T[k] >= x {
				return w.B[k]
			}
		}
		return math.NaN()
	}
	near(t, "B with the battery on", r.At(r.B, 1.99), at(1.99), 0.005)
	near(t, "B held", r.At(r.B, 4.99), at(4.99), 0.005)
	i, _ := w.Peaks()
	near(t, "peak bulb current", r.Peak("RBULB", 4, 7), i, 0.01)
	near(t, "bulb energy", r.Heat("RBULB", 4, 7), w.Bulb, 0.01)
}

// Holding takes no power, so the light does not depend on how long the
// holder waits.
func TestHoldsWithoutPower(t *testing.T) {
	t.Parallel()
	h := AsBuilt()
	var e [2]float64
	for k, d := range []float64{3600, 864000} {
		r := sim(t, h, Pull(d), d/20000)
		if p := r.At(r.of(r.W.P, "RCOIL1"), d) + r.At(r.of(r.W.P, "RCOIL2"), d) + r.At(r.of(r.W.P, "REDDY"), d); p > 1e-10 {
			t.Errorf("holding dissipates %g W", p)
		}
		if b := r.At(r.B, d); b < 0.4 {
			t.Errorf("B held %g T", b)
		}
		// Nothing is lost while it waits: flux and stored energy stay put.
		if db := r.At(r.B, d) - r.At(r.B, d/2); math.Abs(db) > 1e-6 {
			t.Errorf("B drifts by %g T", db)
		}
		if w := r.Books(d/2, d).Stored; math.Abs(w) > 1e-8 {
			t.Errorf("stored energy changes by %g J", w)
		}
		e[k] = r.Heat("RBULB", 2+d, 4+d)
	}
	near(t, "bulb energy after 10 days", e[1], e[0], 1e-3)
}

// The coils form a closed loop with the battery across its two joints. Both
// carry the same current, and nothing circulates in the loop: not with the
// battery on, not while it holds, and not during the pull.
func TestClosedLoop(t *testing.T) {
	t.Parallel()
	h := AsBuilt()
	r := sim(t, h, Pull(3), 2e-3)
	i := r.Peak("RB", 1.9, 1.99)
	near(t, "battery current", i, h.VB/(h.RC/2+h.RB), 0.03)
	near(t, "coil 1", r.Peak("RCOIL1", 1.9, 1.99), i/2, 1e-3)
	near(t, "coil 2", r.Peak("RCOIL2", 1.9, 1.99), i/2, 1e-3)
	for _, at := range []float64{0.1, 1.9, 4.9, 5.01, 5.1} {
		if x := r.Loop(at); math.Abs(x) > 1e-6 {
			t.Errorf("%g A circulates at %g s", x, at)
		}
	}
	// opened at one joint, one current goes round all the turns
	h.Open = true
	r = sim(t, h, Pull(3), 2e-3)
	near(t, "current with the loop open", r.Peak("RB", 1.9, 1.99), h.VB/(2*h.RC+h.RB), 0.03)
}

// The light of a pull is paid for: the energies balance, and the hand puts
// in more than the bulb, the coil and the eddy currents get together.
func TestHandPaysForTheLight(t *testing.T) {
	t.Parallel()
	r := sim(t, AsBuilt(), Whole(2), 1e-3)
	if x := r.W.Ledger.MaxRelativeResidual; x > 1e-6 {
		t.Errorf("ledger residual %g", x)
	}
	for _, at := range []float64{5, 10, r.S.Stop - 2} {
		k := r.Books(at, at+1.9)
		if k.Battery > 1e-5 {
			t.Errorf("battery gives %g J during a pull", k.Battery)
		}
		if math.Abs(k.Residual) > 0.01*k.Hand {
			t.Errorf("unbalanced %g J of %g", k.Residual, k.Hand)
		}
		if out := k.Bulb + k.Coil + k.Eddy; out > k.Hand {
			t.Errorf("electrical heat %g J exceeds the hand's %g J", out, k.Hand)
		}
	}
}

// Work against the grip: with the coil open and no eddy currents the hand's
// work is the integral of Φ²/(μ0A) over the gap, both joints moving.
func TestHandWorkIsForceTimesDistance(t *testing.T) {
	t.Parallel()
	h := AsBuilt()
	h.Sigma = 1 // no eddy currents
	// The pull does not depend on the wiring. The closed loop with neither a
	// bulb nor eddy currents to damp the flux does not converge.
	h.Open = true
	s := Pull(3)
	s.Bulb = nil
	r := sim(t, h, s, 1e-4)
	w := 0.0
	for k := 1; k < len(r.W.Time); k++ {
		a, b := r.W.Time[k-1], r.W.Time[k]
		if b < 5 {
			continue
		}
		w += (r.Force(a) + r.Force(b)) / 2 * (h.Gap(s, b) - h.Gap(s, a))
	}
	near(t, "hand work", r.Books(5, 6.9).Hand, w, 0.01)
}

func TestCoilOhms(t *testing.T) {
	t.Parallel()
	// one layer: length n·π·(d + √3/2·covered) of 13.17 mΩ/m wire (AWG 16)
	near(t, "one layer", CoilOhms(100, 0.04, 0.145, 1.291e-3, 1.45e-3), 100*math.Pi*(0.04+1.2557e-3)*13.17e-3, 1e-3)
}

func TestExport(t *testing.T) {
	export.Test(t, "export", export.Item{Name: "leedskalning_pmh", Build: func() (*circuit.Circuit, error) {
		return AsBuilt().Circuit(Pull(3))
	}, Control: []string{".tran 1m 7 0 1m uic"}})
}
