// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/em"
)

// The EMF along the plate from the real arms by Biot–Savart, averaged round the
// axis, against the ring model's flux.
func TestPlateDynamoArms(t *testing.T) {
	d := DefaultPlateDynamo()
	const arms, seg, z = 24, 160, 0.3
	pt := func(a, k int) [3]float64 {
		x := float64(k) / seg
		r := armStart + x*(plateEdge-armStart)
		s, c := math.Sincos(2 * math.Pi * (float64(a)/arms + d.Turns*x))
		return [3]float64{r * c, r * s, 0}
	}
	const nr, na = 60, 3
	dr := (plateEdge - armStart) / nr
	sum := 0.
	for q := range nr {
		r := armStart + (float64(q)+0.5)*dr
		for h := range na { // within one arm's pitch
			s, c := math.Sincos(2 * math.Pi * (float64(h) + 0.4) / na / arms)
			p := [3]float64{r * c, r * s, z}
			for a := range arms {
				for k := range seg {
					sum += em.SegmentB(pt(a, k), pt(a, k+1), p, 1./arms)[2] / na * r * dr
				}
			}
		}
	}
	want := (d.flux(plateEdge, z) - d.flux(armStart, z)) / (2 * math.Pi)
	if e := sum/want - 1; math.Abs(e) > 0.01 {
		t.Errorf("EMF per A and rad/s %.4g, rings %.4g (%.2g)", sum, want, e)
	}
}

func TestPlateDynamo(t *testing.T) {
	d := DefaultPlateDynamo()
	f := d
	f.M = 300
	if e := d.Start()/f.Start() - 1; math.Abs(e) > 0.01 {
		t.Errorf("starting speed on 120 and 300 cells differs by %.2g", e)
	}
	for _, n := range []float64{0.95, 1.05} {
		x := d
		x.Turns *= n
		if x.Start() < d.Start() {
			t.Errorf("%.3g turns start slower than the best %.3g", x.Turns, d.Turns)
		}
	}
	x := d
	x.Turns = -d.Turns
	if !math.IsInf(x.Start(), 1) {
		t.Error("trailing arms start")
	}
	const stop = 400.
	pr := d
	pr.Pair = true
	pr.Turns = pr.BestTurns()
	for _, m := range []PlateDynamo{d, x, pr} {
		r, err := m.Run(dynamoPower, stop)
		if err != nil {
			t.Fatal(err)
		}
		n := len(r.T) - 1
		i, om := m.ode(dynamoPower, stop, 200000)
		if e := math.Abs(math.Abs(r.I[n])/math.Abs(i) - 1); e > 1e-3 {
			t.Errorf("%.3g turns: %.6g A, Runge–Kutta %.6g", m.Turns, r.I[n], i)
		}
		if e := math.Abs(r.W[n]/om - 1); e > 1e-4 {
			t.Errorf("%.3g turns: %.6g rad/s, Runge–Kutta %.6g", m.Turns, r.W[n], om)
		}
		if math.Abs(r.Resid) > 1e-4 {
			t.Errorf("%.3g turns: books open by %.2g", m.Turns, r.Resid)
		}
		if m.Turns < 0 && math.Abs(i) > 1e3 {
			t.Errorf("trailing arms carry %.3g A", i)
		}
		if m.Turns > 0 && (math.Abs(om/m.Start()-1) > 0.05 || math.Abs(i) < 3e4) {
			t.Errorf("settles at %.4g rad/s, %.4g A", om, i)
		}
	}
}
