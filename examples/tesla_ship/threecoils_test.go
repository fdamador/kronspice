// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/em"
)

// The stepping solver against the same circuit in kronspice.
func TestThreeCoilsTwin(t *testing.T) {
	c := DefaultThreeCoils()
	c.N = 3
	st := tcStages()[:1]
	const stop = 60e-6
	a, err := c.run(tcShip(1), tcTest, st, stop, true, 400) // as fine as its Newton cuts the step
	if err != nil {
		t.Fatal(err)
	}
	b, err := c.Twin(tcShip(1), tcTest, st, stop, true)
	if err != nil {
		t.Fatal(err)
	}
	j, peak, worst := 0, 0., 0.
	for i, x := range a.T {
		for j < len(b.T)-1 && b.T[j] < x {
			j++
		}
		if j == 0 {
			continue
		}
		u := (x - b.T[j-1]) / (b.T[j] - b.T[j-1])
		at := func(v []float64) float64 { return v[j-1] + math.Min(u, 1)*(v[j]-v[j-1]) }
		for k := range a.Tops {
			peak = math.Max(peak, math.Abs(a.Tops[k][i]))
			worst = math.Max(worst, math.Abs(a.Tops[k][i]-at(b.Tops[k])))
		}
	}
	if worst > 0.01*peak {
		t.Errorf("tops differ by %.3g of the peak", worst/peak)
	}
	h, g := a.Hull[len(a.T)-1], b.Hull[len(b.T)-1]
	if h > -1e3 || math.Abs(h/g-1) > 0.01 {
		t.Errorf("hull %.5g V, kronspice %.5g V", h, g)
	}
}

func TestThreeCoils(t *testing.T) {
	c := DefaultThreeCoils()
	st := tcStages()
	// without rectifiers: the modes' theory for each stage, and no charge
	r, err := c.Run(tcShip(1), tcTest, st, tcStop, false)
	if err != nil {
		t.Fatal(err)
	}
	top := c.Top(tcPower / tcCoils)
	for i, want := range [][3]float64{{1, 1, 1}, {math.Sqrt(7) / 3, math.Sqrt(7) / 3, 1. / 3}, {1, 1, 0}, {2. / 3, 1. / 3, 1. / 3}} {
		end := tcStop
		if i < 3 {
			end = st[i+1].At
		}
		mean, _, tp := r.Window(end, 10)
		for k := range want {
			// the common mode, 14 % away, adds a little off resonance
			if math.Abs(tp[k]/top-want[k]) > 0.03 {
				t.Errorf("%s: coil %d at %.3f of the full voltage, theory %.3f", st[i].Name, k+1, tp[k]/top, want[k])
			}
		}
		if math.Abs(mean) > 1e-3 {
			t.Errorf("%s: hull at %.2g V without rectifiers", st[i].Name, mean)
		}
	}
	// the hull against a finer step
	a, err := c.run(tcShip(1), tcTest, st[:1], 6e-3, true, 100)
	if err != nil {
		t.Fatal(err)
	}
	b, err := c.run(tcShip(1), tcTest, st[:1], 6e-3, true, 300)
	if err != nil {
		t.Fatal(err)
	}
	va, _, _ := a.Window(6e-3, 10)
	vb, _, _ := b.Window(6e-3, 10)
	if math.Abs(va/vb-1) > 0.01 || a.Book > 1e-4 {
		t.Errorf("hull %.5g V, finer %.5g V; books %.2g", va, vb, a.Book)
	}
	// three phases: constant flow
	m, s, err := c.GlobeFlow([3]complex128{1, complex(-0.5, -math.Sqrt(3)/2), complex(-0.5, math.Sqrt(3)/2)})
	if err != nil || s > 1e-6*m {
		t.Errorf("three phases: swing %.3g of the mean, %v", s/m, err)
	}
}

func TestPlasmaLeak(t *testing.T) {
	// space-charge limit at a radius ratio of 2: I = 16πε0/9·√(2e/M)·V^1.5/α²,
	// α² = 0.750 (Langmuir & Blodgett's series)
	const a = 1.
	p := PlasmaCase{Flux: 1, M: 9.1093837e-31, E0: 1e-9}
	i := 4 * math.Pi * 4 * a * a * p.Flux
	v := math.Pow(i*0.750/(16*math.Pi*pcEps0/9*math.Sqrt(2*qe/p.M)), 2./3)
	if e := p.Leak(a, v)/i - 1; math.Abs(e) > 0.01 {
		t.Errorf("Langmuir–Blodgett: %.3g off", e)
	}
	// a cold, thin plasma: the orbital limit
	p = PlasmaCase{Flux: 1e-12, M: 9.1093837e-31, E0: 10}
	if e := p.Leak(a, 1e3)/(4*math.Pi*1e-12*101) - 1; math.Abs(e) > 1e-9 {
		t.Errorf("orbital limit: %.3g off", e)
	}
}

// q_m needs the hypothetical mode; the hover figures give the weight back.
func TestThreeCoilsForce(t *testing.T) {
	s := tcShip(-2e5)
	w := s.Mass * gravity
	if _, _, err := OnShip(em.Hypothetical{}, 0, s.Qm(), [3]float64{}, EarthE, EarthB); err == nil {
		t.Error("q_m accepted in standard mode")
	}
	f, _, err := OnShip(em.Hypothetical{MagneticCharge: true}, -w/100, 0, [3]float64{}, EarthE, EarthB)
	if err != nil || math.Abs(f[2]/w-1) > 1e-9 {
		t.Errorf("hover charge lifts %.5g N, %v", f[2], err)
	}
}
