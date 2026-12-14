// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

import (
	"errors"
	"math"
	"testing"
)

func wolakDevice(well, barrier, T float64) Device {
	m0 := ElectronMass
	gaas := func(w, nd float64) Region { return Region{w, 0, 0.067 * m0, 12.9, nd} }
	alas := func(w float64) Region { return Region{w, 1.0 * Charge, 0.15 * m0, 10.1, 0} }
	return Device{Regions: []Region{gaas(50e-9, 1e24), gaas(10e-9, 0), alas(barrier), gaas(well, 0), alas(barrier), gaas(10e-9, 0), gaas(50e-9, 1e24)}, Temperature: T}
}

// The grid's open-boundary solve against the transfer-matrix solver of
// Structure on the same flat double barrier: equal to the lattice's
// O((ka)²) dispersion error, and the resonance in the same place.
func TestSPTransmissionTwin(t *testing.T) {
	m0 := ElectronMass
	d := wolakDevice(4.5e-9, 1.4e-9, 300)
	d.Step = 0.02e-9
	g, err := d.grid()
	if err != nil {
		t.Fatal(err)
	}
	U := append([]float64(nil), g.offset...)
	N := len(U)
	psi, work := make([]complex128, N), make([]complex128, 2*N)
	s := Structure{Layers: []Layer{{1.4e-9, 1.0 * Charge, 0.15 * m0}, {4.5e-9, 0, 0.067 * m0}, {1.4e-9, 1.0 * Charge, 0.15 * m0}},
		LeadMass: 0.067 * m0, Fermi: 0.05 * Charge, Temperature: 300}
	worst := 0.0
	for _, E := range []float64{0.02, 0.05, 0.1, 0.2, 0.3} {
		Tg := g.scatter(U, E*Charge, true, psi, work)
		Tr := g.scatter(U, E*Charge, false, psi, work)
		Tm, err := s.Transmission(E*Charge, 0)
		if err != nil {
			t.Fatal(err)
		}
		if rel(Tg, Tr) > 1e-9 {
			t.Errorf("E %g eV: T left %g, right %g", E, Tg, Tr)
		}
		worst = math.Max(worst, math.Abs(math.Log(Tg/Tm)))
	}
	if worst > 0.05 {
		t.Errorf("lattice vs transfer matrix: worst |ln ratio| %.3g", worst)
	}
	t.Logf("lattice (a = 0.02 nm) vs transfer matrix: worst |ln T ratio| %.2g", worst)
}

// At zero bias: no current, neutral contacts, total charge zero (Gauss's
// law with no field at the device's ends) and a symmetric band.
func TestSPEquilibrium(t *testing.T) {
	d := wolakDevice(4.5e-9, 1.4e-9, 300)
	r, err := d.Solve(0, nil)
	if err != nil {
		t.Fatal(err)
	}
	N := len(r.Band)
	if math.Abs(r.Current) > 1e-9 {
		t.Errorf("current at zero bias %g A/m²", r.Current)
	}
	if rel(r.Density[0], 1e24) > 1e-3 || rel(r.Density[N-1], 1e24) > 1e-3 {
		t.Errorf("contacts %g, %g /m³", r.Density[0], r.Density[N-1])
	}
	q, tot := 0.0, 0.0
	nd := []float64{}
	g, _ := d.grid()
	nd = g.donors
	for j := range r.Density {
		q += nd[j] - r.Density[j]
		tot += nd[j]
	}
	if math.Abs(q)/tot > 1e-4 {
		t.Errorf("net charge %.2g of the donors", q/tot)
	}
	asym := 0.0
	for j := 0; j < N/2; j++ {
		asym = math.Max(asym, math.Abs(r.Band[j]-r.Band[N-1-j]))
	}
	if asym > 1e-4*Charge {
		t.Errorf("band asymmetry %g eV", asym/Charge)
	}
	t.Logf("equilibrium: μ %.4f eV, well sheet %.3g /cm², net charge %.1e, asymmetry %.1e eV, %d iterations",
		r.Fermi/Charge, r.WellCharge/1e4, q/tot, asym/Charge, r.Iter)
}

// The Wolak et al. (1991) diodes (see TestRTDMeasuredWolak) with the self-
// consistent model, swept up in bias (the up-sweep branch of a bistable
// RTD) and the peak refined to 2 mV. Recorded against the measured room-
// temperature peaks. The model is coherent (no scattering), and comes out
// at 0.16–0.40 of the measured peaks (25, 41, 79 kA/cm²); the bound
// [0.1, 1.5] only guards that order. (An earlier version counted the net
// current once per contact, doubling it; TestNEGFBallisticTwin checks it
// now against the Green's-function current.)
func TestSPWolak(t *testing.T) {
	if testing.Short() {
		t.Skip("long: three self-consistent I(V) sweeps")
	}
	type wafer struct {
		name          string
		well, barrier float64
		jp300         float64
	}
	for _, w := range []wafer{{"(i)", 4.5e-9, 1.7e-9, 1.4e9}, {"(ii)", 5.1e-9, 1.4e-9, 2.5e9}, {"(iii)", 4.5e-9, 1.4e-9, 2.0e9}} {
		d := wolakDevice(w.well, w.barrier, 300)
		var r, before *SPResult
		var err error
		best, bv := 0.0, 0.0
		for v := 0.0; v <= 1.0; v += 0.025 {
			prev := r
			if r, err = d.Solve(v, r); err != nil {
				t.Fatal(err)
			}
			if r.Current > best {
				best, bv, before = r.Current, v, prev
			}
		}
		// Refine upward from the point before the coarse peak.
		r = before
		for v := bv - 0.024; v <= bv+0.025; v += 0.002 {
			if r, err = d.Solve(v, r); err != nil {
				t.Fatal(err)
			}
			if r.Current > best {
				best, bv = r.Current, v
			}
		}
		ratio := best / w.jp300
		if ratio < 0.1 || ratio > 1.5 {
			t.Errorf("wafer %s: peak %.0f kA/cm², measured %.0f", w.name, best/1e7, w.jp300/1e7)
		}
		t.Logf("wafer %s, 300 K: self-consistent peak %.0f kA/cm² at %.3f V (measured %.0f, ratio %.2f)", w.name, best/1e7, bv, w.jp300/1e7, ratio)
	}
}

func TestSPErrors(t *testing.T) {
	if _, err := (Device{Regions: []Region{{1e-9, 0, ElectronMass, 1, 1e24}}, Temperature: 300}).Solve(0, nil); !errors.Is(err, ErrBadStructure) {
		t.Errorf("one region: %v", err)
	}
	d := wolakDevice(4.5e-9, 1.4e-9, 0)
	if _, err := d.Solve(0, nil); !errors.Is(err, ErrBadStructure) {
		t.Errorf("T = 0: %v", err)
	}
	d = wolakDevice(4.5e-9, 1.4e-9, 300)
	d.Regions[0].Donors = 0
	if _, err := d.Solve(0, nil); !errors.Is(err, ErrBadStructure) {
		t.Errorf("undoped contact: %v", err)
	}
}
