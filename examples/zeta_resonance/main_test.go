// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"os"
	"path/filepath"
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/netlist"
)

// TestZeros: the first ten zeros against Odlyzko's tables to a few units in
// the last place (1e-13; the run gives 1.4e-14), and the counts
// N(100) = 29, N(1000) = 649, which also show no close pair was skipped
// by the 0.05 scan.
func TestZeros(t *testing.T) {
	z := ZerosUpTo(1000, 0.05)
	for i, o := range Odlyzko10 {
		if math.Abs(z[i]-o) > 1e-13 {
			t.Errorf("zero %d: %.16g, Odlyzko %.16g", i+1, z[i], o)
		}
	}
	n100 := 0
	for _, x := range z {
		if x < 100 {
			n100++
		}
	}
	if n100 != 29 || len(z) != 649 {
		t.Errorf("N(100) = %d (29), N(1000) = %d (649)", n100, len(z))
	}
	// Riemann–von Mangoldt: N(T) − N̄(T) = S(T), small at these heights.
	if s := float64(len(z)) - SmoothCount(1000); math.Abs(s) > 1 {
		t.Errorf("S(1000) = %.3f", s)
	}
}

// TestLadder: the Lanczos ladder carries the first 30 zeros exactly in its
// matrix (Sturm bisection, 1e-11) and kronspice's AC analysis finds every
// one as a resonance (1e-7 in height: the Q = 1e6 loss and the
// neighbouring modes shift a peak by ~1e-9, the run's worst is 4.9e-9).
func TestLadder(t *testing.T) {
	z := ZerosUpTo(110, 0.05)[:30]
	l := NewLadder(z, 1e-6, 1e3, 1e6)
	for i, g := range l.LGround {
		if !(g > 0) || math.IsInf(g, 0) {
			t.Fatalf("ground inductor %d = %g: shift too small", i, g)
		}
	}
	for i, e := range l.MatrixEigen() {
		if math.Abs(e-z[i]) > 1e-11 {
			t.Errorf("matrix eigenvalue %d: %.14g, zero %.14g", i, e, z[i])
		}
	}
	res, err := l.Resonances(3000)
	if err != nil {
		t.Fatal(err)
	}
	if len(res) != len(z) {
		t.Fatalf("%d resonances, want %d", len(res), len(z))
	}
	for i := range res {
		if math.Abs(res[i]-z[i]) > 1e-7 {
			t.Errorf("resonance %d at height %.10g, zero %.10g", i, res[i], z[i])
		}
	}
}

// TestLadderCarriesAnySpectrum: the construction is not specific to the
// zeros — any distinct reals come back from the matrix just as well, which
// is why the ladder is no evidence about the Riemann hypothesis.
func TestLadderCarriesAnySpectrum(t *testing.T) {
	x := []float64{3, 7.5, 8, 20, 21.25, 40, 41, 90}
	l := NewLadder(x, 1e-6, 1e3, 1e6)
	for i, e := range l.MatrixEigen() {
		if math.Abs(e-x[i]) > 1e-12*x[len(x)-1] {
			t.Errorf("eigenvalue %d: %.14g, want %g", i, e, x[i])
		}
	}
}

// TestNetlist: the ladder written as a SPICE netlist parses back into a
// circuit with the same elements.
func TestNetlist(t *testing.T) {
	z := ZerosUpTo(60, 0.05)
	l := NewLadder(z, 1e-6, 1e3, 1e6)
	c, err := l.Circuit()
	if err != nil {
		t.Fatal(err)
	}
	p := filepath.Join(t.TempDir(), "ladder.cir")
	f, err := os.Create(p)
	if err != nil {
		t.Fatal(err)
	}
	if err := c.WriteNetlist(f, ".ac dec 100 1e4 1e5"); err != nil {
		t.Fatal(err)
	}
	f.Close()
	d, err := netlist.ParseFile(p)
	if err != nil {
		t.Fatal(err)
	}
	c2, err := circuit.FromDeck(d)
	if err != nil {
		t.Fatal(err)
	}
	if len(c2.Elements) != len(c.Elements) {
		t.Errorf("%d elements after the round trip, want %d", len(c2.Elements), len(c.Elements))
	}
}

// TestEigensolvers: Householder + Sturm against cyclic Jacobi on a network
// matrix (1e-12 relative; the run gives 8e-15).
func TestEigensolvers(t *testing.T) {
	nw := RandomNetwork(30, 0.2, 0, 1)
	a := square(30)
	for i := range a {
		for j := range a[i] {
			a[i][j] = nw.K[i][j] / nw.C
		}
	}
	v1, _ := jacobiEigen(a)
	v2 := symEigenvalues(a)
	sortFloats(v1)
	for i := range v1 {
		if math.Abs(v1[i]-v2[i]) > 1e-12*v1[i] {
			t.Errorf("eigenvalue %d: Jacobi %.15g, Householder %.15g", i, v1[i], v2[i])
		}
	}
}

// TestGyratorTwin: the Hermitian formulation of a network with gyrators
// equals the circuit — kronspice AC peaks at the matrix's frequencies to
// 1e-7 (Q = 1e5 loss shifts them ~1e-10; the run gives 1.9e-9).
func TestGyratorTwin(t *testing.T) {
	w, err := gyratorTwin()
	if err != nil {
		t.Fatal(err)
	}
	if w > 1e-7 {
		t.Errorf("AC peaks off the matrix frequencies by %.2g", w)
	}
}

// TestStatistics: reciprocal networks sit nearer GOE than GUE, networks
// with gyrators nearer GUE than GOE, and the zeros' spacings are nearest
// GUE of the three surmises (Kolmogorov–Smirnov).
func TestStatistics(t *testing.T) {
	if testing.Short() {
		t.Skip("statistics need a few seconds")
	}
	for _, g := range []float64{0, 3} {
		var rs []float64
		for seed := uint64(1); seed <= 6; seed++ {
			fr := RandomNetwork(150, 0.1, g, seed).Frequencies()
			m := len(fr)
			rs = append(rs, ratios(fr[m/5:4*m/5])...)
		}
		mean, _ := meanErr(rs)
		nearGUE := math.Abs(mean-RatioGUE) < math.Abs(mean-RatioGOE)
		if (g > 0) != nearGUE {
			t.Errorf("gyrators %g: ⟨r̃⟩ = %.4f (GOE %.4f, GUE %.4f)", g, mean, RatioGOE, RatioGUE)
		}
	}
	s := UnfoldedSpacings(ZerosUpTo(1000, 0.05))
	ksP, ksO, ksU := KS(s, CDFPoisson), KS(s, CDFGOE), KS(s, CDFGUE)
	if !(ksU < ksO && ksU < ksP) {
		t.Errorf("zeros: KS Poisson %.3f, GOE %.3f, GUE %.3f; GUE should be nearest", ksP, ksO, ksU)
	}
}

// TestQuickRun runs the whole example at -quick size.
func TestQuickRun(t *testing.T) {
	if testing.Short() {
		t.Skip("whole run")
	}
	f, err := os.CreateTemp(t.TempDir(), "out")
	if err != nil {
		t.Fatal(err)
	}
	defer f.Close()
	if err := run(f, t.TempDir(), true); err != nil {
		t.Fatal(err)
	}
}

func sortFloats(x []float64) {
	for i := 1; i < len(x); i++ {
		for j := i; j > 0 && x[j] < x[j-1]; j-- {
			x[j], x[j-1] = x[j-1], x[j]
		}
	}
}
