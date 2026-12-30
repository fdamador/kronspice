// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/internal/export"
)

// The ladder's resonances are Dirac's exact levels, for hydrogen and for
// charge 92, where nothing is small.
func TestLadderLevels(t *testing.T) {
	for n := 1; n <= 3; n++ {
		for j := -n; j < n; j++ {
			if j == 0 {
				continue
			}
			if d := (circuitLevel(n, j, alpha, bothTerms) - exactLevel(n, j, alpha)) * hartreeMHz; math.Abs(d) > 0.02 {
				t.Errorf("n %d j %d: off by %g MHz", n, j, d)
			}
		}
	}
	a := 92 * alpha
	if d := a * a * (circuitLevel(1, -1, a, bothTerms) - exactLevel(1, -1, a)); math.Abs(d) > 1e-11 {
		t.Errorf("Z = 92: off by %g mc²", d)
	}
}

// Without the a²/x part of the coils no splitting is left; a constant change
// of the coils is a change of mass, a²/128 Hartree for every n = 2 level.
func TestCoilTerms(t *testing.T) {
	for _, s := range n2 {
		if e := (circuitLevel(s.N, s.J, alpha, 0) + 0.125) * hartreeMHz; math.Abs(e) > 0.02 {
			t.Errorf("%s, Kron 1945 coils: %g MHz from Bohr", s.Name, e)
		}
		if e := (circuitLevel(s.N, s.J, alpha, coilBinding) + 0.125 - alpha*alpha/128) * hartreeMHz; math.Abs(e) > 0.1 {
			t.Errorf("%s, a²e: %g MHz from a²/128", s.Name, e)
		}
	}
}

func TestSmallShare(t *testing.T) {
	for _, s := range n2 {
		k := s.N - orbital(s.J) - 1
		l := newLadder(s.J, alpha, ladderLevel(s.J, k, alpha, 0.01, 1e-8, 100, bothTerms), 0.01, 1e-8, 100, bothTerms)
		want := -alpha * alpha * exactLevel(s.N, s.J, alpha) / 2
		if r := l.smallShare()/want - 1; math.Abs(r) > 1e-4 {
			t.Errorf("%s: %g", s.Name, r)
		}
	}
}

// Kron's node and mesh forms, the torn network and kronspice's MNA (on the
// dual network) find the same resonance as the ladder reduction.
func TestLadderSolvers(t *testing.T) {
	for _, s := range append([]state{{"1S1/2", 1, -1}}, n2...) {
		r, err := solveAll(s.Name, s.N, s.J)
		if err != nil {
			t.Fatal(s.Name, err)
		}
		for name, e := range map[string]float64{"node": r.Node, "mesh": r.Mesh, "torn": r.Torn, "mna": r.MNA} {
			if math.Abs(e-r.Reduction) > 1e-11 {
				t.Errorf("%s %s: %g", s.Name, name, e-r.Reduction)
			}
		}
		if r.Pieces != 2 || r.Interconnection != 1 || r.TornApart > 1e-10 || r.Tellegen > 1e-12 {
			t.Errorf("%+v", r)
		}
	}
}

func TestBands(t *testing.T) {
	for _, w := range []float64{-2, -1.2, -0.5, 0.5, 1.2, 2} {
		b, err := lineBand(w)
		if err != nil {
			t.Fatal(err)
		}
		if math.Abs(w) < 1 {
			if want := math.Exp(-b.Dirac * bandN * bandH); math.Abs(b.Transmit/want-1) > 1e-4 {
				t.Errorf("W %g: %g, want %g", w, b.Transmit, want)
			}
		} else if math.Abs(b.K-b.Dirac) > 1e-4 || math.Abs(b.Transmit-1) > 1e-9 {
			t.Errorf("W %g: phase %g, want %g; %g", w, b.K, b.Dirac, b.Transmit)
		}
	}
}

// The n = 2 networks at 1 % below their resonance, in the dual form
// kronspice's AC analysis can start (KRONSPICE_EXPORT=1 writes export/).
func TestExport(t *testing.T) {
	control := []string{fmt.Sprintf(".ac lin 1 %.12g %.12g", 1/(2*math.Pi), 1/(2*math.Pi))}
	var items []export.Item
	for i, name := range []string{"dirac_ladder_2s12", "dirac_ladder_2p12", "dirac_ladder_2p32"} {
		s := n2[i]
		items = append(items, export.Item{Name: name, Control: control, Build: func() (*circuit.Circuit, error) {
			l := coarse(s.N, s.J, 1.01*exactLevel(s.N, s.J, alpha))
			return l.circuit(l.at(4), true)
		}})
	}
	export.Test(t, "export", items...)
}
