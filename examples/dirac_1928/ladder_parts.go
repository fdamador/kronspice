// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"os"
	"path/filepath"
	"strings"
)

type state struct {
	Name string
	N, J int
}

var n2 = []state{{"2S1/2", 2, -1}, {"2P1/2", 2, 1}, {"2P3/2", 2, -2}}

var coilTerms = []struct {
	Name  string
	Terms int
}{
	{"rest energy only (Kron 1945)", 0},
	{"+ a^2 e", coilBinding},
	{"+ a^2/x", coilCoulomb},
	{"both (Dirac 1928)", bothTerms},
}

// ladderParts prints Parts 9-12 and returns the data of the figures: the
// n = 2 levels [MHz] for each set of coil terms, and the free line's bands.
func ladderParts() (diss [][]float64, bands []band, err error) {
	fmt.Println("\nPart 9. The radial equations of p. 622 as a Kron ladder (coils and capacitors only)")
	fmt.Println("  levels [MHz from -a^2/2n^2] at which the network resonates, cell size taken to zero")
	fmt.Println("  level     Dirac j       network          exact    difference")
	for n := 1; n <= 3; n++ {
		for j := -n; j < n; j++ {
			if j == 0 {
				continue
			}
			e, x, b := circuitLevel(n, j, alpha, bothTerms), exactLevel(n, j, alpha), -0.5/float64(n*n)
			l := orbital(j)
			tj := 2*int(math.Abs(float64(j))) - 1
			fmt.Printf("  %d%s%d/2     %2d   %12.3f   %12.3f    %+8.4f\n", n, string("SPDF"[l]), tj, j, (e-b)*hartreeMHz, (x-b)*hartreeMHz, (e-x)*hartreeMHz)
		}
	}
	a := 92 * alpha
	e, x := circuitLevel(1, -1, a, bothTerms), exactLevel(1, -1, a)
	fmt.Printf("  charge 92 (point nucleus), 1S1/2: network %.9f mc^2, exact %.9f mc^2\n", 1+a*a*e, 1+a*a*x)

	fmt.Println("\nPart 10. What the coils do: n = 2 levels [MHz] with parts of the series coils left out")
	fmt.Println("  series coil                      2S1/2        2P1/2        2P3/2    2P3/2 - 2P1/2")
	for _, t := range coilTerms {
		var row []float64
		for _, s := range n2 {
			mhz := (circuitLevel(s.N, s.J, alpha, t.Terms) + 0.125) * hartreeMHz
			row = append(row, math.Round(mhz*100)/100+0) // to 0.01 MHz; +0 clears a negative zero
		}
		diss = append(diss, row)
		fmt.Printf("  %-28s %10.2f   %10.2f   %10.2f   %10.2f\n", t.Name, row[0], row[1], row[2], row[2]-row[1]+0)
	}
	fmt.Println("  share of the electron in the small pair psi_alpha, from the energy in the coils:")
	for _, s := range append([]state{{"1S1/2", 1, -1}}, n2...) {
		k := s.N - orbital(s.J) - 1
		l := newLadder(s.J, alpha, ladderLevel(s.J, k, alpha, 0.01, 1e-8, 100, bothTerms), 0.01, 1e-8, 100, bothTerms)
		fmt.Printf("    %s  %.5e   (exact (1 - E/mc^2)/2 = %.5e)\n", s.Name, l.smallShare(), -alpha*alpha*exactLevel(s.N, s.J, alpha)/2)
	}

	fmt.Printf("\nPart 11. One coarse network (cells of %.2f in ln x) solved five ways: E [Hartree]\n", coarseH)
	for _, s := range append([]state{{"1S1/2", 1, -1}}, n2...) {
		r, err := solveAll(s.Name, s.N, s.J)
		if err != nil {
			return nil, nil, fmt.Errorf("%s: %w", s.Name, err)
		}
		fmt.Printf("  %s  reduction %.13f; differences: node %.0e, mesh %.0e, torn %.0e, kronspice MNA (dual) %.0e\n",
			r.Name, r.Reduction, r.Node-r.Reduction, r.Mesh-r.Reduction, r.Torn-r.Reduction, r.MNA-r.Reduction)
		fmt.Printf("         %d nodes, %d branches, %d meshes; cut at %.2f a0 into %d pieces, %d interconnection equation; torn currents %.0e, Tellegen %.0e\n",
			r.Nodes, r.Branches, r.Meshes, r.Cut, r.Pieces, r.Interconnection, r.TornApart, r.Tellegen)
	}

	fmt.Println("\nPart 12. Far from the nucleus: the free line for every total energy W")
	fmt.Println("  W/mc^2   series       shunt         phase lag [mc/h]   Dirac's momentum   |V out/in|")
	show := map[float64]bool{-2: true, -1.2: true, -0.5: true, 0.5: true, 1.2: true, 2: true}
	for i := -30; i <= 30; i++ {
		w := float64(i) / 10
		if math.Abs(math.Abs(w)-1) < 1e-9 {
			continue // band edge: the matched end is a short or an open
		}
		b, err := lineBand(w)
		if err != nil {
			return nil, nil, err
		}
		bands = append(bands, b)
		if show[w] {
			p := fmt.Sprintf("%+.5f", b.Dirac)
			if math.Abs(w) < 1 {
				p = fmt.Sprintf("decay %.5f", b.Dirac)
			}
			fmt.Printf("  %+5.1f    %-10s   %-10s   %+10.5f         %-14s     %.5f\n", w, b.Series, b.Shunt, b.K, p, b.Transmit)
		}
	}
	return diss, bands, nil
}

func writeLadderCSV(dir string, diss [][]float64, bands []band) error {
	var s strings.Builder
	s.WriteString("terms,2S1/2_MHz,2P1/2_MHz,2P3/2_MHz\n")
	for i, r := range diss {
		fmt.Fprintf(&s, "%s,%.3f,%.3f,%.3f\n", coilTerms[i].Name, r[0], r[1], r[2])
	}
	if err := os.WriteFile(filepath.Join(dir, "coil_terms.csv"), []byte(s.String()), 0o644); err != nil {
		return err
	}
	s.Reset()
	s.WriteString("W_mc2,phase_lag_mc_per_h,series,shunt,transmit\n")
	for _, b := range bands {
		fmt.Fprintf(&s, "%.1f,%.6f,%s,%s,%.6f\n", b.W, b.K, b.Series, b.Shunt, b.Transmit)
	}
	return os.WriteFile(filepath.Join(dir, "bands.csv"), []byte(s.String()), 0o644)
}
