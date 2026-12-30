// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command dirac_1928 checks P. A. M. Dirac's "The Quantum Theory of the
// Electron" (Proc. R. Soc. A 117, 610, 1928) equation by equation: the matrix
// algebra, Lorentz invariance, the magnetic moment, spin ½, the radial
// equations and the first-order hydrogen levels, then solves the radial
// equations as a Kron ladder circuit. Standard physics.
package main

import (
	"flag"
	"fmt"
	"log"
	"math"
	"os"
	"path/filepath"
)

func main() {
	viz := flag.String("viz", "", "directory for the CSV files of the figures")
	flag.Parse()

	fmt.Println("Part 1. The matrices (pp. 613-615)")
	fmt.Printf("  eq. (6)  alpha_mu^2 = 1, anticommuting: defect %.1e\n", cliffordDefect(alphas()))
	fmt.Printf("  eq. (10) the gammas obey the same rule:  defect %.1e\n", cliffordDefect(gammas()))
	fmt.Printf("  p. 614   rho = sigma with rows and columns 2, 3 swapped: defect %.1e\n", swapDefect())

	fmt.Println("\nPart 2. Lorentz invariance (pp. 615-617), boost along x1")
	fmt.Println("  rapidity   v/c      primed algebra   S g' S^-1 = g   |S^+ S - 1|")
	for _, eta := range []float64{0.1, 1, 3} {
		c, r, u := boost(eta)
		fmt.Printf("  %5.1f    %.5f     %.1e          %.1e         %.3g\n", eta, math.Tanh(eta), c, r, u)
	}

	fmt.Println("\nPart 3. The operator equations, acting on a random polynomial 4-spinor")
	for _, c := range operatorChecks(1) {
		fmt.Printf("  %-5s p. %s  defect %.1e  %s\n", c.Eq, c.Page, c.Defect, c.Claim)
	}
	fmt.Printf("  p. 620: m^2 is not conserved: |[m^2, F] psi|/|psi| = %.1f (not zero)\n", orbitalNotConserved(1))

	fmt.Println("\nPart 4. Counting states (p. 618)")
	for n := 1; n <= 4; n++ {
		s, d := stateCount(n)
		fmt.Printf("  n = %d: Schroedinger %2d, Dirac %2d\n", n, s, d)
	}

	fmt.Println("\nPart 5. Eq. (27) from eq. (26): relative difference of the spin terms")
	fmt.Println("  r [h/mc]   j    as printed   corrected   printed (27) from (26) with + sign")
	for _, r := range []float64{0.5, 20, 137} {
		for _, j := range []int{-2, 1} {
			p, c, f := eq27Defects(r, j)
			fmt.Printf("  %6.1f    %2d    %8.3f     %.1e     %.1e\n", r, j, p, c, f)
		}
	}

	fmt.Println("\nPart 6. Hydrogen: eq. (1) + (28)/(28') against the exact solution [MHz from -a^2/2n^2, infinite proton mass]")
	fmt.Println("  level     Dirac j   eq. (1)       + (28)        exact        difference   point term at r = 0")
	rows := levels(3)
	for _, r := range rows {
		fmt.Printf("  %d%s%d/2     %2d   %11.2f  %11.2f  %11.2f  %11.3f  %11.3f\n", r.N, string("SPDF"[r.L]), r.TwoJ, r.J, r.Gordon, r.FirstOrder, r.Dirac, r.Miss, r.Contact)
	}
	fs := split(diracLevel(2, -2), diracLevel(2, 1))
	kg := split(gordonLevel(2, 1), gordonLevel(2, 0))
	s32, _ := spinShift(2, -2)
	s12, _ := spinShift(2, 1)
	fmt.Printf("  n = 2 splitting: eq. (1) %.1f MHz, Dirac %.1f MHz (ratio %.3f), QED %.2f MHz\n", kg, fs, kg/fs, fsQED)
	fmt.Printf("  2P3/2 - 2P1/2 from (28), (28'): %+.1f MHz; with the sign (27) prints: %+.1f MHz\n", split(s32, s12), -split(s32, s12))
	fmt.Printf("  2S1/2 - 2P1/2: Dirac %.3f MHz, measured %.3f MHz\n", split(diracLevel(2, -1), diracLevel(2, 1)), lambMHz)

	fmt.Println("\nPart 7. The rejected half (pp. 612, 618): share of an electron at rest found")
	fmt.Println("        in negative-energy states after a sudden momentum kick q")
	for _, q := range []float64{alpha, 0.1, 1, 10} {
		fmt.Printf("  q = %8.5f mc: %.3e\n", q, negativeShare(q))
	}

	fmt.Println("\nPart 8. The modern account: Chong, Quantum Mechanics III, section 5.2 (LibreTexts)")
	fmt.Println("  k/mc    |u_k'v_k| as in (5.2.34)    |u_k'v_-k|    v/c")
	for _, k := range []float64{alpha, 0.1, 1, 10} {
		p, m := [3]float64{0, 0, k}, [3]float64{0, 0, -k}
		fmt.Printf("  %8.5f    %.5f                %.1e       %.5f\n", k, spinorOverlap(p, m), spinorOverlap(p, p), k/math.Hypot(1, k))
	}
	fmt.Printf("  (5.2.15), (5.2.16) at p = 1, c = 3: defect %.2f as printed, %.1e with the factor c\n", eq15Defect(1, 3, 0), eq15Defect(1, 3, 1))

	diss, bands, err := ladderParts()
	if err != nil {
		log.Fatal(err)
	}

	if *viz != "" {
		if err := writeCSV(*viz, rows); err != nil {
			log.Fatal(err)
		}
		if err := writeLadderCSV(*viz, diss, bands); err != nil {
			log.Fatal(err)
		}
	}
}

func split(a, b float64) float64 { return (a - b) * mc2Hz / 1e6 }

func writeCSV(dir string, rows []levelRow) error {
	f, err := os.Create(filepath.Join(dir, "levels.csv"))
	if err != nil {
		return err
	}
	defer f.Close()
	fmt.Fprintln(f, "n,j,l,two_J,gordon_MHz,first_order_MHz,dirac_MHz,contact_MHz")
	for _, r := range rows {
		fmt.Fprintf(f, "%d,%d,%d,%d,%.4f,%.4f,%.4f,%.4f\n", r.N, r.J, r.L, r.TwoJ, r.Gordon, r.FirstOrder, r.Dirac, r.Contact)
	}
	return f.Close()
}
