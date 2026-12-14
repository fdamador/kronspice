// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Figure data for layer 9 (paper Fig. 12), written by -magdata DIR and read
// by viz/plot_magnets.py. The runs are runMagnets' (RK4, dt 0.01, t = 5000,
// started from zero current), so the counts drawn are those of
// run_output_magnets.txt.

package main

import (
	"fmt"
	"path/filepath"
)

func writeMagnetData(dir string) error {
	// (a) Start from zero current.
	var rows [][]float64
	var cols []Trace
	for _, m := range []float64{0, 1e-4, 1e-2, 0.1} {
		cols = append(cols, withMagnets(m, m).RunRK4(60, 0.01))
	}
	for k := range cols[0].T {
		if k%5 != 0 {
			continue
		}
		r := []float64{cols[0].T[k]}
		for _, c := range cols {
			r = append(r, c.I1[k])
		}
		rows = append(rows, r)
	}
	if err := writeNetCSV(filepath.Join(dir, "mag_start.csv"), "t,I1_m0,I1_m1e-4,I1_m0.01,I1_m0.1", rows); err != nil {
		return err
	}

	// (b) Reversals and regularity against magnet strength.
	rows = nil
	for _, m := range []float64{1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 1} {
		a := withMagnets(m, m).magStat(5000, 0.01, 50)
		o := withMagnets(m, -m).magStat(5000, 0.01, 50)
		rows = append(rows, []float64{m, float64(a.rev), a.cv, float64(o.rev), o.cv, o.minInt})
	}
	r0 := Rikitake().magStat(5000, 0.01, 50)
	rows = append(rows, []float64{0, float64(r0.rev), r0.cv, float64(r0.rev), r0.cv, r0.minInt})
	if err := writeNetCSV(filepath.Join(dir, "mag_sweep.csv"), "mag,rev_aiding,cv_aiding,rev_opposed,cv_opposed,minint_opposed", rows); err != nil {
		return err
	}

	// (c) Speed difference A(t).
	ts := []Trace{Rikitake().RunRK4(600, 0.01), withMagnets(0.1, 0.1).RunRK4(600, 0.01), withMagnets(0.1, -0.1).RunRK4(600, 0.01)}
	rows = nil
	for k := range ts[0].T {
		if k%20 != 0 {
			continue
		}
		r := []float64{ts[0].T[k]}
		for _, c := range ts {
			r = append(r, c.W1[k]-c.W2[k])
		}
		rows = append(rows, r)
	}
	if err := writeNetCSV(filepath.Join(dir, "mag_A.csv"), "t,A_none,A_aiding0.1,A_opposed0.1", rows); err != nil {
		return err
	}

	// (d), (e) Starter magnets slid away at t_off (τ = 1).
	rows = nil
	for _, sgn := range []float64{1, -1} {
		for _, m := range []float64{0.01, 0.03, 0.1, 1} {
			for _, off := range []float64{3, 5, 10, 15, 20, 25, 35, 50, 75, 100} {
				p := withMagnets(m, sgn*m)
				p.MagOff, p.MagTau = off, 1
				s := p.magStat(5000, 0.01, off+50)
				rows = append(rows, []float64{sgn, m, off, float64(s.rev), s.aSkip, s.cv})
			}
		}
	}
	if err := writeNetCSV(filepath.Join(dir, "mag_starter.csv"), "sign,mag,t_off,rev,A_left,cv", rows); err != nil {
		return err
	}
	fmt.Printf("magdata: Rikitake %d reversals; files in %s\n", r0.rev, dir)
	return nil
}
