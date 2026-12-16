// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"encoding/csv"
	"fmt"
	"math"
	"os"
	"path/filepath"
)

// FDA's load-matched stage B (2026-12-16): as the coil load rises, the
// loaded generator drags the shaft harder every turn, and the repelling
// stage is set to repel harder to match it. For each load three runs:
//
//   - B off;
//   - B matched: the large rings with the spacing set so that B's peak
//     repelling torque equals A's drag at that load (6·W_B(g) = |T_A|);
//   - B maximum: the large rings at the smallest spacing, 1 mm.
//
// Each run's torques are folded onto one pole pitch (60°) so A, B and
// their sum can be read against the angle from like poles facing.

var matchLoads = []float64{3000, 2000, 1000, 500}

// matchGap is the spacing at which large B's peak torque 6·W_B equals tq.
func matchGap(d Design, tq float64) float64 {
	d.BOn = true
	k := PP / d.RB
	w0 := d.WBAt(0)
	return math.Log(6*w0/tq) / k
}

func largeB(d Design, g float64) Design {
	d.BOn, d.RB, d.LB, d.TB, d.GB = true, 0.06, 0.05, 0.012, g
	return d
}

// fold bins a torque series against the angle from like poles facing,
// θ − φ_B mod 60°, into nb bins over (−30°, 30°].
func fold(r Result, d Design, y []float64, nb int) []float64 {
	s := make([]float64, nb)
	n := make([]float64, nb)
	pitch := 2 * math.Pi / PP
	for k := range r.Theta {
		x := math.Mod(r.Theta[k]-d.PhiB+pitch/2, pitch)
		if x < 0 {
			x += pitch
		}
		i := int(x / pitch * float64(nb))
		if i >= nb {
			i = nb - 1
		}
		s[i] += y[k]
		n[i]++
	}
	for i := range s {
		if n[i] > 0 {
			s[i] /= n[i]
		} else {
			s[i] = math.NaN() // no sample fell in this bin
		}
	}
	return s
}

// runRetry runs the cases at the report's stepping and runs again, at
// 25 % and 50 % more steps per cycle, any case whose Newton solve failed
// partway (an engine limit met on some step sizes; the retry is recorded
// in the case name).
func runRetry(cs []Case) {
	runAll(cs, DefaultRun())
	for _, f := range []int{500, 600} {
		var idx []int
		var re []Case
		for i, c := range cs {
			if c.Err != nil {
				idx = append(idx, i)
				re = append(re, c)
			}
		}
		if len(re) == 0 {
			return
		}
		rs := DefaultRun()
		rs.PerCycle = f
		runAll(re, rs)
		for j, i := range idx {
			if re[j].Err == nil {
				re[j].Name += fmt.Sprintf(" [%d/cycle]", f)
			}
			cs[i] = re[j]
		}
	}
}

func runMatch(out string) error {
	var off []Case
	for _, rl := range matchLoads {
		d := Default()
		d.RL, d.BOn = rl, false
		off = append(off, Case{Group: "match", Name: fmt.Sprintf("load %g Ω, B off", rl), D: d})
	}
	runRetry(off)
	var on []Case
	for _, c := range off {
		if c.Err != nil {
			return fmt.Errorf("%s: %w", c.Name, c.Err)
		}
		g := matchGap(largeB(c.D, 0), math.Abs(c.R.TA))
		rl := c.D.RL
		on = append(on,
			Case{Group: "match", Name: fmt.Sprintf("load %g Ω, B matched %.1f mm", rl, g*1e3), D: largeB(c.D, g)},
			Case{Group: "match", Name: fmt.Sprintf("load %g Ω, B maximum 1 mm", rl), D: largeB(c.D, 1e-3)})
	}
	runRetry(on)
	all := append(off, on...)
	fmt.Println("\n== load-matched stage B ==")
	printCases(all)
	fmt.Printf("\n%-36s %10s %10s %10s %10s %10s %10s\n", "", "T_A N·m", "T_B N·m", "T_A+T_B", "B peak", "Pin W", "Pout W")
	for _, c := range all {
		if c.Err != nil {
			fmt.Printf("%-36s error: %v\n", c.Name, c.Err)
			continue
		}
		r := c.R
		fmt.Printf("%-36s %10.4f %10.4f %10.4f %10.2f %10.2f %10.2f\n", c.Name, r.TA, r.TB, r.TA+r.TB, r.TBPeak, r.Pin, r.Pout)
	}
	if err := writeCSV(filepath.Join(out, "loadmatch.csv"), all); err != nil {
		return err
	}
	// torque against angle, one pole pitch, for every run
	f, err := os.Create(filepath.Join(out, "loadmatch_angle.csv"))
	if err != nil {
		return err
	}
	defer f.Close()
	w := csv.NewWriter(f)
	_ = w.Write([]string{"case", "angle_deg", "TA_Nm", "TB_Nm", "TA_plus_TB_Nm", "TMotor_Nm"})
	const nb = 60
	for _, c := range all {
		if c.Err != nil {
			continue
		}
		ta := fold(c.R, c.D, c.R.TAw, nb)
		tb := fold(c.R, c.D, c.R.TBw, nb)
		tm := fold(c.R, c.D, c.R.TMw, nb)
		for i := 0; i < nb; i++ {
			a := -30 + 60*(float64(i)+0.5)/nb
			_ = w.Write([]string{c.Name, fmt.Sprintf("%.2f", a), fmt.Sprintf("%.6g", ta[i]), fmt.Sprintf("%.6g", tb[i]),
				fmt.Sprintf("%.6g", ta[i]+tb[i]), fmt.Sprintf("%.6g", tm[i])})
		}
	}
	w.Flush()
	return w.Error()
}
