// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Figure data for layer 8 (paper Fig. 11), written by -netdata DIR and read
// by viz/plot_network.py. The runs repeat runNetwork's integrations (same
// step h = 0.005, same starts), so the chron statistics drawn are the ones
// printed in run_output_network.txt.

package main

import (
	"fmt"
	"math"
	"os"
	"path/filepath"
	"strings"
)

// dipoleRun integrates q by RK4 with step h to tEnd, as Stat does, and
// returns D after tSkip sampled every `every` steps plus the statistics of
// the full series.
func (q Net) dipoleRun(tEnd, h, tSkip float64, every int) (t, d []float64, st NetStat) {
	q.prepare()
	n := q.N
	y := append(append([]float64(nil), q.I0...), q.W0...)
	w := make([]float64, 10*n)
	steps := int(math.Round(tEnd / h))
	var full []float64
	for s := 1; s <= steps; s++ {
		q.netRK4(float64(s-1)*h, y, h, w)
		if float64(s)*h < tSkip {
			continue
		}
		var m float64
		for k := 0; k < n; k++ {
			m += y[k]
		}
		m /= float64(n)
		full = append(full, m)
		if s%every == 0 {
			t, d = append(t, float64(s)*h), append(d, m)
		}
	}
	st = dipoleStats(full, h)
	for i := range st.RevT {
		st.RevT[i] += tSkip
	}
	return t, d, st
}

func writeNetCSV(path string, head string, rows [][]float64) error {
	var b strings.Builder
	b.WriteString(head + "\n")
	for _, r := range rows {
		for i, x := range r {
			if i > 0 {
				b.WriteByte(',')
			}
			fmt.Fprintf(&b, "%.6g", x)
		}
		b.WriteByte('\n')
	}
	return os.WriteFile(path, []byte(b.String()), 0o644)
}

// writeNetworkData writes net_modes.csv, net_traces.csv, net_slow.csv and
// net_chrons.csv to dir.
func writeNetworkData(dir string) error {
	if err := os.MkdirAll(dir, 0o755); err != nil {
		return err
	}
	// (a) growth rate of the modes that make the disks differ.
	var modes [][]float64
	for n := 2; n <= 12; n++ {
		modes = append(modes, []float64{float64(n), NewNet(n, false).MaxGrowth(), NewNet(n, true).MaxGrowth()})
	}
	if err := writeNetCSV(filepath.Join(dir, "net_modes.csv"), "N,ring,all", modes); err != nil {
		return err
	}
	// (b) D(t): ring N = 5 (reverses), all-to-all N = 4 (locks),
	// heterogeneous ring N = 4, δ 0.5 (short transitions).
	het := func() Net {
		q := NewNet(4, false)
		for k := range q.G {
			q.G[k] = 1 + 0.5*math.Cos(2*math.Pi*float64(k)/4)
		}
		return q
	}
	const h = 0.005
	t, d5, _ := NewNet(5, false).dipoleRun(1500, h, 0, 10)
	_, d4, _ := NewNet(4, true).dipoleRun(1500, h, 0, 10)
	_, dh, _ := het().dipoleRun(1500, h, 0, 10)
	var tr [][]float64
	for i := range t {
		tr = append(tr, []float64{t[i], d5[i], d4[i], dh[i]})
	}
	if err := writeNetCSV(filepath.Join(dir, "net_traces.csv"), "t,ring5,all4,het4", tr); err != nil {
		return err
	}
	// (c), (d): heterogeneous ring under the slow drive, and chron lengths.
	var slow, chrons [][]float64
	for ci, c := range []struct{ a, per float64 }{{0, 0}, {0.5, 30000}, {0.7, 30000}} {
		q := het()
		q.SlowA, q.SlowP = c.a, c.per
		tEnd := 180000.0
		if c.a == 0 {
			tEnd = 20000 // the unforced statistics row
		}
		ts, ds, st := q.dipoleRun(tEnd, h, 100, 1000)
		if c.a == 0.7 {
			for i := range ts {
				slow = append(slow, []float64{ts[i], ds[i], 1 + c.a*math.Sin(2*math.Pi*ts[i]/c.per)})
			}
		}
		for i := 1; i < len(st.RevT); i++ {
			mid := (st.RevT[i] + st.RevT[i-1]) / 2
			ph := 0.0
			if c.per > 0 {
				ph = math.Sin(2 * math.Pi * mid / c.per)
			}
			chrons = append(chrons, []float64{float64(ci), c.a, (st.RevT[i] - st.RevT[i-1]) / st.Mean, ph})
		}
		fmt.Printf("  netdata: a %.1f: %d reversals, mean %.2f, longest/mean %.1f\n", c.a, st.Reversals, st.Mean, st.LongRatio)
	}
	if err := writeNetCSV(filepath.Join(dir, "net_slow.csv"), "t,D,drive", slow); err != nil {
		return err
	}
	return writeNetCSV(filepath.Join(dir, "net_chrons.csv"), "case,a,length_over_mean,sin_phase", chrons)
}
