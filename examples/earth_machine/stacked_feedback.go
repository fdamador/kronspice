// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Stacked homopolars with feedback coils (user request, 2026-12-24): can the
// stacked design of stacked.go be made to reverse?
//
// Stacked, the field locks to one polarity for two reasons, both from the
// geometry:
//
//   - each coil's stray field threads its own disk (KS): the disks feel
//     different back torques KS·M·Iᵢ², so the speed difference A = ω1 − ω2
//     that Rikitake's chaos rests on drains away;
//   - the two coils share flux (KM): even with A held, a coil–coil coupling
//     above about 0.03 of L damps the oscillation that carries the field
//     through zero (measured here with KS removed: KM 0.03 reverses 318
//     times in t = 5000, 0.04 never).
//
// A feedback coil around each disk, in series with that disk's own loop and
// wound against the stray field (K = −KS in Params; the side-by-side
// feedback coil of task 4c with the opposite sign), cancels the first: both
// disks then feel the same back torque M·I1·I2 and A is conserved again. It
// does nothing to the second, so the field reverses only where the coils sit
// far enough apart for KM to fall below the threshold: from a gap of about
// 3 disk radii. The feedback coil adds no energy: its EMF and torque are the
// same speed-voltage pair as every other winding (ω·G·i), so the drives pay
// for all of it, as the ledger shows.

package main

import (
	"fmt"
	"path/filepath"
)

// StackedFeedback is the stacked machine at a gap with bucking feedback
// coils of strength k (in units of KS: k = −1 cancels the stray field).
func StackedFeedback(gap, k float64) Params {
	p := StackedRikitake(gap)
	p.K = k * p.KS
	return p
}

// FeedbackRow is one gap and coil strength of the study.
type FeedbackRow struct {
	Gap, KS, KM, K float64 // K in units of KS
	Reversals      int
	Mean, CV       float64
	AEnd           float64 // A = ω1 − ω2 at the end of the run
}

// FeedbackStudy runs RK4 statistics (t = tEnd, μ = 1, A = 1) for every gap
// and coil strength.
func FeedbackStudy(gaps, ks []float64, tEnd float64) []FeedbackRow {
	var out []FeedbackRow
	for _, g := range gaps {
		for _, k := range ks {
			p := StackedFeedback(g, k)
			r := p.StatRun(tEnd, 0.002, 200, 1e-2)
			m, cv, _ := meanCV(r.Intervals)
			tr := p.RunRK4(1000, 0.5)
			n := len(tr.T) - 1
			out = append(out, FeedbackRow{Gap: g, KS: p.KS, KM: p.KM, K: k, Reversals: len(r.Rev), Mean: m, CV: cv,
				AEnd: tr.W1[n] - tr.W2[n]})
		}
	}
	return out
}

// FeedbackGap is the gap of the circuit run [disk radii].
const FeedbackGap = 4.0

func runStackedFeedback() error {
	fmt.Println("Stacked homopolars with feedback coils — a coil round each disk, in its own loop, wound against the stray field")
	fmt.Println("  why stacking locks: the stray self-field KS drains A = ω1 − ω2, and the coils' shared flux KM damps the swing")
	fmt.Println("  through zero; with KS removed, the coil–coil coupling alone (A held at 1, RK4, t = 5000):")
	for _, km := range []float64{0, 0.02, 0.03, 0.04, 0.1} {
		p := Rikitake()
		p.Stacked, p.KM = true, km
		r := p.StatRun(5000, 0.002, 200, 1e-2)
		fmt.Printf("    KM = %.2f: %d reversals\n", km, len(r.Rev))
	}
	fmt.Println("  feedback coil K (in units of KS; −1 cancels the stray field), RK4, μ = 1, A = 1, t = 20 000:")
	fmt.Println("    gap [r_o]   KS      KM      K      reversals  mean interval  CV     A at t = 1000")
	for _, r := range FeedbackStudy([]float64{StackedGapHomopolar, 2, 3, 4, 6}, []float64{0, -1}, 20000) {
		fmt.Printf("    %-9.2f   %.4f  %.4f  %+.1f   %5d      %8.2f       %.2f   %.3f\n",
			r.Gap, r.KS, r.KM, r.K, r.Reversals, r.Mean, r.CV, r.AEnd)
	}
	fmt.Println("  the bucking coil holds A at 1 at every gap, but the field reverses only from about 3 r_o, where KM < 0.03;")
	fmt.Println("  the statistics are then Rikitake's (side by side: mean ≈ 13–14, CV ≈ 1).")

	p := StackedFeedback(FeedbackGap, -1)
	tr, mis, err := p.RunCircuit(500, 0.01)
	if err != nil {
		return err
	}
	ref := p.RunRK4(500, 0.01)
	rc, rr := Reversals(tr, 0, 1e-2), Reversals(ref, 0, 1e-2)
	in, heat, ds, res := p.Books(tr)
	fmt.Printf("  kronspice circuit at gap %.0f r_o (KS %.4f, KM %.4f, K = −KS), t = 500: %d field flips (RK4 %d)\n",
		FeedbackGap, p.KS, p.KM, len(rc), len(rr))
	if len(rc) > 0 && len(rr) > 0 {
		fmt.Printf("    first flips at t = %.2f, %.2f, %.2f (RK4 %.2f, %.2f, %.2f); later ones part, as two runs of a chaotic machine do\n",
			at(rc, 0), at(rc, 1), at(rc, 2), at(rr, 0), at(rr, 1), at(rr, 2))
	}
	fmt.Printf("    ledger: drives %.2f = heat %.2f + Δstored %.3f, residual %.2g; engine mismatch %.1g\n", in, heat, ds, res, mis)
	fmt.Println("  the feedback coils add no input: their EMF and torque are one speed-voltage pair, paid by the drives.")
	fmt.Println()
	return nil
}

func at(x []float64, i int) float64 {
	if i < len(x) {
		return x[i]
	}
	return 0
}

// writeFeedbackData writes the circuit run (bucking coils, gap 4 r_o) beside
// the stacked machine without coils, for fig13 (viz/plot_stacked_feedback.py).
func writeFeedbackData(dir string) error {
	p := StackedFeedback(FeedbackGap, -1)
	tr, _, err := p.RunCircuit(500, 0.01)
	if err != nil {
		return err
	}
	q := StackedFeedback(FeedbackGap, 0).RunRK4(500, 0.01)
	var rows [][]float64
	for k := range tr.T {
		j := int(tr.T[k]/0.01 + 0.5)
		if j >= len(q.T) || (k > 0 && j == int(tr.T[k-1]/0.01+0.5)) {
			continue
		}
		rows = append(rows, []float64{tr.T[k], tr.I1[k], tr.I2[k], tr.W1[k] - tr.W2[k], q.I1[j], q.W1[j] - q.W2[j]})
	}
	if err := writeCSV(filepath.Join(dir, "stacked_feedback.csv"), "t,I1_fb,I2_fb,A_fb,I1_nofb,A_nofb", rows); err != nil {
		return err
	}
	var st [][]float64
	for _, r := range FeedbackStudy([]float64{StackedGapHomopolar, 1, 1.5, 2, 2.5, 3, 4, 6}, []float64{0, -1}, 5000) {
		st = append(st, []float64{r.Gap, r.KS, r.KM, r.K, float64(r.Reversals), r.Mean, r.CV})
	}
	return writeCSV(filepath.Join(dir, "stacked_feedback_study.csv"), "gap,KS,KM,K,reversals,mean,cv", st)
}
