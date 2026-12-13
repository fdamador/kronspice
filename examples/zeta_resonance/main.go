// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command zeta_resonance puts the nontrivial zeros of the Riemann zeta
// function on circuits, as resonances, and asks what a circuit can and
// cannot say about them. It is standard mathematics: nothing here is a
// physical claim, and nothing here tests the Riemann hypothesis.
//
// Part 1 computes the zeros from scratch: ζ by Euler–Maclaurin, the
// Riemann–Siegel θ by its Stirling series, Hardy's Z(t) = e^{iθ}ζ(½+it)
// real on the critical line, zeros at its sign changes. Checked against
// A. M. Odlyzko's tables (first ten zeros, N(100) = 29, N(1000) = 649).
//
// Part 2 builds an LC ladder whose resonances are the first 50 zeros
// (Kron's eigenvalue networks, Phys. Rev. 67, 39, 1945: an eigenvalue is
// a resonance of the network): a Lanczos inverse step turns the zeros into
// a Jacobi matrix, the Jacobi matrix into capacitors and inductors, and
// kronspice's AC analysis finds the resonances again. Any list of real
// numbers can be put on a ladder this way, so the ladder carries the
// zeros; it does not explain or constrain them.
//
// Part 3 is what a circuit does say. The zeros' spacings follow the GUE
// statistics of complex Hermitian random matrices (Montgomery 1973,
// Odlyzko 1987), the class without time-reversal symmetry. A network of
// L and C is reciprocal, its node matrix real symmetric (GOE); a network
// that matches the zeros' statistics needs a non-reciprocal element. With
// gyrators, random networks move from GOE to GUE, the class of the
// zeros. That is the circuit form of the Hilbert–Pólya / Berry–Keating
// remark: an operator whose eigenvalues are the zeros, if one exists,
// cannot be time-reversal invariant.
//
//	go run ./examples/zeta_resonance [-quick]
package main

import (
	"flag"
	"fmt"
	"log"
	"math"
	"os"
	"path/filepath"
	"strings"
)

func main() {
	quick := flag.Bool("quick", false, "short runs (tests, smoke checks)")
	out := flag.String("out", filepath.Join("examples", "zeta_resonance"), "directory for data/ and netlists/")
	flag.Parse()
	if err := run(os.Stdout, *out, *quick); err != nil {
		log.Fatal(err)
	}
}

// Sizes of the runs.
type sizes struct {
	T        float64 // zeros up to this height
	Ladder   int     // zeros on the ladder
	Nodes    int     // nodes per random network
	Seeds    int     // random networks per class
	ACPoints int     // points per decade in the resonance sweep
}

func runSizes(quick bool) sizes {
	if quick {
		return sizes{T: 1000, Ladder: 20, Nodes: 80, Seeds: 3, ACPoints: 2000}
	}
	return sizes{T: 3000, Ladder: 50, Nodes: 200, Seeds: 12, ACPoints: 4000}
}

func run(w *os.File, dir string, quick bool) error {
	sz := runSizes(quick)
	p := func(format string, a ...any) { fmt.Fprintf(w, format, a...) }
	if err := os.MkdirAll(filepath.Join(dir, "data"), 0o755); err != nil {
		return err
	}
	if err := os.MkdirAll(filepath.Join(dir, "netlists"), 0o755); err != nil {
		return err
	}

	p("Riemann zeta zeros as circuit resonances (kronspice)\n\n")

	// Part 1.
	p("Part 1. The zeros, from Hardy's Z(t) = e^{iθ(t)} ζ(½ + it)\n")
	z := ZerosUpTo(sz.T, 0.05)
	worst := 0.0
	for i, o := range Odlyzko10 {
		worst = math.Max(worst, math.Abs(z[i]-o))
	}
	count := func(t float64) int {
		n := 0
		for _, x := range z {
			if x < t {
				n++
			}
		}
		return n
	}
	p("  %d zeros with 10 < t < %g; first ten against Odlyzko's tables: worst |Δt| = %.1e\n", len(z), sz.T, worst)
	p("  N(100) = %d (29), N(1000) = %d (649); N(T) − (θ(T)/π + 1) at T = %g: %+.3f (S(T), |S| < 1 here)\n",
		count(100), count(1000), sz.T, float64(len(z))-SmoothCount(sz.T))
	for i := 0; i < 5; i++ {
		p("    ρ_%d = ½ + %.12fi\n", i+1, z[i])
	}
	var zc strings.Builder
	zc.WriteString("n,t\n")
	for i, x := range z {
		fmt.Fprintf(&zc, "%d,%.15g\n", i+1, x)
	}
	if err := os.WriteFile(filepath.Join(dir, "data", "zeros.csv"), []byte(zc.String()), 0o644); err != nil {
		return err
	}
	var hz [][]float64
	for t := 10.0; t <= 60.0001; t += 0.02 {
		hz = append(hz, []float64{t, HardyZ(t)})
	}
	if err := writeCSV(dir, "hardy_z.csv", "t,Z", hz); err != nil {
		return err
	}

	// Part 2.
	p("\nPart 2. An LC ladder whose resonances are the first %d zeros\n", sz.Ladder)
	l := NewLadder(z[:sz.Ladder], 1e-6, 1e3, 1e6)
	p("  Lanczos inverse step: Jacobi matrix a_1..a_%d = %.3f, %.3f, … ; b = %.3f, %.3f, …\n", sz.Ladder, l.A[0], l.A[1], l.B[0], l.B[1])
	p("  shift %g; C = 1 µF per node; series L %.3g–%.3g H, ground L %.3g–%.3g H; resonances %.1f–%.1f Hz, Q = 1e6\n",
		l.Shift, minOf(l.LSeries), maxOf(l.LSeries), minOf(l.LGround), maxOf(l.LGround),
		l.Omega(0)/(2*math.Pi), l.Omega(sz.Ladder-1)/(2*math.Pi))
	me := l.MatrixEigen()
	wm := 0.0
	for i := range me {
		wm = math.Max(wm, math.Abs(me[i]-l.Lambda[i]))
	}
	p("  the network's own matrix (Sturm bisection) gives the zeros back to %.1e\n", wm)
	res, freq, zin, err := l.ResonancesAndSweep(sz.ACPoints)
	if err != nil {
		return err
	}
	var acRows, resRows, elRows [][]float64
	for i, f := range freq {
		acRows = append(acRows, []float64{f, real(zin[i]), imag(zin[i])})
	}
	for i := range l.Lambda {
		h := math.NaN()
		if i < len(res) {
			h = res[i]
		}
		resRows = append(resRows, []float64{float64(i + 1), l.Lambda[i], me[i], h, l.Omega(i) / (2 * math.Pi)})
		b, ls := 0.0, 0.0
		if i < len(l.B) {
			b, ls = l.B[i], l.LSeries[i]
		}
		elRows = append(elRows, []float64{float64(i + 1), l.A[i], b, ls, l.LGround[i]})
	}
	for _, w := range []struct {
		name, head string
		rows       [][]float64
	}{
		{"ladder_ac.csv", "f_Hz,Z_re,Z_im", acRows},
		{"ladder_resonances.csv", "k,zero,matrix,ac,f_Hz", resRows},
		{"ladder_elements.csv", "i,a,b,L_series_H,L_ground_H", elRows},
	} {
		if err := writeCSV(dir, w.name, w.head, w.rows); err != nil {
			return err
		}
	}
	wa := 0.0
	for i := range res {
		if i < len(l.Lambda) {
			wa = math.Max(wa, math.Abs(res[i]-l.Lambda[i]))
		}
	}
	p("  kronspice AC (driving point n1, 1 A): %d resonances found, mapped back to heights within %.1e of the zeros\n", len(res), wa)
	rnd := make([]float64, sz.Ladder)
	for i := range rnd {
		rnd[i] = 14 + 3*float64(i) + math.Sin(float64(7*i)) // any distinct reals
	}
	lr := NewLadder(rnd, 1e-6, 1e3, 1e6)
	wr := 0.0
	for i, v := range lr.MatrixEigen() {
		wr = math.Max(wr, math.Abs(v-rnd[i]))
	}
	p("  control: the same construction carries an arbitrary list of %d reals to %.1e; the ladder holds any\n", sz.Ladder, wr)
	p("  spectrum, so it encodes the zeros without explaining them, and says nothing about the hypothesis\n")
	c, err := l.Circuit()
	if err != nil {
		return err
	}
	f, err := os.Create(filepath.Join(dir, "netlists", "zeta_ladder.cir"))
	if err != nil {
		return err
	}
	if err := c.WriteNetlist(f, fmt.Sprintf(".ac dec %d %.6g %.6g", sz.ACPoints, 0.97*l.Omega(0)/(2*math.Pi), 1.03*l.Omega(sz.Ladder-1)/(2*math.Pi))); err != nil {
		f.Close()
		return err
	}
	if err := f.Close(); err != nil {
		return err
	}

	// Part 3.
	p("\nPart 3. Spacing statistics: zeros, reciprocal networks, networks with gyrators\n")
	p("  mean spacing ratio ⟨r̃⟩ (Atas et al. 2013): Poisson %.4f, GOE %.4f, GUE %.4f\n", RatioPoisson, RatioGOE, RatioGUE)
	lo, hi := zerosIn(z, 10, sz.T/3), zerosIn(z, sz.T/3, sz.T)
	p("  zeros, t < %.0f: ⟨r̃⟩ = %.4f ± %.4f (%d zeros)\n", sz.T/3, MeanRatio(lo), ratioErr(lo), len(lo))
	p("  zeros, %.0f < t < %.0f: ⟨r̃⟩ = %.4f ± %.4f (%d zeros)\n", sz.T/3, sz.T, MeanRatio(hi), ratioErr(hi), len(hi))
	s := UnfoldedSpacings(z)
	var sRows, rRows, sumRows [][]float64
	for _, v := range s {
		sRows = append(sRows, []float64{v})
	}
	if err := writeCSV(dir, "spacings_zeros.csv", "s", sRows); err != nil {
		return err
	}
	// ratio sets: 0 zeros (low), 1 zeros (high), 2 reciprocal networks, 3 networks with gyrators
	for set, lev := range [][]float64{lo, hi} {
		for _, r := range ratios(lev) {
			rRows = append(rRows, []float64{float64(set), r})
		}
		m, e := meanErr(ratios(lev))
		sumRows = append(sumRows, []float64{float64(set), m, e, float64(len(ratios(lev)))})
	}
	p("  zeros, all %d spacings unfolded by θ(t)/π: Kolmogorov–Smirnov distance to Poisson %.3f, GOE %.3f, GUE %.3f\n",
		len(s), KS(s, CDFPoisson), KS(s, CDFGOE), KS(s, CDFGUE))
	p("  (GUE is nearest but not exact: low zeros differ from the GUE limit by finite-height corrections\n")
	p("   that vanish only slowly; E. Bogomolny et al., J. Phys. A 39, 10743, 2006)\n")
	for _, g := range []float64{0, 3} {
		var rs []float64
		for seed := uint64(1); seed <= uint64(sz.Seeds); seed++ {
			fr := RandomNetwork(sz.Nodes, 0.1, g, seed).Frequencies()
			m := len(fr)
			rs = append(rs, ratios(fr[m/5:4*m/5])...)
		}
		mean, e := meanErr(rs)
		set := 2.0
		if g > 0 {
			set = 3
		}
		for _, r := range rs {
			rRows = append(rRows, []float64{set, r})
		}
		sumRows = append(sumRows, []float64{set, mean, e, float64(len(rs))})
		kind := "reciprocal L, C"
		if g > 0 {
			kind = fmt.Sprintf("L, C + gyrators (g up to %g·ω̄C)", g)
		}
		p("  %d random networks of %d nodes, %s: ⟨r̃⟩ = %.4f ± %.4f (%d ratios, central 60%% of each spectrum)\n",
			sz.Seeds, sz.Nodes, kind, mean, e, len(rs))
	}
	if err := writeCSV(dir, "ratios.csv", "set,r", rRows); err != nil {
		return err
	}
	if err := writeCSV(dir, "ratio_summary.csv", "set,mean,sem,n", sumRows); err != nil {
		return err
	}
	tw, err := gyratorTwin()
	if err != nil {
		return err
	}
	p("  twin check: a 6-node network with gyrators, kronspice AC peaks vs the Hermitian matrix's frequencies: %.1e\n", tw)
	p("\nStandard reading: a lossless reciprocal circuit has GOE statistics, a non-reciprocal one GUE; the zeros\n")
	p("have GUE statistics, so a circuit whose resonances behaved like the zeros would need gyrators (broken\n")
	p("time-reversal symmetry). That restates the Berry–Keating remark; it proves nothing about the zeros.\n")
	return nil
}

// writeCSV writes rows under a header to dir/data/name. Sets in
// ratios.csv and ratio_summary.csv: 0 zeros below T/3, 1 zeros above,
// 2 reciprocal networks, 3 networks with gyrators.
func writeCSV(dir, name, header string, rows [][]float64) error {
	var b strings.Builder
	b.WriteString(header + "\n")
	for _, r := range rows {
		for j, v := range r {
			if j > 0 {
				b.WriteByte(',')
			}
			fmt.Fprintf(&b, "%.15g", v)
		}
		b.WriteByte('\n')
	}
	return os.WriteFile(filepath.Join(dir, "data", name), []byte(b.String()), 0o644)
}

func zerosIn(z []float64, a, b float64) []float64 {
	var out []float64
	for _, x := range z {
		if x >= a && x < b {
			out = append(out, x)
		}
	}
	return out
}

func ratios(levels []float64) []float64 {
	var rs []float64
	for i := 0; i+2 < len(levels); i++ {
		a, b := levels[i+1]-levels[i], levels[i+2]-levels[i+1]
		if a > 0 && b > 0 {
			rs = append(rs, math.Min(a, b)/math.Max(a, b))
		}
	}
	return rs
}

func meanErr(x []float64) (mean, sem float64) {
	for _, v := range x {
		mean += v
	}
	mean /= float64(len(x))
	v := 0.0
	for _, y := range x {
		v += (y - mean) * (y - mean)
	}
	return mean, math.Sqrt(v/float64(len(x)-1)) / math.Sqrt(float64(len(x)))
}

func ratioErr(levels []float64) float64 { _, e := meanErr(ratios(levels)); return e }

func minOf(x []float64) float64 {
	m := x[0]
	for _, v := range x {
		m = math.Min(m, v)
	}
	return m
}

func maxOf(x []float64) float64 {
	m := x[0]
	for _, v := range x {
		m = math.Max(m, v)
	}
	return m
}
