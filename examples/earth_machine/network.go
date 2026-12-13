// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Layer 1 enlarged (CLAUDE.md in this folder, next task 3): Rikitake's two
// disks generalized to a Kron network of N disk dynamos, each turning in the
// field of other loops' coils, toward the two features of the polarity
// record the two-disk machine misses: superchrons (intervals ≳ 100 times the
// mean; the Cretaceous Normal Superchron, ~40 Myr against a mean of a few
// hundred kyr) and the field weakening before reversals (Valet, Meynadier &
// Guyodo, Nature 435, 802, 2005). Glatzmaier & Roberts' self-consistent
// simulation (Nature 377, 203, 1995) is the benchmark for what a dynamo of
// many degrees of freedom does: a reversal is a short transition between
// long stable chrons, with the dipole dropping through it.
//
// Two topologies, both Rikitake's machine at N = 2:
//
//	ring        disk k turns in coil k−1's field
//	all-to-all  disk k turns in every other coil's field, each at M/(N−1)
//
// with  L İk = −Rk·Ik + M·ωk·Bk,   C ω̇k = Gk − M·Ik·Bk,   Bk = Σj Fkj·Ij.
// The dipole is the mean loop current D = (1/N)·Σ Ik.

package main

import (
	"fmt"
	"math"
	"math/cmplx"
	"sort"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/exchange"
)

// Net is an N-disk network in Rikitake's units.
type Net struct {
	N    int
	All  bool // all-to-all coupling; false: ring
	L, M float64
	C    float64
	R, G []float64 // per disk
	I0   []float64 // initial loop currents
	W0   []float64 // initial shaft speeds

	// SlowA, SlowP modulate every drive torque slowly, Gk(t) = Gk·(1 +
	// SlowA·sin(2πt/SlowP)), with SlowP ≫ the chron length: a stand-in
	// for the mantle's slowly changing boundary (Glatzmaier, Coe,
	// Hongre & Roberts, Nature 401, 885, 1999), declared, not measured.
	SlowA, SlowP float64

	js [][]int     // prepared couplings (prepare)
	fs [][]float64
}

// prepare caches field() for the integrators.
func (q *Net) prepare() {
	q.js, q.fs = make([][]int, q.N), make([][]float64, q.N)
	for k := 0; k < q.N; k++ {
		q.js[k], q.fs[k] = q.field(k)
	}
}

// NewNet is the network with μ = R = 1 and unit torques, started off
// symmetry: Ik = 1 − k/(2(N−1)), ωk = 1 − k/(N−1). At N = 2 this is
// Rikitake() exactly: (I1, I2, ω1, ω2) = (1, 0.5, 1, 0).
func NewNet(n int, all bool) Net {
	q := Net{N: n, All: all, L: 1, M: 1, C: 1}
	for k := 0; k < n; k++ {
		f := float64(k) / float64(n-1)
		q.R = append(q.R, 1)
		q.G = append(q.G, 1)
		q.I0 = append(q.I0, 1-f/2)
		q.W0 = append(q.W0, 1-f)
	}
	return q
}

// field returns, for disk k, the coils j whose field it turns in and the
// share Fkj of each.
func (q Net) field(k int) (js []int, f []float64) {
	if !q.All {
		return []int{(k - 1 + q.N) % q.N}, []float64{1}
	}
	for j := 0; j < q.N; j++ {
		if j != k {
			js, f = append(js, j), append(f, 1/float64(q.N-1))
		}
	}
	return
}

// rhs is the machine equations at time t for the state
// [I0..IN−1, ω0..ωN−1].
func (q Net) rhs(t float64, y, dy []float64) {
	n := q.N
	g := 1.0
	if q.SlowA != 0 {
		g += q.SlowA * math.Sin(2*math.Pi*t/q.SlowP)
	}
	for k := 0; k < n; k++ {
		js, f := q.js[k], q.fs[k]
		var b float64
		for i, j := range js {
			b += f[i] * y[j]
		}
		dy[k] = (-q.R[k]*y[k] + q.M*y[n+k]*b) / q.L
		dy[n+k] = (q.G[k]*g - q.M*y[k]*b) / q.C
	}
}

// netRK4 advances y by one RK4 step h, with work space w (5·2N).
func (q Net) netRK4(t float64, y []float64, h float64, w []float64) {
	m := len(y)
	k1, k2, k3, k4, tmp := w[:m], w[m:2*m], w[2*m:3*m], w[3*m:4*m], w[4*m:5*m]
	q.rhs(t, y, k1)
	for i := range y {
		tmp[i] = y[i] + h/2*k1[i]
	}
	q.rhs(t+h/2, tmp, k2)
	for i := range y {
		tmp[i] = y[i] + h/2*k2[i]
	}
	q.rhs(t+h/2, tmp, k3)
	for i := range y {
		tmp[i] = y[i] + h*k3[i]
	}
	q.rhs(t+h, tmp, k4)
	for i := range y {
		y[i] += h / 6 * (k1[i] + 2*k2[i] + 2*k3[i] + k4[i])
	}
}

// NetTrace is a run: time, loop currents and shaft speeds per disk.
type NetTrace struct {
	T    []float64
	I, W [][]float64 // [disk][sample]
}

// RunRK4 integrates the network, sampling every dt (10 substeps each).
func (q Net) RunRK4(tEnd, dt float64) NetTrace {
	q.prepare()
	n := q.N
	y := append(append([]float64(nil), q.I0...), q.W0...)
	w := make([]float64, 10*n)
	tr := NetTrace{I: make([][]float64, n), W: make([][]float64, n)}
	steps := int(math.Round(tEnd / dt))
	const sub = 10
	for s := 0; s <= steps; s++ {
		tr.T = append(tr.T, float64(s)*dt)
		for k := 0; k < n; k++ {
			tr.I[k], tr.W[k] = append(tr.I[k], y[k]), append(tr.W[k], y[n+k])
		}
		for j := 0; j < sub; j++ {
			q.netRK4(float64(s)*dt+float64(j)*dt/sub, y, dt/sub, w)
		}
	}
	return tr
}

// Circuit builds the network as kronspice machine elements, one per disk
// (stacked.go's convention): winding 0 is the disk's radial path, the
// others are the coils it turns in, all 1e-9 H, oriented along their
// loops, with G[0][w] = −M·Fkj so the speed voltage drives the loop; each
// coil's inductance L is an inductor in its own loop. Loop k:
//
//	ak →[disk k]→ bk →Rk→ ck →Lk→ dk →[coil k in each disk it fields]→ ak
func (q Net) Circuit() (*circuit.Circuit, error) {
	n := q.N
	name := func(s string, k int) string { return fmt.Sprintf("%s%d", s, k+1) }
	var shafts []string
	for k := 0; k < n; k++ {
		shafts = append(shafts, name("w", k))
	}
	b := circuit.NewBuilder(fmt.Sprintf("%d-disk dynamo network", n)).Domain(exchange.Mechanical, shafts...)
	// Coil k's windings, in the order its loop passes them.
	users := make([][]int, n) // users[j]: disks in coil j's field
	for k := 0; k < n; k++ {
		js, _ := q.field(k)
		for _, j := range js {
			users[j] = append(users[j], k)
		}
	}
	seg := func(j, u int) (string, string) { // u-th coil winding of loop j
		from := name("d", j)
		if u > 0 {
			from = fmt.Sprintf("e%d_%d", j+1, u)
		}
		to := name("a", j)
		if u < len(users[j])-1 {
			to = fmt.Sprintf("e%d_%d", j+1, u+1)
		}
		return from, to
	}
	for k := 0; k < n; k++ {
		js, f := q.field(k)
		s := circuit.NewMachineSpec(1 + len(js))
		s.L0[0][0] = 1e-9
		s.IC[0] = q.I0[k]
		win := [][2]string{{name("a", k), name("b", k)}}
		for i, j := range js {
			s.L0[1+i][1+i] = 1e-9
			s.G[0][1+i] = -q.M * f[i]
			s.IC[1+i] = q.I0[j]
			u := 0
			for u < len(users[j]) && users[j][u] != k {
				u++
			}
			from, to := seg(j, u)
			win = append(win, [2]string{from, to})
		}
		b.MachineModel(name("disk", k), s)
		b.Machine(name("N", k), name("disk", k), win, name("w", k), "0")
		b.Resistor(name("R", k), name("b", k), name("c", k), q.R[k])
		b.InductorIC(name("LC", k), name("c", k), name("d", k), q.L, q.I0[k])
		nodes := []string{name("a", k), name("b", k), name("c", k), name("d", k)}
		for u := 1; u < len(users[k]); u++ {
			nodes = append(nodes, fmt.Sprintf("e%d_%d", k+1, u))
		}
		for _, nd := range nodes { // the loops float: reference them
			b.Resistor("RREF"+nd, nd, "0", 1e7)
		}
		b.CapacitorIC(name("C", k), name("w", k), "0", q.C, q.W0[k])
		b.Resistor(name("RW", k), name("w", k), "0", 1e9)
		td := circuit.Element{Name: name("TD", k), Kind: circuit.CurrentSource, Value: q.G[k], HasDC: true,
			Channel: exchange.Mechanical}
		if q.SlowA != 0 {
			td.Wave = circuit.Waveform{Kind: circuit.WaveSin, Args: []float64{q.G[k], q.G[k] * q.SlowA, 1 / q.SlowP, 0, 0, 0}}
		}
		b.Add(td, "0", name("w", k))
	}
	return b.Build()
}

// RunCircuit runs the kronspice transient; loop k's current is I(Rk).
func (q Net) RunCircuit(tEnd, dt float64) (NetTrace, float64, error) {
	c, err := q.Circuit()
	if err != nil {
		return NetTrace{}, 0, err
	}
	wf, err := analysis.Tran(c, analysis.TranSpec{Step: dt, Stop: tEnd, MaxStep: dt, UIC: true}, analysis.TranOptions{})
	if err != nil {
		return NetTrace{}, 0, err
	}
	tr := NetTrace{T: wf.Time, I: make([][]float64, q.N), W: make([][]float64, q.N)}
	for k := 0; k < q.N; k++ {
		tr.I[k], _ = wf.ElementCurrent(fmt.Sprintf("R%d", k+1))
		tr.W[k], _ = wf.NodeVoltage(fmt.Sprintf("w%d", k+1))
	}
	return tr, wf.Ledger.IntegrationMismatch, nil
}

// NetStat summarizes a long run of the dipole D(t).
type NetStat struct {
	Reversals  int
	Mean, CV   float64 // interval mean and coefficient of variation
	LongRatio  float64 // longest interval / mean (record: ≳ 100)
	KSp        float64 // bootstrap p of "intervals are exponential"
	Precursor  float64 // last |D| peak before a reversal / median peak
	LateRatio  float64 // mean |D| in the 10 time units before a reversal / mean |D|
	Transition float64 // median transition time / mean interval
	Spearman   float64 // rank correlation of a chron's mean |D| (middle half) with its length
	LateShare  float64 // share of the reversals in the second half of the window (stationary: ≈ 0.5)
	LongestAbs float64 // mean |D| over the middle half of the longest chron / mean |D|
	RMS        float64
	Diverged   bool
	RevT       []float64 // reversal times
}

// Stat integrates by RK4 with step h to tEnd and analyses D after tSkip.
func (q Net) Stat(tEnd, h, tSkip float64) NetStat {
	q.prepare()
	n := q.N
	y := append(append([]float64(nil), q.I0...), q.W0...)
	w := make([]float64, 10*n)
	steps := int(math.Round(tEnd / h))
	var d []float64 // D after tSkip, every step
	for s := 1; s <= steps; s++ {
		q.netRK4(float64(s-1)*h, y, h, w)
		if math.IsNaN(y[0]) || math.Abs(y[0]) > 1e6 {
			return NetStat{Diverged: true}
		}
		if float64(s)*h < tSkip {
			continue
		}
		var m float64
		for k := 0; k < n; k++ {
			m += y[k]
		}
		d = append(d, m/float64(n))
	}
	st := dipoleStats(d, h)
	for i := range st.RevT {
		st.RevT[i] += tSkip
	}
	return st
}

// dipoleStats analyses a dipole series sampled every h.
func dipoleStats(d []float64, h float64) NetStat {
	var st NetStat
	if len(d) < 3 {
		return st
	}
	var sum, sum2 float64
	for _, x := range d {
		sum += math.Abs(x)
		sum2 += x * x
	}
	meanAbs := sum / float64(len(d))
	st.RMS = math.Sqrt(sum2 / float64(len(d)))
	floor := 0.05 * st.RMS
	// Reversals: sign changes of D, ignoring chatter below the floor.
	var rev []int
	last := 0.0
	for i, x := range d {
		if math.Abs(x) < floor {
			continue
		}
		s := math.Copysign(1, x)
		if last != 0 && s != last {
			rev = append(rev, i)
		}
		last = s
	}
	st.Reversals = len(rev)
	for _, r := range rev {
		st.RevT = append(st.RevT, float64(r+1)*h)
	}
	var late2 int
	for _, r := range rev {
		if r >= len(d)/2 {
			late2++
		}
	}
	if len(rev) > 0 {
		st.LateShare = float64(late2) / float64(len(rev))
	}
	if len(rev) < 3 {
		st.Mean, st.CV, st.LongRatio, st.KSp = math.NaN(), math.NaN(), math.NaN(), math.NaN()
		st.Precursor, st.LateRatio, st.Transition, st.Spearman = math.NaN(), math.NaN(), math.NaN(), math.NaN()
		return st
	}
	var iv, ivMean []float64
	for r := 1; r < len(rev); r++ {
		iv = append(iv, float64(rev[r]-rev[r-1])*h)
		// Middle half of the chron: its transitions (|D| near 0) would
		// otherwise weigh short chrons down and bias the correlation.
		a, b := rev[r-1]+(rev[r]-rev[r-1])/4, rev[r]-(rev[r]-rev[r-1])/4
		var s float64
		for i := a; i < b; i++ {
			s += math.Abs(d[i])
		}
		ivMean = append(ivMean, s/float64(max(b-a, 1)))
	}
	var mx float64
	st.Mean, st.CV, mx = meanCV(iv)
	for i, v := range iv {
		if v == mx {
			st.LongestAbs = ivMean[i] / meanAbs
		}
	}
	st.LongRatio = mx / st.Mean
	_, st.KSp = ksExp(iv, 399, 7)
	st.Spearman = spearman(ivMean, iv)

	// Peaks of |D| and the last one before each reversal.
	var peakI []int
	var peaks []float64
	for i := 1; i+1 < len(d); i++ {
		a := math.Abs(d[i])
		if a > math.Abs(d[i-1]) && a >= math.Abs(d[i+1]) && a > floor {
			peakI, peaks = append(peakI, i), append(peaks, a)
		}
	}
	if len(peaks) > 0 {
		all := append([]float64(nil), peaks...)
		sort.Float64s(all)
		med := all[len(all)/2]
		var ratios []float64
		j := 0
		for _, r := range rev {
			for j+1 < len(peakI) && peakI[j+1] < r {
				j++
			}
			if peakI[j] < r {
				ratios = append(ratios, peaks[j]/med)
			}
		}
		st.Precursor = median(ratios)
	}
	// Late-chron intensity and transition time.
	win := int(math.Round(10 / h))
	var late, trans []float64
	th := 0.5 * st.RMS
	for _, r := range rev {
		if r-win >= 0 {
			var s float64
			for i := r - win; i < r; i++ {
				s += math.Abs(d[i])
			}
			late = append(late, s/float64(win)/meanAbs)
		}
		a := r - 1
		for a > 0 && math.Abs(d[a]) < th {
			a--
		}
		b := r
		for b < len(d)-1 && math.Abs(d[b]) < th {
			b++
		}
		if a > 0 && b < len(d)-1 {
			trans = append(trans, float64(b-a)*h)
		}
	}
	st.LateRatio = median(late)
	st.Transition = median(trans) / st.Mean
	return st
}

// Mode is one symmetrical component of the network linearized about its
// symmetric steady state (equal R and G; every row of F sums to 1, so
// Bk = I*): Ik = I* = √(G/M), ωk = R/M. Both topologies are circulant, so
// Fortescue's transform (Kron's symmetrical components of a polyphase
// machine) splits the 2N×2N Jacobian into N blocks of 2×2. In mode m the
// field a disk sees is δB = φm·δI, with φm = e^(−2πim/N) on the ring and
// φ0 = 1, φm = −1/(N−1) all-to-all, and
//
//	λ² − aλ + b = 0,  a = R(φm − 1)/L,  b = (M·I*)²(1 + φm)/(L·C).
//
// Mode 0 is the whole network turning as one self-excited (Bullard) disk:
// a = 0, λ = ±i·M·I*·√(2/LC), a centre. N = 2, mode 1: λ = 0 (Rikitake's
// conserved A = ω1 − ω2) and −2R/L.
type Mode struct {
	M      int
	Phi    complex128
	L1, L2 complex128
}

// Modes returns the symmetrical components of the linearized network.
func (q Net) Modes() []Mode {
	r, g := q.R[0], q.G[0]
	is := math.Sqrt(g / q.M)
	var out []Mode
	for m := 0; m < q.N; m++ {
		phi := cmplx.Exp(complex(0, -2*math.Pi*float64(m)/float64(q.N)))
		if q.All {
			phi = complex(-1/float64(q.N-1), 0)
			if m == 0 {
				phi = 1
			}
		}
		a := complex(r/q.L, 0) * (phi - 1)
		b := complex(q.M*is*q.M*is/(q.L*q.C), 0) * (1 + phi)
		d := cmplx.Sqrt(a*a - 4*b)
		out = append(out, Mode{M: m, Phi: phi, L1: (a + d) / 2, L2: (a - d) / 2})
	}
	return out
}

// MaxGrowth is the largest Re λ over the modes m ≠ 0, the ones that make
// the disks differ: < 0 and the network synchronizes onto mode 0, one
// Bullard disk, which never reverses; > 0 and the symmetric state is
// unstable.
func (q Net) MaxGrowth() float64 {
	g := math.Inf(-1)
	for _, md := range q.Modes()[1:] {
		g = math.Max(g, math.Max(real(md.L1), real(md.L2)))
	}
	return g
}

func median(x []float64) float64 {
	if len(x) == 0 {
		return math.NaN()
	}
	y := append([]float64(nil), x...)
	sort.Float64s(y)
	return y[len(y)/2]
}

// spearman is the rank correlation of a and b (no tie correction; the
// values are continuous).
func spearman(a, b []float64) float64 {
	rank := func(x []float64) []float64 {
		idx := make([]int, len(x))
		for i := range idx {
			idx[i] = i
		}
		sort.Slice(idx, func(i, j int) bool { return x[idx[i]] < x[idx[j]] })
		r := make([]float64, len(x))
		for k, i := range idx {
			r[i] = float64(k)
		}
		return r
	}
	ra, rb := rank(a), rank(b)
	n := float64(len(a))
	var s float64
	for i := range ra {
		dd := ra[i] - rb[i]
		s += dd * dd
	}
	return 1 - 6*s/(n*(n*n-1))
}

func fmtStat(s NetStat) string {
	if s.Diverged {
		return "diverged"
	}
	if s.Reversals < 3 {
		return fmt.Sprintf("%d reversals (polarity locked), D rms %.3g", s.Reversals, s.RMS)
	}
	tag := ""
	if s.LateShare < 0.3 {
		tag = fmt.Sprintf("  [transient: %.0f %% of reversals in the second half]", 100*s.LateShare)
	}
	return fmt.Sprintf("%5d rev, mean %6.2f, CV %.2f, max/mean %5.1f, KS-exp p %.3f, precursor %.2f, late %.2f, transition %.3f, ρ(|D|, length) %+.2f",
		s.Reversals, s.Mean, s.CV, s.LongRatio, s.KSp, s.Precursor, s.LateRatio, s.Transition, s.Spearman) + tag
}

// runNetwork is layer 8: the twins, then the statistics.
func runNetwork() error {
	fmt.Println("Layer 1 enlarged: N-disk dynamo networks (ring, all-to-all) — D = mean loop current")
	// Twins: N = 2 against Rikitake's own circuit and RK4; N = 3, 4 circuit vs RK4.
	r2 := NewNet(2, false).RunRK4(10, 0.01)
	rk := Rikitake().RunRK4(10, 0.01)
	var d2 float64
	for k := range r2.T {
		d2 = math.Max(d2, math.Abs(r2.I[0][k]-rk.I1[k]))
	}
	fmt.Printf("  twin: N = 2 network RK4 = Rikitake RK4 to %.1g (t ≤ 10)\n", d2)
	for _, c := range []struct {
		n   int
		all bool
	}{{2, false}, {3, false}, {4, true}, {5, false}} {
		q := NewNet(c.n, c.all)
		tr, mis, err := q.RunCircuit(10, 0.01)
		if err != nil {
			return fmt.Errorf("N = %d circuit: %w", c.n, err)
		}
		ref := q.RunRK4(10, 0.01)
		var dm float64
		for i := 1; i < len(tr.T); i++ {
			j := int(math.Round(tr.T[i] / 0.01))
			for k := 0; k < c.n; k++ {
				dm = math.Max(dm, math.Abs(tr.I[k][i]-ref.I[k][j]))
			}
		}
		fmt.Printf("  twin: N = %d %s, kronspice vs RK4 max |ΔI| %.2g (t ≤ 10), ledger mismatch %.2g J\n",
			c.n, topo(c.all), dm, mis)
	}
	fmt.Println("\n  symmetric steady state Ik = 1, ωk = 1 by symmetrical components: mode 0 (all disks alike) is a centre ±1.414i;")
	fmt.Println("  the largest growth rate of the modes that make the disks differ (< 0: they decay and the disks synchronize):")
	for _, all := range []bool{false, true} {
		for _, n := range []int{2, 3, 4, 5, 6, 8} {
			q := NewNet(n, all)
			fmt.Printf("  N = %d %-10s max Re λ (m ≠ 0) %+.4f   modes:", n, topo(all), q.MaxGrowth())
			for _, md := range q.Modes() {
				fmt.Printf(" %d: %s, %s;", md.M, fmtC(md.L1), fmtC(md.L2))
			}
			fmt.Println()
		}
	}
	const tEnd, h, skip = 20000, 0.005, 100
	fmt.Printf("\n  statistics: RK4 h = %g, t = %g, after t = %g; precursor < 1 and late < 1 = weakening before reversals\n", h, float64(tEnd), float64(skip))
	for _, all := range []bool{false, true} {
		for _, n := range []int{2, 3, 4, 5, 6, 8} {
			fmt.Printf("  N = %d %-10s %s\n", n, topo(all), fmtStat(NewNet(n, all).Stat(tEnd, h, skip)))
		}
	}
	fmt.Println("\n  unequal torques Gk = 1 + δ·cos(2πk/N) (declared spread):")
	for _, all := range []bool{false, true} {
		for _, n := range []int{3, 4, 6} {
			for _, dl := range []float64{0.1, 0.3, 0.5} {
				q := NewNet(n, all)
				for k := range q.G {
					q.G[k] = 1 + dl*math.Cos(2*math.Pi*float64(k)/float64(n))
				}
				fmt.Printf("  N = %d %-10s δ %.1f  %s\n", n, topo(all), dl, fmtStat(q.Stat(tEnd, h, skip)))
			}
		}
	}
	fmt.Println("\n  slow drive Gk·(1 + a·sin(2πt/P)), P ≫ chron (declared stand-in for a changing core–mantle boundary), t = 180 000:")
	fmt.Println("  longest = the longest chron's length / mean, where it sits in the drive cycle, and its mid-chron |D| / mean |D|")
	het := func() Net {
		q := NewNet(4, false)
		for k := range q.G {
			q.G[k] = 1 + 0.5*math.Cos(2*math.Pi*float64(k)/4)
		}
		return q
	}
	for _, c := range []struct {
		name   string
		q      Net
		a, per float64
	}{
		{"N = 2 ring (Rikitake)", NewNet(2, false), 0.5, 30000},
		{"N = 5 ring", NewNet(5, false), 0.5, 30000},
		{"N = 4 ring δ 0.5", het(), 0.2, 10000},
		{"N = 4 ring δ 0.5", het(), 0.5, 10000},
		{"N = 4 ring δ 0.5", het(), 0.5, 30000},
		{"N = 4 ring δ 0.5", het(), 0.7, 30000},
	} {
		q := c.q
		q.SlowA, q.SlowP = c.a, c.per
		st := q.Stat(180000, h, skip)
		var hi, lo int
		var lng, at float64
		for i, tr := range st.RevT {
			if math.Sin(2*math.Pi*tr/c.per) > 0 {
				hi++
			} else {
				lo++
			}
			if i > 0 && tr-st.RevT[i-1] > lng {
				lng, at = tr-st.RevT[i-1], (tr+st.RevT[i-1])/2
			}
		}
		fmt.Printf("  %-22s a %.1f P %5.0f  %s\n", c.name, c.a, c.per, fmtStat(st))
		fmt.Printf("  %-22s              reversals at high / low drive %d / %d; longest %.0f (%.0f× mean) at sin = %+.2f, mid-chron |D| %.2f× mean\n",
			"", hi, lo, lng, lng/st.Mean, math.Sin(2*math.Pi*at/c.per), st.LongestAbs)
	}
	return nil
}

func fmtC(z complex128) string {
	if math.Abs(imag(z)) < 1e-12 {
		return fmt.Sprintf("%.3f", real(z))
	}
	return fmt.Sprintf("%.3f%+.3fi", real(z), imag(z))
}

func topo(all bool) string {
	if all {
		return "all-to-all"
	}
	return "ring"
}
