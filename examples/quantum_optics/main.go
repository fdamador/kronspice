// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command quantum_optics runs the quantum-optics parts of kronspice
// (quantum/optics) as circuit experiments:
//
//  1. Hong–Ou–Mandel dip: two photons on a 50:50 beam splitter, coincidence
//     probability against the delay between them.
//  2. Bell test with a type-II SPDC source: CHSH S against pump strength
//     (pairs per pulse), detector efficiency and dark counts.
//  3. Heralded single photons: herald rate and g⁽²⁾(0) against squeezing.
//  4. A quantized λ/2 transmission-line resonator (Kron's ladder) with a
//     qubit at its open end: mode frequencies, zero-point voltages,
//     couplings, and damped vacuum Rabi oscillation with its energy ledger.
//
// Every result is standard quantum optics; the numbers are checked against
// QuTiP and Qiskit in quantum/optics/reference_test.go.
package main

import (
	"flag"
	"fmt"
	"io"
	"math"
	"os"

	"github.com/fdamador/kronspice/quantum"
	"github.com/fdamador/kronspice/quantum/optics"
)

func main() {
	part := flag.Int("part", 0, "run one part (1–4); 0 runs all")
	flag.Parse()
	if err := run(os.Stdout, *part); err != nil {
		fmt.Fprintln(os.Stderr, "quantum_optics:", err)
		os.Exit(1)
	}
}

func run(w io.Writer, part int) error {
	parts := []func(io.Writer) error{hom, bell, herald, cavity}
	for i, f := range parts {
		if part != 0 && part != i+1 {
			continue
		}
		if err := f(w); err != nil {
			return fmt.Errorf("part %d: %w", i+1, err)
		}
		fmt.Fprintln(w)
	}
	return nil
}

// Part 1. Photons of Gaussian spectral width σ (rms, angular frequency)
// delayed by τ overlap by V = exp(−σ²τ²); the coincidence probability is
// (1 − V)/2 (Hong, Ou & Mandel, PRL 59, 2044, 1987). The overlap is
// modelled exactly by an internal (orthogonal) mode on each path.
func hom(w io.Writer) error {
	fmt.Fprintln(w, "Part 1 — Hong–Ou–Mandel dip (σ = 1 rad/ps photons on a 50:50 beam splitter)")
	s, err := optics.Modes(4, 2)
	if err != nil {
		return err
	}
	net := optics.NewNetwork(4).BeamSplitter(0, 1, math.Pi/4, 0).BeamSplitter(2, 3, math.Pi/4, 0)
	U, err := net.FockOp(s)
	if err != nil {
		return err
	}
	fmt.Fprintln(w, "  delay τ [ps]   overlap V   P(coincidence)   (1 − V)/2")
	for _, tau := range []float64{0, 0.25, 0.5, 0.75, 1, 1.5, 2, 3} {
		V := math.Exp(-tau * tau)
		a, _ := s.Basis(1, 1, 0, 0)
		b, _ := s.Basis(1, 0, 0, 1)
		psi := make([]complex128, s.Dim())
		for i := range psi {
			psi[i] = complex(math.Sqrt(V), 0)*a[i] + complex(math.Sqrt(1-V), 0)*b[i]
		}
		out := U.Apply(psi)
		pc := 0.0
		for i, p := range optics.Populations(out) {
			o := s.Occupation(i)
			if o[0]+o[2] == 1 && o[1]+o[3] == 1 {
				pc += p
			}
		}
		fmt.Fprintf(w, "  %10.2f   %9.4f   %14.6f   %9.6f\n", tau, V, pc, (1-V)/2)
	}
	return nil
}

// Part 2. The CHSH test with an SPDC polarization pair.
func bell(w io.Writer) error {
	fmt.Fprintln(w, "Part 2 — CHSH Bell test, type-II SPDC pair (settings 0, π/4 | π/8, 3π/8)")
	fmt.Fprintln(w, "  squeezing r   pairs/pulse   η      dark     S (post-selected)   coincidences/pulse")
	for _, c := range []struct{ r, eta, dark float64 }{
		{0.01, 1, 0}, {0.1, 1, 0}, {0.3, 1, 0}, {0.6, 1, 0},
		{0.1, 0.8, 1e-4}, {0.1, 0.5, 1e-3}, {0.05, 0.5, 1e-2}, {0.05, 0.1, 1e-2},
	} {
		_, S, coinc, lost, err := optics.CHSH(c.r, c.eta, c.dark, 6)
		if err != nil {
			return err
		}
		fmt.Fprintf(w, "  %10.2f   %11.4f   %4.2f   %6.0e   %17.6f   %18.3e   (truncation %.0e)\n",
			c.r, 2*math.Pow(math.Sinh(c.r), 2), c.eta, c.dark, S, coinc, lost)
	}
	fmt.Fprintln(w, "  One pair and ideal counters give Tsirelson's 2√2 = 2.828427. With threshold")
	fmt.Fprintln(w, "  detectors and coincidence post-selection, multi-pair emission pushes the")
	fmt.Fprintln(w, "  apparent S above 2√2 (the detection loophole: the kept events are not a fair")
	fmt.Fprintln(w, "  sample); dark counts at low rates pull it below the classical bound 2.")
	return nil
}

// Part 3. Heralded single photons from a two-mode squeezed source.
func herald(w io.Writer) error {
	fmt.Fprintln(w, "Part 3 — Heralded single photons (idler counter reads 1; η_idler = 0.5)")
	fmt.Fprintln(w, "  squeezing r   herald probability   ⟨n_signal⟩   g⁽²⁾(0)")
	s, err := optics.NewSpace([]int{12, 12}, -1)
	if err != nil {
		return err
	}
	for _, r := range []float64{0.05, 0.1, 0.2, 0.4, 0.6} {
		src, err := optics.TwoModeSqueezed(s, 0, 1, r)
		if err != nil {
			return err
		}
		rho, p, err := optics.Heralded(s, src, 1, 0.5)
		if err != nil {
			return err
		}
		a, _ := s.Destroy(0)
		n := real(a.Dag().Mul(a).Expect(rho))
		g2 := real(a.Dag().Mul(a.Dag()).Mul(a).Mul(a).Expect(rho)) / (n * n)
		fmt.Fprintf(w, "  %10.2f   %18.6f   %10.6f   %7.4f\n", r, p, n, g2)
	}
	fmt.Fprintln(w, "  g⁽²⁾(0) → 0 at weak pumping (a true single photon); stronger pumping buys rate at the cost of purity.")
	return nil
}

// Part 4. A λ/2 coplanar-like line (50 Ω, 40 sections) quantized as Kron's
// ladder; a qubit at the open end, resonant with the fundamental.
func cavity(w io.Writer) error {
	fmt.Fprintln(w, "Part 4 — Quantized λ/2 line resonator (Kron's ladder, 40 sections, 50 Ω) with a qubit at its end")
	l, err := optics.NewLine(40, 4e-10, 1.6e-13, optics.OpenOpen, 0)
	if err != nil {
		return err
	}
	fmt.Fprintln(w, "  mode   f [GHz]    closed form    V_zpf at end [µV]")
	for k := 0; k < 4; k++ {
		fmt.Fprintf(w, "  %4d   %8.5f   %11.5f   %10.4f\n", k+1, l.Omega[k]/2/math.Pi/1e9, l.Analytic(k)/2/math.Pi/1e9, math.Abs(l.Vzpf[k][0])*1e6)
	}
	q := 2 * 1.602176634e-19 * 0.1 // 2eβ with β = 0.1
	qd, err := l.MultimodeQED(0, q, l.Omega[0], 3, 1)
	if err != nil {
		return err
	}
	for k, g := range qd.G {
		fmt.Fprintf(w, "  g_%d/2π = %7.3f MHz   (detuning %8.3f GHz)\n", k+1, math.Abs(g)/2/math.Pi/1e6, qd.Detune[k]/2/math.Pi/1e9)
	}
	// Damping: resonator Q = 10⁴ (κ = ω/Q) on every mode, qubit T1 = 20 µs.
	var jumps []optics.Jump
	for k, a := range qd.A {
		jumps = append(jumps, optics.Thermal(fmt.Sprintf("mode %d", k+1), a, l.Omega[k]/1e4, 0)...)
	}
	jumps = append(jumps, optics.Thermal("qubit", qd.Sm, 1/20e-6, 0)...)
	m, err := optics.NewMaster(qd.H, jumps, nil)
	if err != nil {
		return err
	}
	e := make([]int, len(qd.Space.Dims))
	e[0] = 1
	psi, err := qd.Space.Basis(e...)
	if err != nil {
		return err
	}
	g := math.Abs(qd.G[0])
	T := 4 * math.Pi / g // four vacuum Rabi periods (P_e = cos²gt has period π/g)
	pe := qd.Sm.Dag().Mul(qd.Sm)
	n1 := qd.A[0].Dag().Mul(qd.A[0])
	// The far-detuned modes rotate at up to 2π·3 GHz in this frame: ~120 steps a ns resolves them.
	steps := int(T * 120e9)
	run, err := m.Evolve(optics.Pure(psi), T, steps, steps/16, []*optics.Op{pe, n1})
	if err != nil {
		return err
	}
	fmt.Fprintf(w, "  vacuum Rabi from |e, 0⟩ over four periods (%.1f ns), %d RK4 steps:\n", T*1e9, steps)
	fmt.Fprintln(w, "    t [ns]    P_excited   ⟨n_mode1⟩   cos²(gt)")
	for i, t := range run.Times {
		fmt.Fprintf(w, "    %6.2f    %9.5f   %9.5f   %8.5f\n", t*1e9, run.Expect[0][i], run.Expect[1][i], math.Pow(math.Cos(g*t), 2))
	}
	// Lab-frame energy: the RWA conserves the excitation number N, so
	// E_lab = ħω_q⟨N⟩ + ħ⟨H_rot⟩; each quantum a bath takes leaves with
	// its own mode's ħω.
	N := qd.Space.Total()
	nf := func(rho *optics.Op) float64 { return real(N.Expect(rho)) }
	elab := func(i int, rho *optics.Op) float64 {
		return quantum.HBar * (l.Omega[0]*nf(rho) + run.Energy[i])
	}
	e0 := elab(0, optics.Pure(psi))
	e1 := elab(len(run.Energy)-1, run.Final)
	fmt.Fprintf(w, "  excitations ⟨N⟩ 1 → %.5f; lab-frame stored energy %.4e → %.4e J (ħω₁ = %.4e J)\n",
		nf(run.Final), e0, e1, quantum.HBar*l.Omega[0])
	fmt.Fprintf(w, "  ledger (rotating frame, Alicki heat per channel): residual %.1e, trace error %.1e\n",
		run.Residual, run.TraceError)
	return nil
}
