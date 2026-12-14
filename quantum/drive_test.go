// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

// ground returns |0⟩⟨0| on n levels.
func ground(n int) [][]complex128 {
	r := zerosC(n)
	r[0][0] = 1
	return r
}

// A parallel RLC driven at resonance by a SIN current source from rest:
// the master equation's ⟨Φ⟩ follows kronspice's own .TRAN of the same
// netlist (the secular and rotating-wave terms it drops are O(1/2Q)); the
// drive's work equals the heat to R plus the energy stored (ledger), and in
// steady state its power is the source's ½I₀²R.
func TestDrivenOscillatorTwin(t *testing.T) {
	C, L := 1e-12, 1e-9
	w0 := 1 / math.Sqrt(L*C)
	f0 := w0 / (2 * math.Pi)
	Qf := 50.0
	R := Qf / (w0 * C)
	phiZ := math.Sqrt(HBar * math.Sqrt(L/C) / 2)
	phiAmp := 3 * phiZ // |α| = 1.5
	I0 := phiAmp * w0 / R
	sin := circuit.Waveform{Kind: circuit.WaveSin, Args: []float64{0, I0, f0}}
	net := func(b *circuit.Builder) {
		b.Capacitor("C1", "a", "0", C).Inductor("L1", "a", "0", L).Resistor("R1", "a", "0", R).
			CurrentWave("I1", "0", "a", sin)
	}
	o, nr, err := OpenNode(build(t, net), NonlinearOptions{Levels: 20, Basis: 60}, LossOptions{})
	if err != nil {
		t.Fatal(err)
	}
	if len(o.Drives) != 1 {
		t.Fatalf("%d drives", len(o.Drives))
	}
	period := 1 / f0
	tau := R * C
	stop := 16 * tau
	steps := int(math.Round(stop / period * 200))
	tr, err := o.Evolve(ground(len(o.Energies)), stop, steps, 20)
	if err != nil {
		t.Fatal(err)
	}
	if tr.LedgerResidual > 1e-8 {
		t.Errorf("ledger residual %.2g", tr.LedgerResidual)
	}
	b := circuit.NewBuilder("tran")
	net(b)
	ct, err := b.BuildTransient()
	if err != nil {
		t.Fatal(err)
	}
	wf, err := analysis.Tran(ct, analysis.TranSpec{Step: period / 1000, Stop: stop, MaxStep: period / 1000, UIC: true}, analysis.TranOptions{})
	if err != nil {
		t.Fatal(err)
	}
	iL, ok := wf.ElementCurrent("L1")
	if !ok {
		t.Fatal("no inductor current")
	}
	worst, j := 0.0, 0
	for k, tk := range tr.Time {
		for j+1 < len(wf.Time) && wf.Time[j+1] <= tk {
			j++
		}
		if j+1 >= len(wf.Time) {
			break
		}
		s := (tk - wf.Time[j]) / (wf.Time[j+1] - wf.Time[j])
		cl := L * (iL[j] + s*(iL[j+1]-iL[j]))
		worst = math.Max(worst, math.Abs(o.Expect(tr, k, nr.Flux)-cl)/phiAmp)
	}
	if worst > 3/(2*Qf) {
		t.Errorf("⟨Φ⟩ vs .TRAN: worst %.2g of the amplitude (1/2Q %.2g)", worst, 1/(2*Qf))
	}
	// Steady-state power over the last 20 periods: ½I₀²R.
	last := len(tr.Time) - 1
	k0 := last
	for k0 > 0 && tr.Time[last]-tr.Time[k0] < 20*period {
		k0--
	}
	dt := tr.Time[last] - tr.Time[k0]
	p := (tr.Work[last][0] - tr.Work[k0][0]) / dt
	pq := (tr.Heat[last][0] - tr.Heat[k0][0]) / dt
	want := 0.5 * I0 * I0 * R
	if rel(p, want) > 0.03 || rel(pq, want) > 0.03 {
		t.Errorf("steady power: drive %g W, heat %g W, ½I₀²R %g W", p, pq, want)
	}
	t.Logf("driven RLC Q %g: ⟨Φ⟩ vs .TRAN %.2g of amplitude, drive %.4g W, heat %.4g W (½I₀²R %.4g), ledger %.1e",
		Qf, worst, p, pq, want, tr.LedgerResidual)
}

// Rabi oscillation of an (inductively shunted) transmon driven at f01 by a weak SIN current
// source: P₁(t) = sin²(Ωt/2), Ω = I₀|⟨0|Φ|1⟩|/ħ (rotating wave), with
// leakage to |2⟩ and the AC Stark shift O((Ω/α)²).
func TestRabiTransmon(t *testing.T) {
	EC := 0.25 * hGHz
	EJ := 50 * EC
	// A large shunt inductor keeps the phase extended (QuantizeNonlinear's
	// basis); the levels stay transmon-like.
	Lsh := 200e-9
	c0 := build(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": icFor(EJ)}).
			Josephson("J1", "a", "0", "q").Capacitor("CS", "a", "0", capFor(EC)).Inductor("LS", "a", "0", Lsh)
	})
	o0, nr0, err := OpenNode(c0, NonlinearOptions{Levels: 6, Basis: 200, Tol: 1e-6}, LossOptions{})
	if err != nil {
		t.Fatal(err)
	}
	f01 := (o0.Energies[1] - o0.Energies[0]) / Planck
	phi01 := math.Hypot(real(nr0.Flux[0][1]), imag(nr0.Flux[0][1]))
	Omega := 2 * math.Pi * 10e6
	I0 := Omega * HBar / phi01
	c := build(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": icFor(EJ)}).
			Josephson("J1", "a", "0", "q").Capacitor("CS", "a", "0", capFor(EC)).Inductor("LS", "a", "0", Lsh).
			CurrentWave("I1", "0", "a", circuit.Waveform{Kind: circuit.WaveSin, Args: []float64{0, I0, f01}})
	})
	o, _, err := OpenNode(c, NonlinearOptions{Levels: 6, Basis: 200, Tol: 1e-6}, LossOptions{})
	if err != nil {
		t.Fatal(err)
	}
	stop := 2 * math.Pi / Omega // one Rabi period
	steps := int(stop * f01 * 60)
	tr, err := o.Evolve(ground(len(o.Energies)), stop, steps, steps/100)
	if err != nil {
		t.Fatal(err)
	}
	worst, peak, leak := 0.0, 0.0, 0.0
	for k, tk := range tr.Time {
		p1 := real(tr.Rho[k][1][1])
		worst = math.Max(worst, math.Abs(p1-math.Pow(math.Sin(Omega*tk/2), 2)))
		peak = math.Max(peak, p1)
		leak = math.Max(leak, real(tr.Rho[k][2][2]))
	}
	alpha := math.Abs(o.Energies[2]-2*o.Energies[1]+o.Energies[0]) / HBar
	if bound := 4 * (Omega / alpha) * (Omega / alpha) * 10; worst > bound || worst > 0.02 {
		t.Errorf("P₁ vs sin²(Ωt/2): worst %.3g (bound %.3g)", worst, bound)
	}
	if tr.LedgerResidual > 1e-8 {
		t.Errorf("ledger residual %.2g", tr.LedgerResidual)
	}
	t.Logf("Rabi: f01 %.4f GHz, Ω/2π 10 MHz, I₀ %.3g A: P₁ peak %.5f, worst vs sin² %.2g, leakage %.1e, ledger %.1e",
		f01/1e9, I0, peak, worst, leak, tr.LedgerResidual)
}
