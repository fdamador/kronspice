// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

import (
	"errors"
	"math"
	"testing"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

const tL, tC = 10e-9, 1e-12

func tankUnits() (w, Z float64) { return 1 / math.Sqrt(tL*tC), math.Sqrt(tL / tC) }

// quarticCurve samples the flux law of an inductor with energy
// U = Φ²/2L + gΦ⁴ (i = Φ/L + 4gΦ³), as (i, λ) pairs, over ±span.
func quarticCurve(L, g, span float64, n int) []float64 {
	var c []float64
	for k := 0; k < n; k++ {
		phi := -span + 2*span*float64(k)/float64(n-1)
		c = append(c, phi/L+4*g*phi*phi*phi, phi)
	}
	return c
}

// dvrQuartic is an independent solver for H = p²/2 + x²/2 + λx⁴ (units
// ħω): Colbert–Miller sinc DVR (J. Chem. Phys. 96, 1982, 1992, eq. A7).
func dvrQuartic(t *testing.T, lambda float64, levels int) []float64 {
	n, xm := 161, 9.0
	dx := 2 * xm / float64(n-1)
	H := newMat(n)
	for i := 0; i < n; i++ {
		x := -xm + float64(i)*dx
		for j := 0; j < n; j++ {
			var tk float64
			if i == j {
				tk = math.Pi * math.Pi / 3
			} else {
				d := float64(i - j)
				tk = 2 / (d * d)
				if (i-j)%2 != 0 {
					tk = -tk
				}
			}
			H[i][j] = tk / (2 * dx * dx)
		}
		H[i][i] += x*x/2 + lambda*x*x*x*x
	}
	w, _, err := jacobiEigen(H)
	if err != nil {
		t.Fatal(err)
	}
	idx := sortIdx(w)
	out := make([]float64, levels)
	for i := range out {
		out[i] = w[idx[i]]
	}
	return out
}

// The linear limit: plain L and C, and the same L sampled as a smooth or a
// piecewise-linear curve, give ħω(n + ½) — the Q1 result.
func TestNonlinearLinearLimit(t *testing.T) {
	w, _ := tankUnits()
	span := 1e-12
	lin := []float64{-span / tL, -span, span / tL, span}
	cases := map[string]func(b *circuit.Builder){
		"plain":  func(b *circuit.Builder) { b.Inductor("L1", "a", "0", tL) },
		"smooth": func(b *circuit.Builder) { b.SmoothInductor("L1", "a", "0", lin, circuit.Waveform{}) },
		"pwl":    func(b *circuit.Builder) { b.NonlinearInductor("L1", "a", "0", lin, circuit.Waveform{}) },
	}
	for name, f := range cases {
		c := build(t, func(b *circuit.Builder) { f(b); b.Capacitor("C1", "a", "0", tC) })
		r, err := QuantizeNonlinear(c, NonlinearOptions{Levels: 8, Basis: 40})
		if err != nil {
			t.Fatalf("%s: %v", name, err)
		}
		for n, e := range r.Energies {
			if want := HBar * w * (float64(n) + 0.5); rel(e, want) > 1e-10 {
				t.Errorf("%s: E_%d = %g, want %g", name, n, e, want)
			}
		}
		if math.Abs(r.Anharmonicity) > 1e-10*HBar*w || r.EnergyResidual > 1e-10 {
			t.Errorf("%s: anharmonicity %g, residual %g", name, r.Anharmonicity, r.EnergyResidual)
		}
		q, _ := Quantize(build(t, func(b *circuit.Builder) {
			b.Inductor("L1", "a", "0", tL).Capacitor("C1", "a", "0", tC)
		}), Options{})
		if rel(r.GroundFluxVar, q.FluxVar[1]) > 1e-9 || rel(r.GroundChargeVar, q.ChargeVar[1]) > 1e-9 {
			t.Errorf("%s: ground fluctuations %g %g, Q1 %g %g", name, r.GroundFluxVar, r.GroundChargeVar, q.FluxVar[1], q.ChargeVar[1])
		}
	}
}

// A quartic (hardening) inductor, U = Φ²/2L + gΦ⁴, against an independent
// DVR solver and the literature value of the anharmonic oscillator
// (Hioe & Montroll, J. Math. Phys. 16, 1945, 1975: p² + x² + x⁴ has
// E₀ = 1.392351641530); and its dual, a quartic capacitor in Q, gives the
// same spectrum through the momentum-space path. The curve is sampled at
// 24001 points: the circuit's smooth law is a monotone cubic Hermite
// interpolant whose error falls as h⁴ (6001 points left 1.2e-8 against the
// literature, 24001 points 4.6e-11), so the residual differences measure
// the sampled law, not the quantization.
func TestQuartic(t *testing.T) {
	w, Z := tankUnits()
	for _, lambda := range []float64{0.05, 0.5} {
		g := lambda * w / (HBar * Z * Z)
		phiZ := math.Sqrt(HBar * Z / 2)
		ind := build(t, func(b *circuit.Builder) {
			b.SmoothInductor("L1", "a", "0", quarticCurve(tL, g, 60*phiZ, 24001), circuit.Waveform{}).
				Capacitor("C1", "a", "0", tC)
		})
		// Dual: E = Q²/2C + hQ⁴ with Q = √(ħ/Z)p gives hħ²/Z² p⁴; the
		// spectrum is symmetric in x ↔ p, so h = λω/(ħ/Z²)·… = λωZ²/ħ.
		h := lambda * w * Z * Z / HBar
		qZ := math.Sqrt(HBar / (2 * Z))
		var qc []float64
		for k := 0; k < 24001; k++ {
			q := -60*qZ + 120*qZ*float64(k)/24000
			qc = append(qc, q/tC+4*h*q*q*q, q)
		}
		capc := build(t, func(b *circuit.Builder) {
			b.Inductor("L1", "a", "0", tL).SmoothCapacitor("C1", "a", "0", qc, circuit.Waveform{})
		})
		ref := dvrQuartic(t, lambda, 6)
		for name, c := range map[string]*circuit.Circuit{"inductor": ind, "capacitor": capc} {
			r, err := QuantizeNonlinear(c, NonlinearOptions{Levels: 6, Basis: 60})
			if err != nil {
				t.Fatalf("λ = %g %s: %v", lambda, name, err)
			}
			worst := 0.0
			for n, e := range r.Energies {
				worst = math.Max(worst, rel(e/(HBar*w), ref[n]))
			}
			if worst > 1e-8 || r.EnergyResidual > 1e-8 {
				t.Errorf("λ = %g %s: worst vs DVR %g, ledger %g", lambda, name, worst, r.EnergyResidual)
			}
			if lambda == 0.5 && rel(r.Energies[0]/(HBar*w), 1.392351641530/2) > 1e-9 {
				t.Errorf("%s: E₀ = %.12f ħω, literature 0.696175820765", name, r.Energies[0]/(HBar*w))
			}
			if !(r.Anharmonicity > 0) {
				t.Errorf("%s: hardening law must have positive anharmonicity, %g", name, r.Anharmonicity)
			}
			t.Logf("λ = %g %s: E₀ %.12f ħω, worst vs DVR %.1e, basis change %.1e, ledger %.1e",
				lambda, name, r.Energies[0]/(HBar*w), worst, r.Convergence, r.EnergyResidual)
		}
	}
}

// Correspondence with the classical engine: at high quantum number the
// level spacing (E_{n+1} − E_n)/ħ equals the frequency of kronspice's own
// transient for the same nonlinear circuit, started with the same energy.
func TestCorrespondenceWithTransient(t *testing.T) {
	w, Z := tankUnits()
	lambda := 0.05
	g := lambda * w / (HBar * Z * Z)
	phiZ := math.Sqrt(HBar * Z / 2)
	curve := quarticCurve(tL, g, 60*phiZ, 24001)
	c := build(t, func(b *circuit.Builder) {
		b.SmoothInductor("L1", "a", "0", curve, circuit.Waveform{}).Capacitor("C1", "a", "0", tC)
	})
	const n = 20
	r, err := QuantizeNonlinear(c, NonlinearOptions{Levels: n + 2, Basis: 120, Tol: 1e-6})
	if err != nil {
		t.Fatal(err)
	}
	E := 0.5 * (r.Energies[n] + r.Energies[n+1])
	wq := r.Transitions[n]
	// Start on the capacitor with all energy E (inductor current 0).
	v0 := math.Sqrt(2 * E / tC)
	b := circuit.NewBuilder("tran")
	b.SmoothInductor("L1", "a", "0", curve, circuit.Waveform{}).CapacitorIC("C1", "a", "0", tC, v0)
	ct, err := b.BuildTransient()
	if err != nil {
		t.Fatal(err)
	}
	period := 2 * math.Pi / wq
	wf, err := analysis.Tran(ct, analysis.TranSpec{Step: period / 2000, Stop: 20 * period, MaxStep: period / 2000, UIC: true}, analysis.TranOptions{})
	if err != nil {
		t.Fatal(err)
	}
	v, _ := wf.NodeVoltage("a")
	var ups []float64 // upward zero crossings, linearly interpolated
	for k := 1; k < len(v); k++ {
		if v[k-1] < 0 && v[k] >= 0 {
			s := v[k-1] / (v[k-1] - v[k])
			ups = append(ups, wf.Time[k-1]+s*(wf.Time[k]-wf.Time[k-1]))
		}
	}
	if len(ups) < 10 {
		t.Fatalf("%d crossings", len(ups))
	}
	wc := 2 * math.Pi * float64(len(ups)-1) / (ups[len(ups)-1] - ups[0])
	// Bohr's correspondence holds to O(1/n²) at n = 20, and the
	// trapezoidal step (2000 per period) adds ~1e-6.
	if d := rel(wq, wc); d > 2e-3 {
		t.Errorf("ω_quantum %g vs ω_transient %g (%.2g)", wq, wc, d)
	} else {
		t.Logf("n = %d: (E_{n+1} − E_n)/ħ = %.6g rad/s, transient %.6g rad/s, Δ %.1e; small-signal ω₀ %.6g", n, wq, wc, d, w)
	}
}

func TestNonlinearErrors(t *testing.T) {
	two := build(t, func(b *circuit.Builder) {
		b.Inductor("L1", "a", "b", 1e-9).Capacitor("C1", "b", "0", 1e-12).Inductor("L2", "a", "0", 1e-9)
	})
	if _, err := QuantizeNonlinear(two, NonlinearOptions{}); !errors.Is(err, ErrNonlinearTopology) {
		t.Errorf("two nodes: %v", err)
	}
	b := circuit.NewBuilder("noL")
	b.Capacitor("C1", "a", "0", 1e-12)
	noL, err := b.BuildTransient()
	if err != nil {
		t.Fatal(err)
	}
	if _, err := QuantizeNonlinear(noL, NonlinearOptions{}); !errors.Is(err, ErrSingular) {
		t.Errorf("no inductor: %v", err)
	}
	r := build(t, func(b *circuit.Builder) {
		b.Inductor("L1", "a", "0", 1e-9).Capacitor("C1", "a", "0", 1e-12).Resistor("R", "a", "0", 1)
	})
	if _, err := QuantizeNonlinear(r, NonlinearOptions{}); !errors.Is(err, ErrNotLossless) {
		t.Errorf("resistor: %v", err)
	}
	c := build(t, func(b *circuit.Builder) { b.Inductor("L1", "a", "0", 1e-9).Capacitor("C1", "a", "0", 1e-12) })
	if _, err := QuantizeNonlinear(c, NonlinearOptions{Levels: 30, Basis: 40}); !errors.Is(err, ErrNotConverged) {
		t.Errorf("too few states: %v", err)
	}
}

func BenchmarkQuantizeNonlinearQuartic(b *testing.B) {
	w, Z := tankUnits()
	g := 0.05 * w / (HBar * Z * Z)
	phiZ := math.Sqrt(HBar * Z / 2)
	bl := circuit.NewBuilder("q")
	bl.SmoothInductor("L1", "a", "0", quarticCurve(tL, g, 60*phiZ, 2001), circuit.Waveform{}).Capacitor("C1", "a", "0", tC)
	c, err := bl.Build()
	if err != nil {
		b.Fatal(err)
	}
	b.ReportAllocs()
	for i := 0; i < b.N; i++ {
		if _, err := QuantizeNonlinear(c, NonlinearOptions{Levels: 6, Basis: 40}); err != nil {
			b.Fatal(err)
		}
	}
}
