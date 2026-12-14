// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

import (
	"errors"
	"fmt"
	"math"
	"math/cmplx"
	"testing"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

func rel(a, b float64) float64 { return math.Abs(a-b) / math.Max(math.Abs(b), 1e-300) }

func build(t testing.TB, f func(b *circuit.Builder)) *circuit.Circuit {
	t.Helper()
	b := circuit.NewBuilder("q")
	f(b)
	c, err := b.Build()
	if err != nil {
		t.Fatal(err)
	}
	return c
}

// One LC tank: ω = 1/√(LC), ⟨Φ²⟩ = ħZ/2, ⟨Q²⟩ = ħ/(2Z), E = ħω/2
// (Devoret 1995 §3.2), and the energy splits equally between L and C.
func TestSingleLC(t *testing.T) {
	L, C := 10e-9, 1e-12
	c := build(t, func(b *circuit.Builder) {
		b.Inductor("L1", "a", "0", L).Capacitor("C1", "a", "0", C)
	})
	r, err := Quantize(c, Options{})
	if err != nil {
		t.Fatal(err)
	}
	w := 1 / math.Sqrt(L*C)
	Z := math.Sqrt(L / C)
	if len(r.Modes) != 1 || rel(r.Modes[0].Omega, w) > 1e-12 {
		t.Fatalf("ω = %v, want %g", r.Modes, w)
	}
	a := c.NodeIndex("a")
	checks := []struct {
		name      string
		got, want float64
	}{
		{"⟨Φ²⟩", r.FluxVar[a], HBar * Z / 2},
		{"⟨Q²⟩", r.ChargeVar[a], HBar / (2 * Z)},
		{"⟨V²⟩", r.VoltageVar[a], HBar * w / (2 * C)},
		{"E", r.Energy, HBar * w / 2},
		{"E_C", r.Elements[0].Energy, HBar * w / 4},
		{"E_L", r.Elements[1].Energy, HBar * w / 4},
		{"⟨I²⟩", r.Elements[1].CurrentVar, HBar * w / (2 * L)},
	}
	for _, k := range checks {
		if rel(k.got, k.want) > 1e-12 {
			t.Errorf("%s = %g, want %g", k.name, k.got, k.want)
		}
	}
	// Minimum uncertainty in the ground state: ΔΦ·ΔQ = ħ/2.
	if p := math.Sqrt(r.FluxVar[a] * r.ChargeVar[a]); rel(p, HBar/2) > 1e-12 {
		t.Errorf("ΔΦΔQ = %g, want ħ/2", p)
	}
	if r.EnergyResidual > 1e-12 {
		t.Errorf("ledger residual %g", r.EnergyResidual)
	}
}

// Thermal occupation: E = ħω(⟨n⟩ + ½) = (ħω/2)coth(ħω/2kT), tending to kT.
func TestThermal(t *testing.T) {
	L, C := 1e-9, 1e-12
	c := build(t, func(b *circuit.Builder) {
		b.Inductor("L1", "a", "0", L).Capacitor("C1", "a", "0", C)
	})
	w := 1 / math.Sqrt(L*C)
	for _, T := range []float64{0.02, 0.3, 4.2, 300, 3e5} {
		r, err := Quantize(c, Options{Temperature: T})
		if err != nil {
			t.Fatal(err)
		}
		x := HBar * w / (2 * Boltzmann * T)
		want := HBar * w / 2 / math.Tanh(x)
		if rel(r.Energy, want) > 1e-12 || r.EnergyResidual > 1e-12 {
			t.Errorf("T = %g: E = %g, want %g (residual %g)", T, r.Energy, want, r.EnergyResidual)
		}
	}
	r, _ := Quantize(c, Options{Temperature: 3e5})
	if rel(r.Energy, Boltzmann*3e5) > 1e-6 {
		t.Errorf("classical limit: E = %g, kT = %g", r.Energy, Boltzmann*3e5)
	}
}

// A node without capacitance is eliminated by Kron's reduction: two
// inductors in series through it act as L1 + L2.
func TestMasslessNode(t *testing.T) {
	L1, L2, C := 3e-9, 5e-9, 2e-12
	c := build(t, func(b *circuit.Builder) {
		b.Inductor("L1", "a", "m", L1).Inductor("L2", "m", "0", L2).Capacitor("C1", "a", "0", C)
	})
	r, err := Quantize(c, Options{})
	if err != nil {
		t.Fatal(err)
	}
	if w := 1 / math.Sqrt((L1+L2)*C); len(r.Modes) != 1 || rel(r.Modes[0].Omega, w) > 1e-12 {
		t.Fatalf("modes %v, want ω = %g", r.Modes, w)
	}
	// The massless node sits on the inductive divider: Φ_m = Φ_a·L2/(L1+L2).
	m, a := c.NodeIndex("m"), c.NodeIndex("a")
	if g := r.Modes[0].Shape[m] / r.Modes[0].Shape[a]; rel(g, L2/(L1+L2)) > 1e-12 {
		t.Errorf("divider %g, want %g", g, L2/(L1+L2))
	}
	if r.EnergyResidual > 1e-12 {
		t.Errorf("ledger residual %g", r.EnergyResidual)
	}
}

// A node held only by capacitors has no restoring force: a free mode with
// no zero-point energy.
func TestFreeMode(t *testing.T) {
	c := circuit.NewBuilder("free")
	c.Inductor("L1", "a", "0", 1e-9).Capacitor("C1", "a", "b", 1e-12).Capacitor("C2", "b", "0", 2e-12)
	ckt, err := c.BuildTransient()
	if err != nil {
		t.Fatal(err)
	}
	r, err := Quantize(ckt, Options{})
	if err != nil {
		t.Fatal(err)
	}
	if len(r.Modes) != 2 || !r.Modes[0].Free || r.Modes[1].Free {
		t.Fatalf("modes %+v", r.Modes)
	}
	// Node b carries no charge of its own, so it follows a through the
	// capacitive divider and the tank sees C1 in series with C2.
	ceq := 1e-12 * 2e-12 / 3e-12
	if w := 1 / math.Sqrt(1e-9*ceq); rel(r.Modes[1].Omega, w) > 1e-12 {
		t.Errorf("ω = %g, want %g", r.Modes[1].Omega, w)
	}
	if r.EnergyResidual > 1e-12 {
		t.Errorf("ledger residual %g", r.EnergyResidual)
	}
}

// twinCircuits are lossless networks where every node has an inductive path
// to ground, so the classical AC analysis can run them.
func twinCircuits() map[string]func(b *circuit.Builder) {
	return map[string]func(b *circuit.Builder){
		"capacitive pair": func(b *circuit.Builder) {
			b.Inductor("L1", "a", "0", 10e-9).Capacitor("C1", "a", "0", 1e-12).
				Inductor("L2", "b", "0", 12e-9).Capacitor("C2", "b", "0", 0.8e-12).
				Capacitor("CC", "a", "b", 0.1e-12)
		},
		"mutual pair": func(b *circuit.Builder) {
			b.Inductor("L1", "a", "0", 10e-9).Capacitor("C1", "a", "0", 1e-12).
				Inductor("L2", "b", "0", 10e-9).Capacitor("C2", "b", "0", 1e-12).
				Mutual("K1", "L1", "L2", 0.3)
		},
		"ladder with massless node": func(b *circuit.Builder) {
			b.Inductor("L1", "a", "m", 4e-9).Inductor("L2", "m", "0", 6e-9).
				Inductor("L3", "m", "b", 5e-9).Capacitor("C1", "a", "0", 1e-12).
				Capacitor("C2", "b", "0", 3e-12).Capacitor("C3", "a", "b", 0.5e-12).
				Mutual("K1", "L1", "L3", 0.2)
		},
		"five-section line": func(b *circuit.Builder) {
			prev := "0"
			for i := 1; i <= 5; i++ {
				n := fmt.Sprintf("n%d", i)
				b.Inductor(fmt.Sprintf("L%d", i), prev, n, 2e-9*float64(i)).
					Capacitor(fmt.Sprintf("C%d", i), n, "0", 1e-12/float64(i))
				prev = n
			}
		},
	}
}

// Twin with the classical AC analysis: driving one node with 1 A, the MNA
// phasors equal the modal expansion V(ω) = jω Σ x_k (x_kᵀ I)/(ω_k² − ω²),
// including frequencies within 1e-6 of a pole. If any mode frequency or
// shape were wrong, this would fail.
func TestTwinAC(t *testing.T) {
	for name, f := range twinCircuits() {
		t.Run(name, func(t *testing.T) {
			c := build(t, f)
			r, err := Quantize(c, Options{})
			if err != nil {
				t.Fatal(err)
			}
			if r.EnergyResidual > 1e-12 {
				t.Errorf("ledger residual %g", r.EnergyResidual)
			}
			drive := 1 // first non-ground node
			for c.NodeNames[drive] == "m" {
				drive++
			}
			src := circuit.Element{Name: "IQ", Kind: circuit.CurrentSource, HasDC: true, ACMag: 1}
			b := circuit.NewBuilder("twin")
			f(b)
			b.Add(src, "0", c.NodeNames[drive])
			ca, err := b.Build()
			if err != nil {
				t.Fatal(err)
			}
			var freqs []float64
			for _, m := range r.Modes {
				for _, d := range []float64{0.5, 1 - 1e-6, 1 + 1e-6, 1.37} {
					freqs = append(freqs, m.Omega*d/(2*math.Pi))
				}
			}
			worst, worstFar := 0.0, 0.0
			for fi, fr := range freqs {
				res, err := analysis.AC(ca, analysis.ACSpec{Variation: "lin", Points: 1, FStart: fr, FStop: fr}, analysis.Options{})
				if err != nil {
					t.Fatal(err)
				}
				w := 2 * math.Pi * fr
				norm := 0.0
				for node := 1; node < c.NumNodes(); node++ {
					want := complex(0, 0)
					for _, m := range r.Modes {
						want += complex(0, w) * complex(m.Shape[node]*m.Shape[drive]/(m.Omega*m.Omega-w*w), 0)
					}
					got := res.V[ca.NodeIndex(c.NodeNames[node])][0]
					norm = math.Max(norm, cmplx.Abs(want))
					e := cmplx.Abs(got-want) / math.Max(cmplx.Abs(want), 1e-30*norm)
					worst = math.Max(worst, e)
					if d := fi % 4; d == 0 || d == 3 {
						worstFar = math.Max(worstFar, e)
					}
				}
			}
			// Near a pole the MNA solve loses digits to cancellation in
			// K − ω²C (condition ~1/δ = 1e6), so 1e-9 there means 1e-15 in
			// the matrix; elsewhere agreement is at round-off.
			if worst > 1e-8 || worstFar > 1e-9 {
				t.Errorf("AC twin worst relative error %g (away from poles %g)", worst, worstFar)
			}
			t.Logf("%d modes, AC twin worst %.1e (away from poles %.1e), ledger %.1e", len(r.Modes), worst, worstFar, r.EnergyResidual)
		})
	}
}

// Two identical tanks coupled by k split into ω/√(1 ± k) (symmetric and
// antisymmetric fluxes), and the levels are their ladders combined.
func TestMutualSplittingAndLevels(t *testing.T) {
	L, C, k := 10e-9, 1e-12, 0.3
	c := build(t, twinCircuits()["mutual pair"])
	r, err := Quantize(c, Options{})
	if err != nil {
		t.Fatal(err)
	}
	w0 := 1 / math.Sqrt(L*C)
	lo, hi := w0/math.Sqrt(1+k), w0/math.Sqrt(1-k)
	if rel(r.Modes[0].Omega, lo) > 1e-12 || rel(r.Modes[1].Omega, hi) > 1e-12 {
		t.Fatalf("modes %g %g, want %g %g", r.Modes[0].Omega, r.Modes[1].Omega, lo, hi)
	}
	lv := r.Levels(4)
	want := []float64{0, HBar * lo, HBar * hi, 2 * HBar * lo}
	if 2*lo > hi {
		want = []float64{0, HBar * lo, math.Min(HBar*hi, 2*HBar*lo), math.Max(HBar*hi, 2*HBar*lo)}
	}
	for i := range want {
		if math.Abs(lv[i]-want[i]) > 1e-12*HBar*hi {
			t.Errorf("level %d = %g, want %g", i, lv[i], want[i])
		}
	}
}

func TestErrors(t *testing.T) {
	c := build(t, func(b *circuit.Builder) {
		b.Inductor("L1", "a", "0", 1e-9).Capacitor("C1", "a", "0", 1e-12).Resistor("R1", "a", "0", 50)
	})
	if _, err := Quantize(c, Options{}); !errors.Is(err, ErrNotLossless) {
		t.Errorf("resistor: %v", err)
	}
	c = build(t, func(b *circuit.Builder) { b.Inductor("L1", "a", "0", 1e-9).Capacitor("C1", "a", "0", 1e-12) })
	if _, err := Quantize(c, Options{Temperature: -1}); !errors.Is(err, ErrBadTemperature) {
		t.Errorf("temperature: %v", err)
	}
	if _, err := Quantize(nil, Options{}); !errors.Is(err, ErrNoModes) {
		t.Errorf("nil: %v", err)
	}
	c = build(t, func(b *circuit.Builder) { b.Inductor("L1", "a", "0", 1e-9) })
	if _, err := Quantize(c, Options{}); !errors.Is(err, ErrNoModes) {
		t.Errorf("no capacitance: %v", err)
	}
	c = build(t, func(b *circuit.Builder) {
		b.Inductor("L1", "a", "0", 1e-9).Inductor("L2", "a", "0", 1e-9).Capacitor("C1", "a", "0", 1e-12).Mutual("K1", "L1", "L2", 1)
	})
	if _, err := Quantize(c, Options{}); !errors.Is(err, ErrSingular) {
		t.Errorf("k = 1: %v", err)
	}
}

func BenchmarkQuantizeLine20(b *testing.B) {
	bl := circuit.NewBuilder("line")
	prev := "0"
	for i := 1; i <= 20; i++ {
		n := fmt.Sprintf("n%d", i)
		bl.Inductor(fmt.Sprintf("L%d", i), prev, n, 1e-9).Capacitor(fmt.Sprintf("C%d", i), n, "0", 1e-12)
		prev = n
	}
	c, err := bl.Build()
	if err != nil {
		b.Fatal(err)
	}
	b.ReportAllocs()
	for i := 0; i < b.N; i++ {
		if _, err := Quantize(c, Options{Temperature: 0.02}); err != nil {
			b.Fatal(err)
		}
	}
}
