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

const eV = Charge // joules per electronvolt

var mGaAs = 0.067 * ElectronMass

// Rectangular barrier against the textbook closed form
// T = [1 + U₀² sinh²(κa) / 4E(U₀ − E)]⁻¹ below the top and
// [1 + U₀² sin²(ka) / 4E(E − U₀)]⁻¹ above (Griffiths, Introduction to
// Quantum Mechanics, problem 2.33).
func TestRectangularBarrier(t *testing.T) {
	U0, a := 0.3*eV, 2e-9
	s := Structure{Layers: []Layer{{a, U0, mGaAs}}, LeadMass: mGaAs}
	worst := 0.0
	for _, f := range []float64{0.05, 0.3, 0.7, 0.99, 1.01, 1.5, 3} {
		E := f * U0
		T, err := s.Transmission(E, 0)
		if err != nil {
			t.Fatal(err)
		}
		var want float64
		if E < U0 {
			k := math.Sqrt(2*mGaAs*(U0-E)) / HBar
			want = 1 / (1 + U0*U0*sq(math.Sinh(k*a))/(4*E*(U0-E)))
		} else {
			k := math.Sqrt(2*mGaAs*(E-U0)) / HBar
			want = 1 / (1 + U0*U0*sq(math.Sin(k*a))/(4*E*(E-U0)))
		}
		worst = math.Max(worst, rel(T, want))
	}
	if worst > 1e-11 {
		t.Errorf("rectangular barrier: worst %.2g", worst)
	}
}

// Symmetric double barrier: unit transmission at each quasi-bound level,
// and the first level sits just above the infinite-well estimate's
// finite-well value (between the finite well's level and π²ħ²/2mw²).
func rtd() Structure {
	b, w := 3e-9, 5e-9
	return Structure{
		Layers:      []Layer{{b, 0.3 * eV, mGaAs}, {w, 0, mGaAs}, {b, 0.3 * eV, mGaAs}},
		LeadMass:    mGaAs,
		Fermi:       0.03 * eV,
		Temperature: 77,
	}
}

func resonance(t *testing.T, s Structure, lo, hi, V float64) (float64, float64) {
	// Golden-section search for the peak of T.
	g := (math.Sqrt(5) - 1) / 2
	f := func(E float64) float64 {
		T, err := s.Transmission(E, V)
		if err != nil {
			t.Fatal(err)
		}
		return T
	}
	a, b := lo, hi
	for i := 0; i < 200; i++ {
		c, d := b-g*(b-a), a+g*(b-a)
		if f(c) > f(d) {
			b = d
		} else {
			a = c
		}
	}
	return (a + b) / 2, f((a + b) / 2)
}

func TestDoubleBarrierResonance(t *testing.T) {
	s := rtd()
	w := 5e-9
	Einf := math.Pi * math.Pi * HBar * HBar / (2 * mGaAs * w * w)
	// Finite-well ground level: k tan(kw/2) = κ, with the barrier height.
	U0 := 0.3 * eV
	lo, hi := 1e-6*Einf, math.Min(Einf, U0)*0.999999
	for i := 0; i < 200; i++ {
		E := (lo + hi) / 2
		k := math.Sqrt(2*mGaAs*E) / HBar
		kap := math.Sqrt(2*mGaAs*(U0-E)) / HBar
		if k*math.Tan(k*w/2) < kap {
			lo = E
		} else {
			hi = E
		}
	}
	Ewell := (lo + hi) / 2
	Er, Tr := resonance(t, s, 0.5*Ewell, 1.5*Ewell, 0)
	if math.Abs(Tr-1) > 1e-9 {
		t.Errorf("peak transmission %.12f, want 1", Tr)
	}
	// 3 nm barriers: the resonance is the well level to ~1 %.
	if d := rel(Er, Ewell); d > 0.02 {
		t.Errorf("resonance %g meV, finite well %g meV", Er/eV*1e3, Ewell/eV*1e3)
	}
	t.Logf("double barrier: resonance %.3f meV (finite well %.3f, infinite %.3f), T = %.12f", Er/eV*1e3, Ewell/eV*1e3, Einf/eV*1e3, Tr)
}

// No barrier at all: at T = 0 and small bias every electron below μ
// passes, and the Tsu–Esaki integral gives the 3-D Sharvin conductance per
// area, G/A = e²m μ/(2π²ħ³) = (2e²/h)·k_F²/4π (two spins).
func TestSharvin(t *testing.T) {
	mu := 0.05 * eV
	s := Structure{Layers: []Layer{{5e-9, 0, mGaAs}}, LeadMass: mGaAs, Fermi: mu}
	kF2 := 2 * mGaAs * mu / (HBar * HBar)
	g := 2 * Charge * Charge / Planck * kF2 / (4 * math.Pi)
	V := 1e-6
	J, err := s.CurrentDensity(V)
	if err != nil {
		t.Fatal(err)
	}
	// Corrections are O(eV/μ) (the −(eV)²/2 term and reflection at the
	// ramp), 2e-5 here.
	if d := rel(J/V, g); d > 1e-4 {
		t.Errorf("Sharvin conductance %g, want %g (%.1e)", J/V, g, d)
	}
	// At finite bias with no layers the collector is an abrupt step down
	// by eV, transmitting 4k₀k_N/(k₀ + k_N)² (Griffiths problem 2.34).
	step := Structure{LeadMass: mGaAs}
	E, Vb := 0.02*eV, 0.05
	T, err := step.Transmission(E, Vb)
	if err != nil {
		t.Fatal(err)
	}
	k0, kN := math.Sqrt(E), math.Sqrt(E+Charge*Vb)
	if d := rel(T, 4*k0*kN/sq(k0+kN)); d > 1e-12 {
		t.Errorf("potential step: T %g (%.1e)", T, d)
	}
}

// The RTD's I(V): a peak where the resonance level, pulled down by about
// eV/2, falls through the emitter's band edge, then negative differential
// resistance. As a kronspice N-type element it carries the same current
// and every operating point dissipates (v·i ≥ 0: the NDR is not a source).
func TestRTDCurve(t *testing.T) {
	s := rtd()
	var vs []float64
	for v := 0.01; v <= 0.4+1e-12; v += 0.01 {
		vs = append(vs, v)
	}
	area := sq(10e-6)
	curve, err := s.Curve(area, vs)
	if err != nil {
		t.Fatal(err)
	}
	n := (len(curve)/2 - 1) / 2 // first pair of the V ≥ 0 half
	ip, vp, ndr := 0.0, 0.0, false
	for k := n; k < len(curve)/2; k++ {
		v, i := curve[2*k], curve[2*k+1]
		if i > ip {
			ip, vp = i, v
		}
		if k > n && i < curve[2*k-1] && v > vp {
			ndr = true
		}
	}
	Er, _ := resonance(t, s, 0.05*eV, 0.15*eV, 0)
	if !ndr || vp < 2*(Er-s.Fermi)/Charge || vp > 2*Er/Charge+0.05 {
		t.Errorf("peak %g V at %g A, NDR %v; expected between %g and %g V", vp, ip, ndr, 2*(Er-s.Fermi)/Charge, 2*Er/Charge)
	}
	// In kronspice: the element at its peak bias through a 0 V sense.
	c := build(t, func(b *circuit.Builder) {
		b.VoltageSource("V1", "a", "0", vp).NonlinearVC("D1", "a", "0", curve)
	})
	op, err := analysis.OP(c, analysis.Options{})
	if err != nil {
		t.Fatal(err)
	}
	el, ok := op.Element("D1")
	if !ok || rel(el.Current, ip) > 1e-9 || el.ModelSupplied != 0 || el.PowerAbsorbed <= 0 {
		t.Errorf("kronspice element %+v, Tsu–Esaki %g A", el, ip)
	}
	t.Logf("RTD (3/5/3 nm, 77 K): resonance %.1f meV, peak %.3g mA at %.2f V", Er/eV*1e3, ip*1e3, vp)
}

func TestShotNoise(t *testing.T) {
	G, T := 1e-3, 4.2
	if d := rel(ShotNoise(G, 0, T, 1), 4*Boltzmann*T*G); d > 1e-12 {
		t.Errorf("Johnson limit off by %g", d)
	}
	if d := rel(ShotNoise(G, 0.1, 0, 1), 2*Charge*G*0.1); d > 1e-12 {
		t.Errorf("Schottky limit off by %g", d)
	}
	// eV ≫ kT, F = ½: half the shot noise plus half the Johnson noise.
	if d := rel(ShotNoise(G, 0.1, T, 0.5), 2*Boltzmann*T*G+Charge*G*0.1); d > 1e-6 {
		t.Errorf("eV ≫ kT, F = ½: off by %g", d)
	}
}

func TestTunnelErrors(t *testing.T) {
	if _, err := (Structure{}).Transmission(1, 0); !errors.Is(err, ErrBadStructure) {
		t.Errorf("no lead mass: %v", err)
	}
	if _, err := rtd().CurrentDensity(-1); !errors.Is(err, ErrBadStructure) {
		t.Errorf("reverse bias: %v", err)
	}
	if _, err := rtd().Curve(1, []float64{0.2, 0.1}); !errors.Is(err, ErrBadStructure) {
		t.Errorf("descending biases: %v", err)
	}
}
