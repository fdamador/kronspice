// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

import (
	"errors"
	"math"
	"testing"

	"github.com/fdamador/kronspice/analysis"
)

// A free Gaussian packet spreads as σ(t) = σ₀√(1 + (ħt/2mσ₀²)²), and
// Crank–Nicolson keeps its norm and energy to round-off.
func TestFreePacketSpreading(t *testing.T) {
	dx := 0.1e-9
	l := Lattice{N: 1200, X0: -60e-9, Dx: dx, Mass: mGaAs}
	s0 := 30 * dx
	psi := l.Gaussian(0, s0, 0)
	E0 := l.Energy(psi)
	tau := 2 * mGaAs * s0 * s0 / HBar // σ doubles by t = √3 τ
	out, err := l.CrankNicolson(psi, tau/400, 1200)
	if err != nil {
		t.Fatal(err)
	}
	tt := 3 * tau
	_, s := l.Moments(out)
	want := s0 * math.Sqrt(1+sq(tt/tau))
	// Lattice and time-step errors are O((Δx/σ)², (ωdt)²): 1e-3 here.
	if d := rel(s, want); d > 2e-3 {
		t.Errorf("spread %g nm, analytic %g nm (%.1e)", s*1e9, want*1e9, d)
	}
	if d := math.Abs(l.Norm(out) - 1); d > 1e-12 {
		t.Errorf("norm drift %.2g", d)
	}
	if d := rel(l.Energy(out), E0); d > 1e-11 {
		t.Errorf("energy drift %.2g", d)
	}
	t.Logf("free packet: σ %.4f nm at 3τ (analytic %.4f), norm drift %.1e", s*1e9, want*1e9, math.Abs(l.Norm(out)-1))
}

// A coherent state of the harmonic oscillator stays coherent: ⟨x⟩ follows
// x₀cos ωt and the spread stays √(ħ/2mω).
func TestCoherentStateHO(t *testing.T) {
	dx := 0.2e-9
	n := 800
	l := Lattice{N: n, X0: -float64(n/2) * dx, Dx: dx, Mass: mGaAs}
	w := 2e13
	l.Potential = make([]float64, n)
	for j := range l.Potential {
		x := l.X(j)
		l.Potential[j] = 0.5 * mGaAs * w * w * x * x
	}
	s0 := math.Sqrt(HBar / (2 * mGaAs * w))
	x0 := 3 * s0
	psi := l.Gaussian(x0, s0, 0)
	period := 2 * math.Pi / w
	steps := 2000
	worstX, worstS := 0.0, 0.0
	cur := psi
	for q := 1; q <= 4; q++ {
		var err error
		cur, err = l.CrankNicolson(cur, period/4/float64(steps), steps)
		if err != nil {
			t.Fatal(err)
		}
		m, s := l.Moments(cur)
		worstX = math.Max(worstX, math.Abs(m-x0*math.Cos(w*float64(q)*period/4))/x0)
		worstS = math.Max(worstS, math.Abs(s-s0)/s0)
	}
	if worstX > 2e-3 || worstS > 2e-3 {
		t.Errorf("coherent state: ⟨x⟩ off by %.2g of x₀, spread by %.2g", worstX, worstS)
	}
	t.Logf("coherent state over one period: ⟨x⟩ %.1e of x₀, σ %.1e", worstX, worstS)
}

// A packet hitting a square barrier: the transmitted probability equals
// ∫|φ(k)|²·T(k) dk with Q5's transfer-matrix T, on two lattices.
func TestTunnellingPacket(t *testing.T) {
	U0, a := 0.2*eV, 1e-9
	E0 := 0.12 * eV
	k0 := math.Sqrt(2*mGaAs*E0) / HBar
	s0 := 8e-9
	bar := Structure{Layers: []Layer{{a, U0, mGaAs}}, LeadMass: mGaAs}
	// Reference: Gaussian-weighted transfer-matrix transmission.
	ref, norm := 0.0, 0.0
	for i := -4000; i <= 4000; i++ {
		k := k0 + float64(i)*(6/(2*s0))/4000
		if k <= 0 {
			continue
		}
		wgt := math.Exp(-2 * s0 * s0 * sq(k-k0))
		T, err := bar.Transmission(HBar*HBar*k*k/(2*mGaAs), 0)
		if err != nil {
			t.Fatal(err)
		}
		ref += wgt * T
		norm += wgt
	}
	ref /= norm
	tFly := 130e-9 // until the slow components have passed
	run := func(dx float64) float64 {
		L := 240e-9
		n := int(L / dx)
		l := Lattice{N: n, X0: -L / 2, Dx: dx, Mass: mGaAs, Potential: make([]float64, n)}
		for j := range l.Potential {
			if x := l.X(j); x >= 0 && x < a-1e-6*dx {
				l.Potential[j] = U0
			}
		}
		psi := l.Gaussian(-50e-9, s0, k0)
		v := HBar * k0 / mGaAs
		tEnd := tFly / v
		steps := int(tEnd / (0.02 * HBar / E0))
		out, err := l.CrankNicolson(psi, tEnd/float64(steps), steps)
		if err != nil {
			t.Fatal(err)
		}
		pt := 0.0
		for j, p := range out {
			if l.X(j) >= a {
				pt += sq(real(p)) + sq(imag(p))
			}
		}
		return pt * dx
	}
	p1 := run(0.1e-9)
	p2 := run(0.05e-9)
	d1, d2 := rel(p1, ref), rel(p2, ref)
	// The rest is the slow tail of the packet still near the barrier.
	if d1 > 2e-4 || d2 > 2e-4 {
		t.Errorf("transmitted %.5f (Δx 0.1 nm), %.5f (0.05 nm), transfer matrix %.5f", p1, p2, ref)
	}
	t.Logf("tunnelling: P_T %.5f, %.5f against transfer matrix %.5f (errors %.1e, %.1e)", p1, p2, ref, d1, d2)
}

// The same evolution as a kronspice circuit: capacitors and gyrator VCCS
// integrated by .TRAN (trapezoidal = Crank–Nicolson). The packet's moments
// equal the native solver's, and the capacitors' stored energy, ½C|ψ|²,
// is the conserved probability.
func TestSchrodingerNetworkTwin(t *testing.T) {
	dx := 0.2e-9
	l := Lattice{N: 120, X0: -12e-9, Dx: dx, Mass: mGaAs}
	s0 := 2e-9
	psi := l.Gaussian(-3e-9, s0, 0.08/dx)
	tau := 2 * mGaAs * s0 * s0 / HBar
	tEnd := 1.5 * tau
	ref, err := l.CrankNicolson(psi, tEnd/3000, 3000)
	if err != nil {
		t.Fatal(err)
	}
	C, scale := 1e-12, 1.0
	c, err := l.Network(psi, C, scale)
	if err != nil {
		t.Fatal(err)
	}
	wf, err := analysis.Tran(c, analysis.TranSpec{Step: tEnd / 200, Stop: tEnd, MaxStep: tEnd / 3000, UIC: true},
		analysis.TranOptions{TrTol: 1, ChgTol: 1e-24})
	if err != nil {
		t.Fatal(err)
	}
	last := len(wf.Time) - 1
	volt := func(k int) func(string) float64 {
		return func(n string) float64 { v, _ := wf.NodeVoltage(n); return v[k] }
	}
	got := l.State(volt(last), scale)
	m1, s1 := l.Moments(ref)
	m2, s2 := l.Moments(got)
	if math.Abs(m1-m2) > 1e-3*s0 || rel(s1, s2) > 1e-3 {
		t.Errorf("kronspice ⟨x⟩ %g σ %g, native %g σ %g", m2, s2, m1, s1)
	}
	// Probability ledger along the run.
	worst := 0.0
	for k := range wf.Time {
		worst = math.Max(worst, math.Abs(l.Norm(l.State(volt(k), scale))-1))
	}
	if worst > 1e-4 {
		t.Errorf("kronspice probability drift %.2g", worst)
	}
	t.Logf("network twin: ⟨x⟩ %.4f vs %.4f nm, σ %.4f vs %.4f nm, probability drift %.1e over %d steps",
		m2*1e9, m1*1e9, s2*1e9, s1*1e9, worst, len(wf.Time))
}

func TestLatticeErrors(t *testing.T) {
	if _, err := (Lattice{N: 2, Dx: 1, Mass: 1}).CrankNicolson(make([]complex128, 2), 1, 1); !errors.Is(err, ErrBadGrid) {
		t.Errorf("N = 2: %v", err)
	}
	l := Lattice{N: 10, Dx: 1e-10, Mass: mGaAs}
	if _, err := l.CrankNicolson(make([]complex128, 9), 1e-15, 1); !errors.Is(err, ErrBadGrid) {
		t.Errorf("short state: %v", err)
	}
	if _, err := l.Network(make([]complex128, 10), 0, 1); !errors.Is(err, ErrBadGrid) {
		t.Errorf("zero C: %v", err)
	}
}
