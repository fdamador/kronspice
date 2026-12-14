// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

import (
	"errors"
	"math"
	"math/cmplx"
	"testing"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

// Parallel RLC: κ = 1/RC exactly (the energy of the damped mode falls as
// e^(−t/RC)), shared between two resistors as their conductances.
func TestLossesParallelRLC(t *testing.T) {
	C, L, R1, R2 := 1e-12, 1e-9, 2e5, 6e5
	c := build(t, func(b *circuit.Builder) {
		b.Capacitor("C1", "a", "0", C).Inductor("L1", "a", "0", L).
			Resistor("R1", "a", "0", R1).Resistor("R2", "0", "a", R2)
	})
	r, err := Losses(c, LossOptions{Temperature: 0.05, Resistor: map[string]float64{"r2": 4}})
	if err != nil {
		t.Fatal(err)
	}
	m := r.Modes[0]
	k1, k2 := 1/(R1*C), 1/(R2*C)
	if rel(m.Kappa, k1+k2) > 1e-12 || rel(m.PerResistor["R1"], k1) > 1e-12 || rel(m.PerResistor["R2"], k2) > 1e-12 {
		t.Errorf("κ %g (%v), want %g + %g", m.Kappa, m.PerResistor, k1, k2)
	}
	w := 1 / math.Sqrt(L*C)
	occ := (k1*bose(w, 0.05) + k2*bose(w, 4)) / (k1 + k2)
	if rel(m.Occupation, occ) > 1e-12 || rel(m.Q, w/(k1+k2)) > 1e-12 {
		t.Errorf("n̄ %g (%g), Q %g", m.Occupation, occ, m.Q)
	}
}

// Two coupled tanks, a resistor on one: the first-order (participation)
// rates against the exact complex frequencies, roots of
// det(K − ω²C + iωG) = 0 found by Newton from each lossless mode. The
// energy decay rate is 2·Im ω; first order is good to O(1/Q).
func TestLossesTwoNodeExact(t *testing.T) {
	Ca, Cb, Cc, La, Lb, R := 1e-12, 1.3e-12, 0.2e-12, 2e-9, 1.7e-9, 3e4
	c := build(t, func(b *circuit.Builder) {
		b.Capacitor("CA", "a", "0", Ca).Capacitor("CB", "b", "0", Cb).Capacitor("CC", "a", "b", Cc).
			Inductor("LA", "a", "0", La).Inductor("LB", "b", "0", Lb).Resistor("R1", "a", "0", R)
	})
	r, err := Losses(c, LossOptions{})
	if err != nil {
		t.Fatal(err)
	}
	det := func(w complex128) complex128 {
		a11 := complex(1/La, 0) - w*w*complex(Ca+Cc, 0) + complex(0, 1)*w/complex(R, 0)
		a22 := complex(1/Lb, 0) - w*w*complex(Cb+Cc, 0)
		a12 := w * w * complex(Cc, 0)
		return a11*a22 - a12*a12
	}
	for _, m := range r.Modes {
		w := complex(m.Omega, 0)
		for it := 0; it < 60; it++ {
			h := w * 1e-7
			step := det(w) * 2 * h / (det(w+h) - det(w-h))
			w -= step
			if cmplx.Abs(step) < 1e-15*cmplx.Abs(w) {
				break
			}
		}
		exact := 2 * imag(w)
		if d := rel(m.Kappa, exact); d > 5/m.Q {
			t.Errorf("mode %.4g GHz: κ %g, exact %g (%.1e, 1/Q %.1e)", m.Omega/2/math.Pi/1e9, m.Kappa, exact, d, 1/m.Q)
		}
		t.Logf("mode %.5f GHz: Q %.1f, first order vs exact %.1e", m.Omega/2/math.Pi/1e9, m.Q, rel(m.Kappa, exact))
	}
	if _, err := Losses(c, LossOptions{Temperature: -1}); !errors.Is(err, ErrBadTemperature) {
		t.Errorf("negative temperature: %v", err)
	}
}

// displacedGround is the ground state of H − F·Φ in the energy basis of o:
// for a linear mode the coherent state with ⟨Φ⟩ = F·L.
func displacedGround(t *testing.T, o *Open, flux [][]complex128, F float64) [][]complex128 {
	n := len(o.Energies)
	M := newMat(2 * n)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			h := -complex(F, 0) * flux[i][j]
			if i == j {
				h += complex(o.Energies[i], 0)
			}
			M[i][j], M[i+n][j+n] = real(h), real(h)
			M[i][j+n], M[i+n][j] = -imag(h), imag(h)
		}
	}
	w, V, err := jacobiEigen(M)
	if err != nil {
		t.Fatal(err)
	}
	k := sortIdx(w)[0]
	psi := make([]complex128, n)
	for i := range psi {
		psi[i] = complex(V[i][k], V[i+n][k])
	}
	rho := zerosC(n)
	for i := range rho {
		for j := range rho {
			rho[i][j] = psi[i] * cmplx.Conj(psi[j])
		}
	}
	return rho
}

// The quantum ring-down of a coherent state in a parallel RLC against the
// classical transient (analysis.Tran with the same initial flux): the
// master equation gives Φ₀e^(−t/2RC)cos ω₀t; the circuit adds the
// O(1/2Q) quadrature term the secular approximation drops. The energy
// ledger (Alicki heat into R) closes to round-off.
func TestRingDownTwin(t *testing.T) {
	C, L := 1e-12, 1e-9
	w0 := 1 / math.Sqrt(L*C)
	Qf := 400.0
	R := Qf / (w0 * C)
	c := build(t, func(b *circuit.Builder) {
		b.Capacitor("C1", "a", "0", C).Inductor("L1", "a", "0", L).Resistor("R1", "a", "0", R)
	})
	o, nr, err := OpenNode(c, NonlinearOptions{Levels: 30, Basis: 70}, LossOptions{})
	if err != nil {
		t.Fatal(err)
	}
	phiZ := math.Sqrt(HBar * math.Sqrt(L/C) / 2)
	phi0 := 4 * phiZ // α = 2
	rho0 := displacedGround(t, o, nr.Flux, phi0/L)
	period := 2 * math.Pi / w0
	tau := R * C
	stop := 2 * tau
	tr, err := o.Evolve(rho0, stop, 4000, 40)
	if err != nil {
		t.Fatal(err)
	}
	if tr.LedgerResidual > 1e-12 {
		t.Errorf("quantum ledger residual %.2g", tr.LedgerResidual)
	}
	if p := o.Expect(tr, 0, nr.Flux); rel(p, phi0) > 1e-9 {
		t.Fatalf("initial ⟨Φ⟩ %g, want %g", p, phi0)
	}
	// Energy: E(t) − E_0 = (E(0) − E_0)e^(−t/RC) at T = 0.
	e0 := nr.Energies[0]
	last := len(tr.Time) - 1
	if d := rel(tr.Energy[last]-e0, (tr.Energy[0]-e0)*math.Exp(-stop/tau)); d > 1e-9 {
		t.Errorf("energy decay off by %.2g", d)
	}
	// Classical twin.
	b := circuit.NewBuilder("tran")
	b.Capacitor("C1", "a", "0", C).InductorIC("L1", "a", "0", L, phi0/L).Resistor("R1", "a", "0", R)
	ct, err := b.BuildTransient()
	if err != nil {
		t.Fatal(err)
	}
	wf, err := analysis.Tran(ct, analysis.TranSpec{Step: period / 2000, Stop: stop, MaxStep: period / 2000, UIC: true}, analysis.TranOptions{})
	if err != nil {
		t.Fatal(err)
	}
	iL, ok := wf.ElementCurrent("L1")
	if !ok {
		t.Fatal("no inductor current")
	}
	worst := 0.0
	j := 0
	for k, tk := range tr.Time {
		for j+1 < len(wf.Time) && wf.Time[j+1] <= tk {
			j++
		}
		if j+1 >= len(wf.Time) {
			break
		}
		s := (tk - wf.Time[j]) / (wf.Time[j+1] - wf.Time[j])
		cl := L * (iL[j] + s*(iL[j+1]-iL[j]))
		worst = math.Max(worst, math.Abs(o.Expect(tr, k, nr.Flux)-cl)/phi0)
	}
	if worst > 3/(2*Qf) {
		t.Errorf("⟨Φ⟩ vs classical ring-down: worst %.2g of Φ₀ (1/2Q %.2g)", worst, 1/(2*Qf))
	}
	t.Logf("ring-down Q %g: quantum vs transient %.2g of Φ₀ (1/2Q = %.2g), ledger %.1e", Qf, worst, 1/(2*Qf), tr.LedgerResidual)
}

// A quartic (nonlinear) oscillator on a warm resistor relaxes to the Gibbs
// state of its own anharmonic levels: detailed balance of the Callen–Welton
// spectrum, S(−ω)/S(ω) = e^(−ħω/kT).
func TestThermalizationNonlinear(t *testing.T) {
	w, Z := tankUnits()
	g := 0.05 * w / (HBar * Z * Z)
	phiZ := math.Sqrt(HBar * Z / 2)
	curve := quarticCurve(tL, g, 40*phiZ, 8001)
	T := 1.5 * HBar * w / Boltzmann
	c := build(t, func(b *circuit.Builder) {
		b.SmoothInductor("L1", "a", "0", curve, circuit.Waveform{}).Capacitor("C1", "a", "0", tC).
			Resistor("R1", "a", "0", 300/(w*tC))
	})
	o, nr, err := OpenNode(c, NonlinearOptions{Levels: 14, Basis: 80, Tol: 1e-6}, LossOptions{Temperature: T})
	if err != nil {
		t.Fatal(err)
	}
	p, err := o.Steady()
	if err != nil {
		t.Fatal(err)
	}
	z := 0.0
	for _, e := range nr.Energies {
		z += math.Exp(-(e - nr.Energies[0]) / (Boltzmann * T))
	}
	worst := 0.0
	for i, e := range nr.Energies {
		g := math.Exp(-(e-nr.Energies[0])/(Boltzmann*T)) / z
		worst = math.Max(worst, math.Abs(p[i]-g))
	}
	if worst > 1e-12 {
		t.Errorf("steady populations vs Gibbs: %.2g", worst)
	}
	// From the ground state the populations reach it in time.
	rho0 := zerosC(len(nr.Energies))
	rho0[0][0] = 1
	kappa := 1 / ((300 / (w * tC)) * tC) // 1/RC
	tr, err := o.Evolve(rho0, 40/kappa, 8000, 8000)
	if err != nil {
		t.Fatal(err)
	}
	last := tr.Rho[len(tr.Rho)-1]
	d := 0.0
	for i := range p {
		d = math.Max(d, math.Abs(real(last[i][i])-p[i]))
	}
	if d > 1e-6 || tr.LedgerResidual > 1e-12 {
		t.Errorf("relaxed populations off by %.2g, ledger %.2g", d, tr.LedgerResidual)
	}
}

// heat returns the steady heat flow into each bath for populations p.
func heat(o *Open, p []float64) []float64 {
	n := len(p)
	rho := zerosC(n)
	for i := range p {
		rho[i][i] = complex(p[i], 0)
	}
	h := make([]float64, len(o.Baths))
	o.derivative(0, rho, zerosC(n), h, nil)
	return h
}

// A tank between a hot and a cold resistor carries the heat current of a
// single bosonic channel: J = ħω·κ_hκ_c/(κ_h + κ_c)·(n̄_h − n̄_c) (weak
// coupling). It flows hot to cold and the two flows cancel (ledger).
func TestHeatTransport(t *testing.T) {
	C, L := 1e-12, 1e-9
	w0 := 1 / math.Sqrt(L*C)
	Rh, Rc := 5e5, 2e5
	Th, Tc := 0.5, 0.02
	c := build(t, func(b *circuit.Builder) {
		b.Capacitor("C1", "a", "0", C).Inductor("L1", "a", "0", L).
			Resistor("RH", "a", "0", Rh).Resistor("RC", "a", "0", Rc)
	})
	o, _, err := OpenNode(c, NonlinearOptions{Levels: 30, Basis: 70}, LossOptions{Resistor: map[string]float64{"rh": Th, "rc": Tc}})
	if err != nil {
		t.Fatal(err)
	}
	p, err := o.Steady()
	if err != nil {
		t.Fatal(err)
	}
	h := heat(o, p)
	kh, kc := 1/(Rh*C), 1/(Rc*C)
	want := HBar * w0 * kh * kc / (kh + kc) * (bose(w0, Th) - bose(w0, Tc))
	// Heat into the cold bath is +J, into the hot −J.
	if rel(h[1], want) > 1e-6 || rel(-h[0], want) > 1e-6 {
		t.Errorf("heat into RH %g, RC %g; want ∓%g", h[0], h[1], want)
	}
	t.Logf("heat current hot → cold %.4g W (n̄_h − n̄_c = %.4g)", want, want/(HBar*w0*kh*kc/(kh+kc)))
}

func TestOpenErrors(t *testing.T) {
	if _, err := NewOpen([]float64{1}, nil); !errors.Is(err, ErrNoModes) {
		t.Errorf("one level: %v", err)
	}
	if _, err := NewOpen([]float64{0, 1}, []Bath{{R: -1, Flux: zerosC(2)}}); !errors.Is(err, ErrLossTopology) {
		t.Errorf("negative R: %v", err)
	}
	c := build(t, func(b *circuit.Builder) {
		b.Capacitor("C1", "a", "0", 1e-12).Inductor("L1", "a", "0", 1e-9).Resistor("R1", "a", "0", -5)
	})
	if _, err := Losses(c, LossOptions{}); !errors.Is(err, ErrNotLossless) {
		t.Errorf("negative resistor: %v", err)
	}
}
