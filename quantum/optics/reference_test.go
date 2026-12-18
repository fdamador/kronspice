// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package optics

// Twins against QuTiP 5.4.0 and Qiskit 2.6.3: the numbers below were
// printed by internal/golden/ref/quantum_optics_ref.py.

import (
	"math"
	"math/cmplx"
	"testing"
)

func rel(a, b float64) float64 { return math.Abs(a-b) / math.Max(math.Abs(b), 1e-300) }

// A. Damped, detuned Jaynes–Cummings (thermal cavity, atom decay and
// dephasing) against qutip.mesolve and qutip.steadystate.
func TestQuTiPJaynesCummings(t *testing.T) {
	const nc, delta, g, kappa, nth, gamma, gphi = 8, 0.3, 1.0, 0.2, 0.1, 0.05, 0.1
	s, H, a, sm, err := JaynesCummings(nc, delta, g)
	if err != nil {
		t.Fatal(err)
	}
	jumps := Thermal("cavity", a, kappa, nth)
	jumps = append(jumps, Jump{"atom", sm.Scale(complex(math.Sqrt(gamma), 0))},
		Jump{"dephasing", sm.Dag().Mul(sm).Scale(complex(math.Sqrt(2*gphi), 0))})
	m, err := NewMaster(H, jumps, nil)
	if err != nil {
		t.Fatal(err)
	}
	psi, _ := s.Basis(1, 0)
	nOp := a.Dag().Mul(a)
	pOp := sm.Dag().Mul(sm)
	run, err := m.Evolve(Pure(psi), 10, 4000, 400, []*Op{nOp, pOp})
	if err != nil {
		t.Fatal(err)
	}
	wantN := []float64{0, 0.620552563987, 0.626539095537, 0.451762171259, 0.203147511478}
	wantP := []float64{1, 0.312877249140, 0.172669893716, 0.145858960294, 0.188344847750}
	at := map[float64]int{0: 0, 1: 1, 2: 2, 5: 3, 10: 4}
	worst := 0.0
	for i, tt := range run.Times {
		k, ok := at[math.Round(tt*1e6)/1e6]
		if !ok {
			continue
		}
		worst = math.Max(worst, math.Abs(run.Expect[0][i]-wantN[k]))
		worst = math.Max(worst, math.Abs(run.Expect[1][i]-wantP[k]))
	}
	if worst > 1e-9 {
		t.Errorf("JC trajectory differs from QuTiP by %.2e", worst)
	}
	if run.Residual > 1e-10 || run.TraceError > 1e-12 {
		t.Errorf("ledger residual %.2e, trace error %.2e", run.Residual, run.TraceError)
	}
	ss, err := m.Steady()
	if err != nil {
		t.Fatal(err)
	}
	n, p := real(nOp.Expect(ss)), real(pOp.Expect(ss))
	if rel(n, 0.082788857755) > 1e-9 || rel(p, 0.068844558774) > 1e-9 {
		t.Errorf("steady n %.12f p %.12f; QuTiP 0.082788857755, 0.068844558774", n, p)
	}
	t.Logf("JC vs QuTiP: max |Δ| %.1e over t ≤ 10; steady n %.12f, p %.12f; ledger %.1e; heat %v", worst, n, p, run.Residual, run.Heat)
}

// B. A coherently driven, damped cavity: steady state (analytic
// ε²/(Δ² + κ²/4)) and a time-dependent drive against qutip.mesolve.
func TestQuTiPDrivenCavity(t *testing.T) {
	const nc, d, eps, kappa = 15, 0.5, 0.3, 1.0
	s, err := NewSpace([]int{nc + 1}, -1)
	if err != nil {
		t.Fatal(err)
	}
	a, _ := s.Destroy(0)
	n := a.Dag().Mul(a)
	X := a.Add(a.Dag())
	jumps := []Jump{{"κ", a.Scale(complex(math.Sqrt(kappa), 0))}}
	m, _ := NewMaster(n.Scale(complex(d, 0)).Add(X.Scale(complex(eps, 0))), jumps, nil)
	ss, err := m.Steady()
	if err != nil {
		t.Fatal(err)
	}
	if got := real(n.Expect(ss)); rel(got, 0.18) > 1e-9 {
		t.Errorf("steady ⟨n⟩ %.12f, want 0.18", got)
	}
	drv := Drive{Name: "sin", X: X, F: func(t float64) float64 { return 0.3 * math.Sin(0.5*t) },
		DF: func(t float64) float64 { return 0.15 * math.Cos(0.5*t) }}
	m2, _ := NewMaster(n.Scale(complex(d, 0)), jumps, []Drive{drv})
	vac, _ := s.Basis(0)
	run, err := m2.Evolve(Pure(vac), 10, 4000, 2000, []*Op{n})
	if err != nil {
		t.Fatal(err)
	}
	want := []float64{0, 0.149828244041, 0.176145177308}
	for i, w := range want {
		if math.Abs(run.Expect[0][i]-w) > 1e-9 {
			t.Errorf("t = %g: ⟨n⟩ %.12f, QuTiP %.12f", run.Times[i], run.Expect[0][i], w)
		}
	}
	if run.Residual > 1e-9 {
		t.Errorf("ledger residual %.2e (work %v heat %v)", run.Residual, run.Work, run.Heat)
	}
	t.Logf("driven cavity: ⟨n⟩(5) %.12f, ⟨n⟩(10) %.12f; work %.6f, heat %.6f, residual %.1e",
		run.Expect[0][1], run.Expect[0][2], run.Work[0], run.Heat[0], run.Residual)
}

// C. CHSH with a type-II SPDC source (r = 0.3, multi-pair terms to three
// pairs), detectors of 80 % efficiency and 1e-4 dark counts, against the
// same experiment built in QuTiP with exponentiated mode generators.
func TestQuTiPSPDCBellTest(t *testing.T) {
	E, S, coinc, lost, err := chshSPDC(0.3, 0.8, 1e-4, 6)
	if err != nil {
		t.Fatal(err)
	}
	if rel(lost, 2.417192702097726e-04) > 1e-9 {
		t.Errorf("truncation lost %.15e, QuTiP 2.417192702097726e-04", lost)
	}
	want := [4]float64{-0.712469751007, 0.712469751007, -0.712469751007, -0.712469751007}
	for i := range want {
		if math.Abs(E[i]-want[i]) > 1e-11 {
			t.Errorf("E[%d] %.12f, QuTiP %.12f", i, E[i], want[i])
		}
	}
	if rel(coinc, 1.022909683223e-01) > 1e-10 || math.Abs(S-2.849879004029) > 1e-10 {
		t.Errorf("S %.12f coinc %.12e; QuTiP 2.849879004029, 1.022909683223e-01", S, coinc)
	}
	t.Logf("SPDC CHSH: S = %.12f (QuTiP 2.849879004029), coincidence probability %.6e per gate", S, coinc)
}

// D. A heralded single photon from a two-mode squeezed source
// (r = 0.4, idler counter η = 0.5 reading one photon): herald probability,
// signal mean number and g⁽²⁾(0) against QuTiP.
func TestQuTiPHeraldedPhoton(t *testing.T) {
	s, err := NewSpace([]int{7, 7}, -1)
	if err != nil {
		t.Fatal(err)
	}
	src, err := TwoModeSqueezed(s, 0, 1, 0.4)
	if err != nil {
		t.Fatal(err)
	}
	rho, p, err := Heralded(s, src, 1, 0.5)
	if err != nil {
		t.Fatal(err)
	}
	a, _ := s.Destroy(0)
	n := real(a.Dag().Mul(a).Expect(rho))
	g2 := real(a.Dag().Mul(a.Dag()).Mul(a).Mul(a).Expect(rho)) / (n * n)
	if rel(p, 0.071743687958) > 1e-10 || rel(n, 1.155586423090) > 1e-10 || rel(g2, 0.260193566203) > 1e-10 {
		t.Errorf("herald p %.12f ⟨n⟩ %.12f g2 %.12f; QuTiP 0.071743687958, 1.155586423090, 0.260193566203", p, n, g2)
	}
	t.Logf("heralded photon: p %.12f, ⟨n_s⟩ %.12f, g⁽²⁾(0) %.12f", p, n, g2)
}

// E. Qiskit: the ideal Bell state analyzed by the optical network (one
// pair, perfect detectors) equals Qiskit's statevector correlators, and a
// dual-rail single photon through beam splitters and phase shifters equals
// the RY/P qubit circuit.
func TestQiskitTwins(t *testing.T) {
	s, err := Modes(4, 2)
	if err != nil {
		t.Fatal(err)
	}
	hv, _ := s.Basis(1, 0, 0, 1)
	vh, _ := s.Basis(0, 1, 1, 0)
	psi := make([]complex128, s.Dim())
	for i := range psi {
		psi[i] = (hv[i] - vh[i]) / complex(math.Sqrt2, 0)
	}
	cases := []struct{ ta, tb, want float64 }{
		{0, math.Pi / 8, -0.707106781186547},
		{0, 3 * math.Pi / 8, 0.707106781186547},
		{math.Pi / 4, math.Pi / 8, -0.707106781186547},
		{math.Pi / 4, 3 * math.Pi / 8, -0.707106781186547},
		{0.3, 1.1, 0.029199522301289},
	}
	dets := []Detector{{0, 1, 0}, {1, 1, 0}, {2, 1, 0}, {3, 1, 0}}
	for _, c := range cases {
		net := NewNetwork(4).BeamSplitter(0, 1, c.ta, 0).BeamSplitter(2, 3, c.tb, 0)
		out, err := net.Transform(s, psi)
		if err != nil {
			t.Fatal(err)
		}
		pr, _ := Clicks(s, Populations(out), dets)
		E, _ := Correlation(pr, 0, 1, 2, 3)
		if math.Abs(E-c.want) > 1e-13 {
			t.Errorf("E(%g, %g) = %.15f, Qiskit %.15f", c.ta, c.tb, E, c.want)
		}
	}
	net := NewNetwork(2).BeamSplitter(0, 1, 0.37, 0).PhaseShift(1, 1.1).BeamSplitter(0, 1, 0.81, 0).
		PhaseShift(1, -0.4).BeamSplitter(0, 1, 0.2, 0)
	U, _ := net.Unitary()
	want := []complex128{complex(0.352137310072558, -0.208434766109729), complex(0.900578481153513, -0.146671955106889)}
	for j := range want {
		if cmplx.Abs(U[j][0]-want[j]) > 1e-14 {
			t.Errorf("dual-rail amplitude %d: %v, Qiskit %v", j, U[j][0], want[j])
		}
	}
}
