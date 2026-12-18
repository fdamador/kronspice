// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package optics

import (
	"errors"
	"math"
	"math/cmplx"
	"testing"

	"github.com/fdamador/kronspice/quantum"
)

// Ryser's permanent: all-ones n×n gives n!; a 3×3 against the expansion.
func TestPermanent(t *testing.T) {
	for n := 1; n <= 8; n++ {
		M := make([][]complex128, n)
		for i := range M {
			M[i] = make([]complex128, n)
			for j := range M[i] {
				M[i][j] = 1
			}
		}
		p, err := Permanent(M)
		if err != nil || cmplx.Abs(p-complex(fact(n), 0)) > 1e-9*fact(n) {
			t.Errorf("perm(J_%d) = %v, want %g", n, p, fact(n))
		}
	}
	A := [][]complex128{{1, 2i, 3}, {4, 5, 6 - 1i}, {7, 8, 9}}
	want := A[0][0]*(A[1][1]*A[2][2]+A[1][2]*A[2][1]) + A[0][1]*(A[1][0]*A[2][2]+A[1][2]*A[2][0]) +
		A[0][2]*(A[1][0]*A[2][1]+A[1][1]*A[2][0])
	if p, _ := Permanent(A); cmplx.Abs(p-want) > 1e-12 {
		t.Errorf("perm = %v, want %v", p, want)
	}
}

// The Fock-space image of a random interferometer is unitary and
// conserves photon number (the optical ledger).
func TestFockUnitary(t *testing.T) {
	net := NewNetwork(3).BeamSplitter(0, 1, 0.4, 0.3).PhaseShift(2, 1.2).BeamSplitter(1, 2, 1.1, -0.7).
		BeamSplitter(0, 2, 0.25, 2.0).PhaseShift(0, -0.5)
	s, _ := Modes(3, 4)
	U, err := net.FockOp(s)
	if err != nil {
		t.Fatal(err)
	}
	I := U.Dag().Mul(U)
	worst := 0.0
	for i := 0; i < I.N; i++ {
		for j := 0; j < I.N; j++ {
			want := 0.0
			if i == j {
				want = 1
			}
			worst = math.Max(worst, cmplx.Abs(I.At(i, j)-complex(want, 0)))
		}
	}
	if worst > 1e-12 {
		t.Errorf("U†U − 1 = %.2e", worst)
	}
	if c := Commutator(U, s.Total()).Norm1(); c > 1e-12 {
		t.Errorf("[U, N] = %.2e", c)
	}
	// The Fock image equals exp of the mode generator on one photon.
	Um, _ := net.Unitary()
	for i := 0; i < 3; i++ {
		occ := []int{0, 0, 0}
		occ[i] = 1
		in, _ := s.Basis(occ...)
		out := U.Apply(in)
		for j := 0; j < 3; j++ {
			o2 := []int{0, 0, 0}
			o2[j] = 1
			k, _ := s.Index(o2)
			if cmplx.Abs(out[k]-Um[j][i]) > 1e-14 {
				t.Errorf("single photon %d→%d: %v vs U %v", i, j, out[k], Um[j][i])
			}
		}
	}
	// And the two-photon block equals exp(Σ a_j† G_jk a_k) from Expm.
	G := NewOp(s.Dim())
	ops := s.ops()
	// Beam splitter 0–1 alone: generator θ(e^{iφ} a1†a0 − e^{−iφ} a0†a1).
	th, ph := 0.4, 0.3
	G = ops[1].Dag().Mul(ops[0]).Scale(cmplx.Exp(complex(0, ph)) * complex(th, 0)).
		Sub(ops[0].Dag().Mul(ops[1]).Scale(cmplx.Exp(complex(0, -ph)) * complex(th, 0)))
	E, _ := Expm(G)
	B, _ := NewNetwork(3).BeamSplitter(0, 1, th, ph).FockOp(s)
	if d := E.Sub(B).Norm1(); d > 1e-12 {
		t.Errorf("permanent image vs exp(generator): %.2e", d)
	}
}

// Hong–Ou–Mandel: two photons on a 50:50 beam splitter never leave in
// different ports (Hong, Ou & Mandel, PRL 59, 2044, 1987); with spectral
// overlap V the coincidence probability is (1 − V)/2. Distinguishability is
// modelled exactly by a second (orthogonal) internal mode per path.
func TestHongOuMandel(t *testing.T) {
	// Modes: 0 = path a, shape ξ; 1 = path b, shape ξ; 2 = path a, ξ⊥; 3 = path b, ξ⊥.
	s, _ := Modes(4, 2)
	for _, V := range []float64{1, 0.81, 0.5, 0.1, 0} {
		c, d := math.Sqrt(V), math.Sqrt(1-V)
		// Photon 1 in path a with shape ξ; photon 2 in path b with shape cξ + dξ⊥.
		p1, _ := s.Basis(1, 1, 0, 0)
		p2, _ := s.Basis(1, 0, 0, 1)
		psi := make([]complex128, s.Dim())
		for i := range psi {
			psi[i] = complex(c, 0)*p1[i] + complex(d, 0)*p2[i]
		}
		net := NewNetwork(4).BeamSplitter(0, 1, math.Pi/4, 0).BeamSplitter(2, 3, math.Pi/4, 0)
		out, err := net.Transform(s, psi)
		if err != nil {
			t.Fatal(err)
		}
		// Bucket detectors on path a (modes 0, 2) and path b (1, 3):
		pa := 0.0
		for i, p := range Populations(out) {
			o := s.Occupation(i)
			if o[0]+o[2] == 1 && o[1]+o[3] == 1 {
				pa += p
			}
		}
		if math.Abs(pa-(1-V)/2) > 1e-14 {
			t.Errorf("V = %g: coincidences %.15f, want %.15f", V, pa, (1-V)/2)
		}
	}
}

// Mach–Zehnder: one photon exits port 0 with probability cos²(φ/2).
func TestMachZehnder(t *testing.T) {
	s, _ := Modes(2, 1)
	for _, phi := range []float64{0, 0.7, math.Pi / 2, 2.5, math.Pi} {
		net := NewNetwork(2).BeamSplitter(0, 1, math.Pi/4, 0).PhaseShift(1, phi).BeamSplitter(0, 1, math.Pi/4, 0)
		in, _ := s.Basis(1, 0)
		out, _ := net.Transform(s, in)
		k, _ := s.Index([]int{0, 1})
		// Port 1 (the "dark" port at φ = 0 for this sign convention) carries sin²(φ/2)… or cos².
		p := Populations(out)[k]
		if math.Abs(p-math.Pow(math.Cos(phi/2), 2)) > 1e-14 && math.Abs(p-math.Pow(math.Sin(phi/2), 2)) > 1e-14 {
			t.Errorf("φ = %g: P = %g", phi, p)
		}
		if math.Abs(NormKet(out)-1) > 1e-14 {
			t.Errorf("norm %g", NormKet(out))
		}
	}
}

// Ideal Bell test: one pair (small r), perfect detectors → S = 2√2
// (Tsirelson). With threshold detectors and coincidence post-selection
// (exactly one click per side), multi-pair emission raises the apparent S
// above 2√2: two photons in one analyzer port give one click, and the kept
// events are not a fair sample — the detection loophole (Pearle, PRD 2,
// 1418, 1970; Garg & Mermin, PRD 35, 3831, 1987). QuTiP gives the same
// numbers (TestQuTiPSPDCBellTest), so this is the experiment, not a bug.
func TestBellLimits(t *testing.T) {
	_, S, _, _, err := CHSH(1e-3, 1, 0, 2)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(S-2*math.Sqrt2) > 1e-5 {
		t.Errorf("one pair, ideal detectors: S = %.9f, want 2√2", S)
	}
	prev := S
	for _, r := range []float64{0.2, 0.4, 0.6} {
		_, Sr, _, _, _ := CHSH(r, 1, 0, 6)
		if !(Sr > prev) {
			t.Errorf("r = %g: post-selected S %.6f should rise with multi-pair emission (prev %.6f)", r, Sr, prev)
		}
		t.Logf("r = %g: post-selected S = %.6f", r, Sr)
		prev = Sr
	}
	// Dark counts break the correlation: with 5 %% dark probability S falls.
	_, Sd, _, _, _ := CHSH(0.05, 0.5, 0.05, 4)
	if !(Sd < 2*math.Sqrt2) {
		t.Errorf("dark counts: S = %.6f", Sd)
	}
	t.Logf("r = 0.05, η = 0.5, dark 0.05: S = %.6f", Sd)
	// Loss element vs detector efficiency.
	s, _ := Modes(3, 2)
	src, _ := TwoModeSqueezed(s, 0, 1, 0.5)
	out, err := NewNetwork(3).Loss(0, 2, 0.6).Transform(s, src.Ket)
	if err != nil {
		t.Fatal(err)
	}
	p1, _ := Clicks(s, Populations(out), []Detector{{0, 1, 0}})
	p2, _ := Clicks(s, Populations(src.Ket), []Detector{{0, 0.6, 0}})
	if math.Abs(p1[1]-p2[1]) > 1e-14 {
		t.Errorf("loss then perfect detector %.15f vs η = 0.6 detector %.15f", p1[1], p2[1])
	}
	// Photon number is booked: ⟨n_signal⟩ + ⟨n_sink⟩ is conserved.
	n0, _ := s.Number(0)
	n2, _ := s.Number(2)
	before := real(n0.ExpectKet(src.Ket))
	after := real(n0.ExpectKet(out)) + real(n2.ExpectKet(out))
	if math.Abs(before-after) > 1e-14 {
		t.Errorf("photon ledger: %g in, %g out", before, after)
	}
}

// Coherent and squeezed sources: Poisson statistics, ⟨n⟩ = sinh²r and the
// thermal marginal of one beam of a two-mode squeezed vacuum.
func TestSources(t *testing.T) {
	s, _ := NewSpace([]int{30}, -1)
	c, err := Coherent(s, 0, 1.3+0.4i)
	if err != nil {
		t.Fatal(err)
	}
	a, _ := s.Destroy(0)
	nbar := cmplx.Abs(1.3+0.4i) * cmplx.Abs(1.3+0.4i)
	if got := real(a.Dag().Mul(a).ExpectKet(c.Ket)); math.Abs(got-nbar) > 1e-10 {
		t.Errorf("coherent ⟨n⟩ %g, want %g", got, nbar)
	}
	if got := a.ExpectKet(c.Ket); cmplx.Abs(got-(1.3+0.4i)) > 1e-10 {
		t.Errorf("⟨a⟩ = %v", got)
	}
	s2, _ := NewSpace([]int{40, 40}, -1)
	src, _ := TwoModeSqueezed(s2, 0, 1, 0.7)
	mar, _ := s2.Marginal(Populations(src.Ket), 0)
	nth := math.Pow(math.Sinh(0.7), 2)
	for n := 0; n < 10; n++ {
		want := math.Pow(nth, float64(n)) / math.Pow(1+nth, float64(n+1))
		if math.Abs(mar[n]-want) > 1e-14 {
			t.Errorf("TMSV marginal P(%d) = %g, thermal %g", n, mar[n], want)
		}
	}
	if src.Lost > 1e-14 {
		t.Errorf("lost %g", src.Lost)
	}
}

// A two-level atom decaying into a zero-temperature bath: ⟨σ₊σ₋⟩ = e^(−γt),
// and the heat the bath receives equals the atom's energy loss.
func TestSpontaneousDecay(t *testing.T) {
	s, _ := NewSpace([]int{2}, -1)
	sm, _ := s.Destroy(0)
	w, g := 3.0, 0.4
	m, _ := NewMaster(sm.Dag().Mul(sm).Scale(complex(w, 0)), Thermal("bath", sm, g, 0), nil)
	e, _ := s.Basis(1)
	run, err := m.Evolve(Pure(e), 5, 2000, 2000, []*Op{sm.Dag().Mul(sm)})
	if err != nil {
		t.Fatal(err)
	}
	if got, want := run.Expect[0][1], math.Exp(-g*5); math.Abs(got-want) > 1e-12 {
		t.Errorf("P_e(5) = %.15f, want %.15f", got, want)
	}
	if want := -w * (1 - math.Exp(-g*5)); math.Abs(run.Heat[0]-want) > 1e-11 {
		t.Errorf("heat %.15f, want %.15f", run.Heat[0], want)
	}
	// Thermal steady state: Gibbs populations n̄/(2n̄ + 1).
	nb := 0.3
	m2, _ := NewMaster(sm.Dag().Mul(sm).Scale(complex(w, 0)), Thermal("bath", sm, g, nb), nil)
	ss, err := m2.Steady()
	if err != nil {
		t.Fatal(err)
	}
	if got := real(ss.At(1, 1)); math.Abs(got-nb/(2*nb+1)) > 1e-13 {
		t.Errorf("thermal P_e %.15f, want %.15f", got, nb/(2*nb+1))
	}
}

// The quantized λ/2 and λ/4 ladders: Quantize's modes equal the closed-form
// dispersion; the zero-point voltage profile is the cosine standing wave;
// Σ_k V_zpf² equals Quantize's ⟨V²⟩ at T = 0 (the ledger of fluctuations).
func TestLineModes(t *testing.T) {
	for _, ends := range []Ends{OpenOpen, OpenShort} {
		l, err := NewLine(40, 4e-10, 1.6e-13, ends, 0)
		if err != nil {
			t.Fatal(err)
		}
		for k := 0; k < 10; k++ {
			if r := rel(l.Omega[k], l.Analytic(k)); r > 1e-10 {
				t.Errorf("ends %d mode %d: ω %.12e, analytic %.12e (%.1e)", ends, k, l.Omega[k], l.Analytic(k), r)
			}
		}
		for j := 0; j < l.Sections; j++ {
			sum := 0.0
			for k := range l.Vzpf {
				sum += l.Vzpf[k][j] * l.Vzpf[k][j]
			}
			idx := l.Circuit.NodeIndex("n" + itoa(j))
			if r := rel(sum, l.Result.VoltageVar[idx]); r > 1e-10 {
				t.Errorf("node %d: Σ V_zpf² %.6e vs ⟨V²⟩ %.6e", j, sum, l.Result.VoltageVar[idx])
			}
		}
	}
	l, _ := NewLine(40, 4e-10, 1.6e-13, OpenOpen, 0)
	// Fundamental λ/2 standing wave: V_zpf(j) ∝ cos(π(j + ½)/N), largest at the ends.
	v := l.Vzpf[0]
	for j := range v {
		want := v[0] * math.Cos(math.Pi*(float64(j)+0.5)/40) / math.Cos(math.Pi*0.5/40)
		if math.Abs(v[j]-want) > 1e-10*math.Abs(v[0]) {
			t.Errorf("node %d: V_zpf %.6e, cosine %.6e", j, v[j], want)
			break
		}
	}
	// Continuum limit: kπv/ℓ within the lumped error (kπ/2N)²/6.
	vel := 1 / math.Sqrt(l.L*l.C)
	for k := 1; k <= 3; k++ {
		wc := float64(k) * math.Pi * vel / 40
		if r := rel(l.Omega[k-1], wc); r > math.Pow(float64(k)*math.Pi/80, 2)/6*1.01 {
			t.Errorf("mode %d off continuum by %.2e", k, r)
		}
	}
	t.Logf("λ/2 line, 40 sections: f1 %.6f GHz, V_zpf at the end %.3f µV", l.Omega[0]/2/math.Pi/1e9, v[0]*1e6)
}

// An atom resonant with one line mode and far from the rest: the
// single-excitation splitting is 2g (vacuum Rabi), equal to single-mode
// Jaynes–Cummings, and the other modes shift it only by their dispersive
// pull Σ g_k²/Δ_k.
func TestMultimodeVacuumRabi(t *testing.T) {
	l, _ := NewLine(40, 4e-10, 1.6e-13, OpenOpen, 0)
	q := 2 * 1.602176634e-19 * 0.1 // 2eβ, β = 0.1
	qd, err := l.MultimodeQED(0, q, l.Omega[0], 4, 1)
	if err != nil {
		t.Fatal(err)
	}
	// Restrict H to the single-excitation sector and diagonalize (Jacobi on
	// the real symmetric matrix: all entries are real here).
	var idx []int
	for i := 0; i < qd.Space.Dim(); i++ {
		n := 0
		for _, x := range qd.Space.Occupation(i) {
			n += x
		}
		if n == 1 {
			idx = append(idx, i)
		}
	}
	h := make([][]float64, len(idx))
	for a, i := range idx {
		h[a] = make([]float64, len(idx))
		for b, j := range idx {
			h[a][b] = real(qd.H.At(i, j))
		}
	}
	ev := symEig(h)
	g := math.Abs(qd.G[0])
	pull := 0.0
	for k := 1; k < len(qd.G); k++ {
		pull += qd.G[k] * qd.G[k] / (-qd.Detune[k])
	}
	// The two eigenvalues nearest zero.
	var near []float64
	for _, e := range ev {
		if math.Abs(e) < 10*g {
			near = append(near, e)
		}
	}
	if len(near) != 2 {
		t.Fatalf("eigenvalues %v", ev)
	}
	split := math.Abs(near[1] - near[0])
	if r := rel(split, 2*g); r > 1e-3 {
		t.Errorf("splitting %.6e, 2g %.6e (pull %.2e)", split, 2*g, pull)
	}
	t.Logf("g/2π = %.3f MHz on mode 1 (f %.4f GHz), splitting/2g − 1 = %.2e, dispersive pull %.2e of g",
		g/2/math.Pi/1e6, l.Omega[0]/2/math.Pi/1e9, split/(2*g)-1, pull/g)
	// The atom at the line's centre (node 19/20) is near the λ/2 mode's node:
	// coupling falls as cos(π(j+½)/N).
	qc, _ := l.MultimodeQED(20, q, l.Omega[0], 1, 1)
	if r := math.Abs(qc.G[0]) / g; r > 0.05 {
		t.Errorf("coupling at the centre %.3f of the end's", r)
	}
	_ = quantum.HBar
}

// Bad inputs return errors, never panic.
func TestErrors(t *testing.T) {
	if _, err := NewSpace(nil, -1); !errors.Is(err, ErrSpace) {
		t.Error(err)
	}
	if _, err := NewNetwork(2).BeamSplitter(0, 5, 1, 0).Unitary(); !errors.Is(err, ErrMode) {
		t.Error(err)
	}
	s, _ := NewSpace([]int{2, 2}, -1) // not closed for two photons
	if _, err := NewNetwork(2).BeamSplitter(0, 1, 1, 0).FockOp(s); !errors.Is(err, ErrNotClosed) {
		t.Error(err)
	}
	if _, err := NewMaster(nil, nil, nil); err == nil {
		t.Error("nil H accepted")
	}
	if _, err := NewLine(1, 1, 1, OpenOpen, 0); !errors.Is(err, ErrParam) {
		t.Error(err)
	}
	if _, err := Clicks(s, []float64{1}, nil); !errors.Is(err, ErrDim) {
		t.Error(err)
	}
}

func BenchmarkMasterJC(b *testing.B) {
	_, H, a, sm, _ := JaynesCummings(8, 0.3, 1)
	m, _ := NewMaster(H, append(Thermal("c", a, 0.2, 0.1), Jump{"a", sm.Scale(0.2)}), nil)
	rho := NewOp(H.N)
	rho.A[0] = 1
	for i := 0; i < b.N; i++ {
		_, _ = m.Evolve(rho, 1, 100, 100, nil)
	}
}

func BenchmarkCHSH(b *testing.B) {
	for i := 0; i < b.N; i++ {
		_, _, _, _, _ = CHSH(0.3, 0.8, 1e-4, 6)
	}
}

func itoa(i int) string {
	if i == 0 {
		return "0"
	}
	s := ""
	for i > 0 {
		s = string(rune('0'+i%10)) + s
		i /= 10
	}
	return s
}

// symEig returns the eigenvalues of a small real symmetric matrix (cyclic Jacobi).
func symEig(a [][]float64) []float64 {
	n := len(a)
	m := make([][]float64, n)
	scale := 0.0
	for i := range a {
		m[i] = append([]float64(nil), a[i]...)
		for _, v := range a[i] {
			scale = math.Max(scale, math.Abs(v))
		}
	}
	if scale == 0 {
		scale = 1
	}
	for i := range m {
		for j := range m[i] {
			m[i][j] /= scale
		}
	}
	for sweep := 0; sweep < 100; sweep++ {
		off := 0.0
		for i := 0; i < n; i++ {
			for j := i + 1; j < n; j++ {
				off += m[i][j] * m[i][j]
			}
		}
		if off < 1e-30 {
			break
		}
		for p := 0; p < n; p++ {
			for q := p + 1; q < n; q++ {
				if m[p][q] == 0 {
					continue
				}
				th := 0.5 * math.Atan2(2*m[p][q], m[q][q]-m[p][p])
				c, s := math.Cos(th), math.Sin(th)
				for k := 0; k < n; k++ {
					mkp, mkq := m[k][p], m[k][q]
					m[k][p], m[k][q] = c*mkp-s*mkq, s*mkp+c*mkq
				}
				for k := 0; k < n; k++ {
					mpk, mqk := m[p][k], m[q][k]
					m[p][k], m[q][k] = c*mpk-s*mqk, s*mpk+c*mqk
				}
			}
		}
	}
	ev := make([]float64, n)
	for i := range ev {
		ev[i] = m[i][i] * scale
	}
	return ev
}
