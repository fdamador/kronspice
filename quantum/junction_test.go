// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

import (
	"errors"
	"math"
	"testing"

	"github.com/fdamador/kronspice/circuit"
)

const hGHz = Planck * 1e9 // energy of 1 GHz [J]

// capFor gives the capacitance with charging energy E_C = e²/2C.
func capFor(EC float64) float64 { return Charge * Charge / (2 * EC) }

// icFor gives the critical current with Josephson energy E_J = I_cΦ₀/2π.
func icFor(EJ float64) float64 { return EJ * 2 * math.Pi / fluxQuantum }

func transmon(t testing.TB, EC, EJ float64) *circuit.Circuit {
	return build(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": icFor(EJ)}).
			Josephson("J1", "a", "0", "q").Capacitor("CS", "a", "0", capFor(EC))
	})
}

func buildT(t testing.TB, f func(b *circuit.Builder)) *circuit.Circuit {
	t.Helper()
	b := circuit.NewBuilder("q")
	f(b)
	c, err := b.BuildTransient()
	if err != nil {
		t.Fatal(err)
	}
	return c
}

// Transmon regime (E_J/E_C = 50) against Koch et al. 2007: E₀₁ ≈ √(8E_JE_C)
// − E_C and α ≈ −E_C (eq. 2.11, asymptotic), and the charge dispersion
// ε_m ≈ (−1)^m E_C 2^(4m+5)/m! √(2/π) (E_J/2E_C)^(m/2+3/4) e^(−√(8E_J/E_C))
// (eq. 2.17).
func TestTransmonKoch(t *testing.T) {
	EC := 0.25 * hGHz
	for _, ratio := range []float64{20, 50} {
		EJ := ratio * EC
		r, err := QuantizeJunction(transmon(t, EC, EJ), JunctionOptions{OffsetCharge: 0.25})
		if err != nil {
			t.Fatal(err)
		}
		if rel(r.EC, EC) > 1e-12 || rel(r.EJ, EJ) > 1e-12 {
			t.Fatalf("E_C %g E_J %g", r.EC, r.EJ)
		}
		e01 := r.Energies[1] - r.Energies[0]
		koch := math.Sqrt(8*EJ*EC) - EC
		// The next asymptotic term is O(E_C·√(E_C/E_J)).
		if d := rel(e01, koch); d > 0.6*EC/koch*math.Sqrt(EC/EJ) {
			t.Errorf("E_J/E_C %g: E01 %g GHz, Koch %g GHz", ratio, e01/hGHz, koch/hGHz)
		}
		if d := rel(r.Anharmonicity, -EC); d > 1.5*math.Sqrt(EC/EJ) {
			t.Errorf("E_J/E_C %g: α = %g GHz, −E_C = %g GHz", ratio, r.Anharmonicity/hGHz, -EC/hGHz)
		}
		for m := 0; m < 2; m++ {
			lg, _ := math.Lgamma(float64(m + 1))
			eps := math.Pow(-1, float64(m)) * EC * math.Pow(2, float64(4*m+5)) / math.Exp(lg) *
				math.Sqrt(2/math.Pi) * math.Pow(EJ/(2*EC), float64(m)/2+0.75) * math.Exp(-math.Sqrt(8*EJ/EC))
			// Eq. 2.17 is asymptotic in E_J/E_C: 27 % off for ε_1 at 20,
			// 17 % at 50.
			tolEps := 0.2
			if ratio < 30 {
				tolEps = 0.35
			}
			if d := rel(r.ChargeDispersion[m], eps); d > tolEps {
				t.Errorf("E_J/E_C %g: ε_%d = %g, Koch %g (%.2f)", ratio, m, r.ChargeDispersion[m], eps, d)
			}
		}
		t.Logf("E_J/E_C %g: f01 %.5f GHz (Koch %.5f), α %.4f GHz, ε0/h %.3g Hz, ε1/h %.3g Hz",
			ratio, e01/hGHz, koch/hGHz, r.Anharmonicity/hGHz, r.ChargeDispersion[0]/Planck, r.ChargeDispersion[1]/Planck)
	}
}

// Cooper-pair box (E_J ≪ E_C) at its degeneracy point n_g = ½: the two
// charge states split by E_J (Bouchiat et al. 1998), corrections only at
// order (E_J/E_C)².
func TestCooperPairBox(t *testing.T) {
	EC := 10 * hGHz
	EJ := 0.05 * EC
	r, err := QuantizeJunction(transmon(t, EC, EJ), JunctionOptions{OffsetCharge: 0.5})
	if err != nil {
		t.Fatal(err)
	}
	if d := rel(r.Energies[1]-r.Energies[0], EJ); d > 3e-3 {
		t.Errorf("splitting %g, E_J %g (%.1e)", r.Energies[1]-r.Energies[0], EJ, d)
	}
	// Away from degeneracy, at n_g = 0, the first excitation is 4E_C.
	r0, err := QuantizeJunction(transmon(t, EC, EJ), JunctionOptions{})
	if err != nil {
		t.Fatal(err)
	}
	if d := rel(r0.Energies[1]-r0.Energies[0], 4*EC); d > 1e-3 {
		t.Errorf("n_g = 0: E01 %g, 4E_C %g", r0.Energies[1]-r0.Energies[0], 4*EC)
	}
}

// Extended (black-box, Fock basis of the linearized mode) against periodic
// (charge basis) for the same transmon: in the transmon regime they differ
// only by the charge dispersion, whose band centre the charge basis gives
// at n_g = ¼.
func TestBlackBoxSingleTransmon(t *testing.T) {
	EC := 0.25 * hGHz
	EJ := 60 * EC
	c := transmon(t, EC, EJ)
	cb, err := QuantizeJunction(c, JunctionOptions{OffsetCharge: 0.25})
	if err != nil {
		t.Fatal(err)
	}
	bb, err := QuantizeJunctions(c, JunctionsOptions{Cutoff: 40, Levels: 5, Tol: 1e-5})
	if err != nil {
		t.Fatal(err)
	}
	worst := 0.0
	for i := 0; i < 4; i++ {
		a := cb.Energies[i+1] - cb.Energies[i]
		b := bb.Energies[i+1] - bb.Energies[i]
		worst = math.Max(worst, rel(b, a))
	}
	// The extended basis is capped inside the central well (26 states
	// here, Periodic), which limits it to about 1e-5 on the fifth level.
	if !bb.Periodic || worst > 2e-5 {
		t.Errorf("periodic %v, black-box vs charge basis: worst transition %.2g", bb.Periodic, worst)
	}
	t.Logf("transmon E_J/E_C 60: f01 %.6f GHz both ways, worst transition %.1e, zero-point phase %.4f",
		(bb.Energies[1]-bb.Energies[0])/hGHz, worst, bb.Participation[0][0])
}

// rf SQUID (βL = 2πLI_c/Φ₀ = 0.5): the oscillator-basis solver with the
// cosine sampled on a grid and the black-box solver with exact
// displacement matrix elements solve the same Hamiltonian two ways.
func TestRFSQUIDTwoWays(t *testing.T) {
	EC := 1 * hGHz
	L := 1e-9
	Ic := 0.5 * fluxQuantum / (2 * math.Pi * L)
	c := build(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": Ic}).
			Josephson("J1", "a", "0", "q").Capacitor("CS", "a", "0", capFor(EC)).Inductor("L1", "a", "0", L)
	})
	nl, err := QuantizeNonlinear(c, NonlinearOptions{Levels: 5, Basis: 60})
	if err != nil {
		t.Fatal(err)
	}
	bb, err := QuantizeJunctions(c, JunctionsOptions{Cutoff: 30, Levels: 5, Tol: 1e-10})
	if err != nil {
		t.Fatal(err)
	}
	worst := 0.0
	for i := range nl.Energies {
		worst = math.Max(worst, rel(bb.Energies[i], nl.Energies[i]))
	}
	if bb.Periodic || worst > 1e-9 {
		t.Errorf("rf SQUID: periodic %v, worst level %.2g", bb.Periodic, worst)
	}
	t.Logf("rf SQUID: f01 %.6f GHz, α %.4f MHz, two solvers %.1e", (nl.Energies[1]-nl.Energies[0])/hGHz, nl.Anharmonicity/hGHz*1e3, worst)
}

// Fluxonium at half a flux quantum (E_J/h 4, E_C/h 1, E_L/h 1 GHz, the
// double well), against an independent sinc-DVR in φ for
// H = 4E_C n² + ½E_L φ² − E_J cos(φ − π).
func TestFluxonium(t *testing.T) {
	EC, EJ, EL := 1*hGHz, 4*hGHz, 1*hGHz
	L := (fluxQuantum / (2 * math.Pi)) * (fluxQuantum / (2 * math.Pi)) / EL
	c := build(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": icFor(EJ)}).
			Josephson("J1", "a", "0", "q").Capacitor("CS", "a", "0", capFor(EC)).Inductor("L1", "a", "0", L)
	})
	r, err := QuantizeNonlinear(c, NonlinearOptions{Levels: 4, Basis: 160, FluxBias: fluxQuantum / 2, Tol: 1e-7})
	if err != nil {
		t.Fatal(err)
	}
	// DVR reference.
	n, xm := 501, 30.0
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
			H[i][j] = 4 * EC * tk / (dx * dx)
		}
		H[i][i] += 0.5*EL*x*x + EJ*(1-math.Cos(x-math.Pi))
	}
	w, _, err := jacobiEigen(H)
	if err != nil {
		t.Fatal(err)
	}
	o := sortIdx(w)
	for i := 0; i < 3; i++ {
		got := r.Energies[i+1] - r.Energies[i]
		want := w[o[i+1]] - w[o[i]]
		if d := rel(got, want); d > 1e-6 {
			t.Errorf("fluxonium transition %d: %g GHz, DVR %g GHz (%.1e)", i, got/hGHz, want/hGHz, d)
		}
	}
	t.Logf("fluxonium at Φ₀/2: f01 %.5f GHz, f12 %.5f GHz", (r.Energies[1]-r.Energies[0])/hGHz, (r.Energies[2]-r.Energies[1])/hGHz)
}

// A transmon capacitively coupled to an LC resonator, black-box against an
// independent solver in the charge ⊗ Fock basis built straight from the
// capacitance matrix: H = ½(C⁻¹)₁₁Q_t² + (C⁻¹)₁₂Q_tQ_r + ½(C⁻¹)₂₂Q_r² +
// Φ_r²/2L_r − E_J cos φ, Q_t = 2e(n − n_g).
func TestTransmonResonator(t *testing.T) {
	EC := 0.25 * hGHz
	EJ := 60 * EC
	Ct, Cg, Cr := capFor(EC), 5e-15, 0.5e-12
	wr := 2 * math.Pi * 7e9
	Lr := 1 / (wr * wr * Cr)
	c := build(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": icFor(EJ)}).
			Josephson("J1", "t", "0", "q").Capacitor("CT", "t", "0", Ct).
			Capacitor("CG", "t", "r", Cg).Capacitor("CR", "r", "0", Cr).Inductor("LR", "r", "0", Lr)
	})
	bb, err := QuantizeJunctions(c, JunctionsOptions{Cutoff: 17, Levels: 6, Tol: 1e-6})
	if err != nil {
		t.Fatal(err)
	}
	// Independent solver.
	a11, a12, a22 := Ct+Cg, -Cg, Cr+Cg
	det := a11*a22 - a12*a12
	i11, i12, i22 := a22/det, -a12/det, a11/det
	Z := math.Sqrt(Lr * i22)
	wq := math.Sqrt(i22 / Lr)
	qz := math.Sqrt(HBar / (2 * Z))
	Nq, Nf, ng := 15, 14, 0.25
	dq := 2*Nq + 1
	D := dq * Nf
	H := newMat(D)
	at := func(n, m int) int { return (n+Nq)*Nf + m }
	for n := -Nq; n <= Nq; n++ {
		q := 2 * Charge * (float64(n) - ng)
		for m := 0; m < Nf; m++ {
			s := at(n, m)
			H[s][s] = 0.5*i11*q*q + HBar*wq*(float64(m)+0.5)
			if n+1 <= Nq {
				u := at(n+1, m)
				H[s][u], H[u][s] = -EJ/2, -EJ/2
			}
			if m+1 < Nf {
				u := at(n, m+1)
				v := i12 * q * qz * math.Sqrt(float64(m+1))
				H[s][u], H[u][s] = v, v
			}
		}
	}
	w, _, err := jacobiEigen(H)
	if err != nil {
		t.Fatal(err)
	}
	o := sortIdx(w)
	worst := 0.0
	for i := 0; i < 5; i++ {
		got := bb.Energies[i+1] - bb.Energies[0]
		want := w[o[i+1]] - w[o[0]]
		worst = math.Max(worst, rel(got, want))
	}
	if worst > 1e-6 {
		t.Errorf("transmon + resonator: worst excitation %.2g", worst)
	}
	// Dispersive shift χ: the resonator line moves with the qubit state.
	t.Logf("transmon + resonator: excitations %.6f %.6f %.6f GHz, vs charge⊗Fock %.1e, dim %d",
		(bb.Energies[1]-bb.Energies[0])/hGHz, (bb.Energies[2]-bb.Energies[0])/hGHz, (bb.Energies[3]-bb.Energies[0])/hGHz, worst, bb.Dim)
}

// The cosine's displacement matrix elements: ⟨0|cos φ|0⟩ = e^(−φ_zpf²/2)
// and D is unitary on the full space (checked on a large cutoff's corner).
func TestDisplacement(t *testing.T) {
	b := 0.7
	D := displacement(complex(0, b), 60)
	if math.Abs(real(D[0][0])-math.Exp(-b*b/2)) > 1e-15 {
		t.Errorf("⟨0|D|0⟩ %v", D[0][0])
	}
	for m := 0; m < 10; m++ {
		for n := 0; n < 10; n++ {
			s := complex(0, 0)
			for k := 0; k < 60; k++ {
				s += D[k][m] * complexConj(D[k][n])
			}
			want := complex(0, 0)
			if m == n {
				want = 1
			}
			if d := s - want; real(d)*real(d)+imag(d)*imag(d) > 1e-24 {
				t.Errorf("D†D[%d][%d] = %v", m, n, s)
			}
		}
	}
}

func complexConj(z complex128) complex128 { return complex(real(z), -imag(z)) }

func TestJunctionErrors(t *testing.T) {
	c := build(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": 1e-6, "rn": 100}).
			Josephson("J1", "a", "0", "q").Capacitor("CS", "a", "0", 1e-13)
	})
	if _, err := QuantizeJunction(c, JunctionOptions{}); !errors.Is(err, ErrNotLossless) {
		t.Errorf("shunt R: %v", err)
	}
	tr := transmon(t, 0.25*hGHz, 50*0.25*hGHz)
	if _, err := QuantizeNonlinear(tr, NonlinearOptions{}); !errors.Is(err, ErrPeriodic) {
		t.Errorf("periodic through the oscillator solver: %v", err)
	}
	// Two islands joined only by a junction and capacitors: a free mode.
	two := buildT(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": 1e-8}).
			Josephson("J1", "a", "b", "q").Capacitor("C1", "a", "0", 1e-13).Capacitor("C2", "b", "0", 1e-13)
	})
	if _, err := QuantizeJunctions(two, JunctionsOptions{}); !errors.Is(err, ErrPeriodic) {
		t.Errorf("free island: %v", err)
	}
}

// The evolved transmon of examples/transmon_topology against scqubits
// 4.x (Groszkowski & Koch, Quantum 5, 583, 2021), Transmon(EJ, EC,
// ng = 0.25, ncut = 40), run 2026-12-12: f01 = 5.019160461274696 GHz,
// α = −0.2498989950208994 GHz.
func TestScqubitsTwin(t *testing.T) {
	area := 0.5006735061011467 + 0.5367594736100573
	C := 8.156445946321201e-14 + 3.1698503752037686e-15
	c := build(t, func(b *circuit.Builder) {
		b.Model("q", "jj", map[string]float64{"icrit": 30e-9 * area, "cap": 2e-15 * area}).
			Josephson("J1", "a", "0", "q").Capacitor("C1", "a", "0", C)
	})
	r, err := QuantizeJunction(c, JunctionOptions{OffsetCharge: 0.25})
	if err != nil {
		t.Fatal(err)
	}
	f01 := (r.Energies[1] - r.Energies[0]) / Planck / 1e9
	a := r.Anharmonicity / Planck / 1e9
	if rel(f01, 5.019160461274696) > 1e-9 || rel(a, -0.2498989950208994) > 1e-8 {
		t.Errorf("f01 %.12f GHz, α %.12f GHz; scqubits 5.019160461275, −0.249898995021", f01, a)
	}
	t.Logf("kronspice vs scqubits: f01 %.12f GHz (%.1e), α %.12f GHz (%.1e)", f01, rel(f01, 5.019160461274696), a, rel(a, -0.2498989950208994))
}
