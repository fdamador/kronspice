// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package kron

import (
	"math"
	"math/cmplx"
	"testing"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
	"github.com/fdamador/kronspice/exchange"
)

// Induction motor parameters for the tests below.
const (
	imLs, imLr, imM = 0.05, 0.052, 0.046
	imRs, imRr      = 0.6, 0.9
	imP             = 2
)

var imOmega = 2 * math.Pi * 50

// inductionFrameII is the primitive machine of p pole pairs referred by
// MultiFrame to stator axes: the rotor pair turned by R(−p·θ).
func inductionFrameII(t *testing.T, ls, lr, m float64, p int) *FrameII {
	t.Helper()
	mm, err := OnShafts([]*circuit.MachineSpec{primitiveMachine(ls, lr, m, p)}, []int{0}, 1)
	if err != nil {
		t.Fatal(err)
	}
	f, err := MultiFrame(mm, Rotation(4, 1, []PairRotation{{Pair: [2]int{2, 3}, P: []float64{float64(p)}}}))
	if err != nil {
		t.Fatal(err)
	}
	return f
}

func cmaxDiff(a, b []complex128) float64 {
	w := 0.0
	for i := range a {
		w = math.Max(w, cmplx.Abs(a[i]-b[i]))
	}
	return w
}

// MultiFrame with one coordinate is RotatingFrame (Epilogue eqs. 6–9).
func TestMultiFrameEqualsRotatingFrame(t *testing.T) {
	f := inductionFrameII(t, imLs, imLr, imM, imP)
	s2, err := RotatingFrame(primitiveMachine(imLs, imLr, imM, imP), RotorFrame(4, [][2]int{{2, 3}}, imP))
	if err != nil {
		t.Fatal(err)
	}
	for i := 0; i < 4; i++ {
		for j := 0; j < 4; j++ {
			if math.Abs(f.L[i][j]-s2.L0[i][j]) > 1e-15 || math.Abs(f.G[0][i][j]-s2.G[i][j]) > 1e-14 {
				t.Fatalf("(%d,%d): L %g vs %g, G %g vs %g", i, j, f.L[i][j], s2.L0[i][j], f.G[0][i][j], s2.G[i][j])
			}
		}
	}
}

// Kron's absolute-frequency tensor (Epilogue eqs. 28–34) on the induction
// motor: along the sequence axes n = diag(1, 1, s, 2 − s) with s = 1 − pν,
// the equivalent circuit Z = n⁻¹R + jX is the textbook R_r/s circuit, and
// its currents are those of the frame-II(b) machine at speed; the torque
// satisfies ω_r·T = (1 − s)/s · rotor loss and the power balance closes.
func TestAbsoluteFrequencyInductionMotor(t *testing.T) {
	f := inductionFrameII(t, imLs, imLr, imM, imP)
	r := []float64{imRs, imRs, imRr, imRr}
	pairs := [][2]int{{0, 1}, {2, 3}}
	// Balanced two-phase supply: v_α = cos ωt, v_β = sin ωt.
	v := []complex128{1, -1i, 0, 0}
	for _, nu := range []float64{0, 0.2, 0.47, 0.6} { // ν = ω_r/ω (mechanical)
		wr := nu * imOmega
		s := 1 - imP*nu
		z, err := MachineAC(f, r, imOmega, []float64{wr})
		if err != nil {
			t.Fatal(err)
		}
		i, err := SolveC(z, v)
		if err != nil {
			t.Fatal(err)
		}
		eq, err := Absolute(f, r, imOmega, []float64{wr}, pairs)
		if err != nil {
			t.Fatal(err)
		}
		// Slips: stator 1, rotor s on one sequence and 2 − s on the other.
		got := eq.Slip
		if math.Abs(got[0]-1) > 1e-12 || math.Abs(got[1]-1) > 1e-12 ||
			!(math.Abs(got[2]-s) < 1e-12 && math.Abs(got[3]-(2-s)) < 1e-12 ||
				math.Abs(got[3]-s) < 1e-12 && math.Abs(got[2]-(2-s)) < 1e-12) {
			t.Fatalf("ν %g: slips %v, want 1, 1, %g, %g", nu, got, s, 2-s)
		}
		fwd := 2 // rotor axis with slip s
		if math.Abs(got[3]-s) < 1e-12 {
			fwd = 3
		}
		sf := fwd - 2 // the stator axis of the same sequence
		xs, xr, xm := imOmega*imLs, imOmega*imLr, imOmega*imM
		want := [2][2]complex128{{complex(imRs, xs), complex(0, xm)}, {complex(0, xm), complex(imRr/s, xr)}}
		idx := [2]int{sf, fwd}
		for a := 0; a < 2; a++ {
			for b := 0; b < 2; b++ {
				if d := cmplx.Abs(eq.Z[idx[a]][idx[b]] - want[a][b]); d > 1e-9*cmplx.Abs(want[a][b])+1e-12 {
					t.Fatalf("ν %g: Z(%d,%d) = %v, R_r/s circuit %v", nu, a, b, eq.Z[idx[a]][idx[b]], want[a][b])
				}
			}
		}
		// The two sequences do not couple.
		for _, a := range idx {
			for b := 0; b < 4; b++ {
				if b != idx[0] && b != idx[1] && cmplx.Abs(eq.Z[a][b]) > 1e-12 {
					t.Fatalf("ν %g: sequences couple, Z(%d,%d) = %v", nu, a, b, eq.Z[a][b])
				}
			}
		}
		// n⁻¹·e = Z·iₛ: the sequence currents of the machine at speed.
		sh := cconjT(eq.S)
		is := make([]complex128, 4)
		es := make([]complex128, 4)
		for a := 0; a < 4; a++ {
			for b := 0; b < 4; b++ {
				is[a] += sh[a][b] * i[b]
				es[a] += sh[a][b] * v[b]
			}
			es[a] /= complex(eq.Slip[a], 0)
		}
		ze := make([]complex128, 4)
		for a := 0; a < 4; a++ {
			for b := 0; b < 4; b++ {
				ze[a] += eq.Z[a][b] * is[b]
			}
		}
		if d := cmaxDiff(ze, es); d > 1e-12 {
			t.Fatalf("ν %g: n⁻¹e − Z·iₛ = %g", nu, d)
		}
		// Only the forward sequence carries current.
		if cmplx.Abs(is[1-sf]) > 1e-12 || cmplx.Abs(is[5-fwd]) > 1e-12 {
			t.Fatalf("ν %g: backward sequence current %v", nu, is)
		}
		// Torque and power balance.
		tq := f.Torques(i)[0]
		lossR := 0.5 * imRr * (cmplx.Abs(i[2])*cmplx.Abs(i[2]) + cmplx.Abs(i[3])*cmplx.Abs(i[3]))
		lossS := 0.5 * imRs * (cmplx.Abs(i[0])*cmplx.Abs(i[0]) + cmplx.Abs(i[1])*cmplx.Abs(i[1]))
		pin := 0.0
		for a := range v {
			pin += 0.5 * real(cmplx.Conj(v[a])*i[a])
		}
		if d := pin - lossS - lossR - wr*tq; math.Abs(d) > 1e-12*math.Abs(pin) {
			t.Errorf("ν %g: power balance off by %g of %g", nu, d, pin)
		}
		// Air-gap power P_ag = rotor loss / s; T = P_ag / ω_sync,
		// ω_sync = ω/p (the R_r/s circuit's torque).
		if d := tq - lossR/s/(imOmega/imP); math.Abs(d) > 1e-12*math.Abs(tq) {
			t.Errorf("ν %g: torque %g, R_r/s circuit %g", nu, tq, lossR/s/(imOmega/imP))
		}
		t.Logf("ν %.2f: slip %.2f, T %.6g N·m, P_in %.6g W", nu, s, tq, pin)
	}
}

// The N element's AC model at speed (device.Machine.LoadAC) is Kron's
// machine at speed: kronspice's AC analysis of the frame-II(b) motor with
// its shaft held at ω_r gives the stator currents of MachineAC.
func TestMachineACTwin(t *testing.T) {
	s2, err := RotatingFrame(primitiveMachine(imLs, imLr, imM, imP), RotorFrame(4, [][2]int{{2, 3}}, imP))
	if err != nil {
		t.Fatal(err)
	}
	f := &FrameII{L: s2.L0, G: [][][]float64{s2.G}}
	r := []float64{imRs, imRs, imRr, imRr}
	for _, wr := range []float64{0, 40, 120} {
		c, err := circuit.NewBuilder("induction motor at speed").Domain(exchange.Mechanical, "w").
			MachineModel("mm", s2).
			Add(circuit.Element{Kind: circuit.VoltageSource, Name: "VA", ACMag: 1}, "sa", "0").
			Add(circuit.Element{Kind: circuit.VoltageSource, Name: "VB", ACMag: 1, ACPhase: -90}, "sb", "0").
			Resistor("RSA", "sa", "ia", imRs).Resistor("RSB", "sb", "ib", imRs).
			Resistor("RRA", "ra", "0", imRr).Resistor("RRB", "rb", "0", imRr).
			Machine("N1", "mm", [][2]string{{"ia", "0"}, {"ib", "0"}, {"ra", "0"}, {"rb", "0"}}, "w", "0").
			VoltageSource("VW", "w", "0", wr).Build()
		if err != nil {
			t.Fatal(err)
		}
		res, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 1, FStart: 50, FStop: 50}, analysis.Options{})
		if err != nil {
			t.Fatal(err)
		}
		z, _ := MachineAC(f, r, imOmega, []float64{wr})
		want, _ := SolveC(z, []complex128{1, -1i, 0, 0})
		for k, name := range []string{"RSA", "RSB", "RRA", "RRB"} {
			ik, _ := res.ElementCurrent(name)
			w := want[k]
			if k >= 2 {
				w = -w // the rotor resistors carry the winding current from 0 to the node
			}
			if d := cmplx.Abs(ik[0] - w); d > 1e-9*cmplx.Abs(want[0]) {
				t.Errorf("ω_r %g: I(%s) = %v, Kron %v", wr, name, ik[0], w)
			}
		}
	}
}

// cascade is two induction machines in cascade (Kron 1951 Ch. 9–11, the
// interconnection of Epilogue eqs. 12–13): machine 1 (p1 pole pairs) on
// shaft 0 with its stator α, β (axes 0, 1) supplied; its rotor a, b wired
// to machine 2's stator α, β (one mesh per phase, axes 2, 3, through rm);
// machine 2 (p2 pole pairs) on shaft s2 with its rotor (axes 4, 5) shorted
// through rr. sign = ±1 is the wiring of the second phase (+1: a–α, b–β;
// −1: b to β reversed).
func cascade(t *testing.T, p1, p2 int, shafts, s2 int, sign float64) (*FrameII, *MultiMachine, [][]float64) {
	t.Helper()
	m1 := primitiveMachine(imLs, imLr, imM, p1)
	m2 := primitiveMachine(imLs, imLr, imM, p2)
	mm, err := OnShafts([]*circuit.MachineSpec{m1, m2}, []int{0, s2}, shafts)
	if err != nil {
		t.Fatal(err)
	}
	// Interconnection: 8 physical windings, 6 meshes.
	c := make([][]float64, 8)
	for i := range c {
		c[i] = make([]float64, 6)
	}
	c[0][0], c[1][1] = 1, 1    // stator 1
	c[2][2], c[4][2] = 1, 1    // rotor 1 a – stator 2 α
	c[3][3], c[5][3] = 1, sign // rotor 1 b – stator 2 β
	c[6][4], c[7][5] = 1, 1    // rotor 2
	// The mesh pair (2, 3) turns with rotor 1; rotor 2 turns with rotor 1
	// plus its own shaft. sign −1 reverses machine 2's phase sequence.
	pm := make([]float64, shafts)
	pr := make([]float64, shafts)
	pm[0] = float64(p1)
	pr[0] = float64(p1)
	pr[s2] += sign * float64(p2)
	frame := Compose(c, Rotation(6, shafts, []PairRotation{{Pair: [2]int{2, 3}, P: pm}, {Pair: [2]int{4, 5}, P: pr}}))
	if sign < 0 {
		// With the β wire reversed machine 2 sees the mesh pair reflected,
		// diag(1, −1); reflecting its rotor pair the same way makes the
		// coupling M·R(−p2·θ), constant in axes turned by p1θ1 − p2θ2.
		refl := make([][]float64, 6)
		for i := range refl {
			refl[i] = make([]float64, 6)
			refl[i][i] = 1
		}
		refl[5][5] = -1
		frame = Compose(rmul(c, refl), Rotation(6, shafts, []PairRotation{{Pair: [2]int{2, 3}, P: pm}, {Pair: [2]int{4, 5}, P: pr}}))
	}
	f, err := MultiFrame(mm, frame)
	if err != nil {
		t.Fatal(err)
	}
	return f, mm, c
}

// Frames III and IV on the cascade: in axes that turn with rotor 1, the
// interconnected group has constant inductances and one speed matrix per
// shaft, and on two shafts the first shaft's speed matrix acts on machine
// 2's windings: the free frame's Φ·pθ_f of Epilogue eq. 12. On one shaft
// the cumulative cascade (sign +1) runs without torque at ω/(p1 + p2) and
// the differential one (−1) at ω/(p1 − p2), the classical cascade speeds;
// the absolute-frequency tensor gives the three slips 1, s1, s2 of eq. 29.
func TestFramesIIIIVCascade(t *testing.T) {
	const p1, p2 = 2, 1
	rLossless := []float64{imRs, imRs, 0, 0, imRr, imRr}
	v := []complex128{1, -1i, 0, 0, 0, 0}
	for _, sign := range []float64{1, -1} {
		f, _, _ := cascade(t, p1, p2, 1, 0, sign)
		wsync := imOmega / (p1 + sign*p2)
		torque := func(w float64, r []float64) float64 {
			z, err := MachineAC(f, r, imOmega, []float64{w})
			if err != nil {
				t.Fatal(err)
			}
			i, err := SolveC(z, v)
			if err != nil {
				t.Fatal(err)
			}
			return f.Torques(i)[0]
		}
		t0 := torque(0, rLossless)
		if ts := torque(wsync, rLossless); math.Abs(ts) > 1e-9*math.Abs(t0) {
			t.Errorf("sign %+g: torque %g at ω/(p1 %+d·p2) = %g rad/s (standstill %g)", sign, ts, int(sign), wsync, t0)
		}
		// Slips along the sequence axes: stator 1, then s1 = 1 − p1ν for
		// the inter-machine meshes and s2 = s1 − sign·p2ν for rotor 2.
		nu := 0.3 * wsync / imOmega
		eq, err := Absolute(f, rLossless, imOmega, []float64{nu * imOmega}, [][2]int{{0, 1}, {2, 3}, {4, 5}})
		if err != nil {
			t.Fatal(err)
		}
		s1 := 1 - p1*nu
		s2 := s1 - sign*p2*nu
		if !near12(eq.Slip[0], 1) || !near12(eq.Slip[2], s1) && !near12(eq.Slip[3], s1) || !near12(eq.Slip[4], s2) && !near12(eq.Slip[5], s2) {
			t.Errorf("sign %+g: slips %v, want 1, %g, %g", sign, eq.Slip, s1, s2)
		}
		t.Logf("sign %+g: no-torque speed %.4f rad/s = ω/(p1 %+d·p2); slips at 0.3 of it %v", sign, wsync, int(sign), eq.Slip)
	}
	// Two shafts: shaft 0's speed matrix reaches machine 2's rotor, the
	// free-frame term; the power balance holds at any pair of speeds.
	f, _, _ := cascade(t, p1, p2, 2, 1, 1)
	free := 0.0
	for a := 4; a < 6; a++ {
		for b := 0; b < 6; b++ {
			free = math.Max(free, math.Abs(f.G[0][a][b]))
		}
	}
	if free == 0 {
		t.Error("no free-frame speed term of shaft 1 in machine 2's rotor rows")
	}
	r := []float64{imRs, imRs, 0.4, 0.4, imRr, imRr}
	for _, w := range [][]float64{{30, 10}, {50, -20}, {0, 60}} {
		z, _ := MachineAC(f, r, imOmega, w)
		i, _ := SolveC(z, v)
		tq := f.Torques(i)
		pin, loss := 0.0, 0.0
		for a := range v {
			pin += 0.5 * real(cmplx.Conj(v[a])*i[a])
			loss += 0.5 * r[a] * cmplx.Abs(i[a]) * cmplx.Abs(i[a])
		}
		if d := pin - loss - w[0]*tq[0] - w[1]*tq[1]; math.Abs(d) > 1e-12*math.Abs(pin) {
			t.Errorf("speeds %v: power balance off by %g of %g", w, d, pin)
		}
	}
}

func near12(a, b float64) bool { return math.Abs(a-b) < 1e-12 }

// The cascade's equivalent circuit in rotating axes (frames III/IV) twins
// the physical network: the two frame-I machines (L(θ) of the N element)
// wired rotor-1-to-stator-2 in kronspice and run in the time domain at a
// held shaft speed reach the steady torque of MachineAC.
func TestCascadeFrameITransientTwin(t *testing.T) {
	if testing.Short() {
		t.Skip("transient to steady state")
	}
	const p1, p2 = 2, 1
	const rm = 0.4
	const wr = 60.0
	f, _, _ := cascade(t, p1, p2, 1, 0, 1)
	r := []float64{imRs, imRs, rm, rm, imRr, imRr}
	z, _ := MachineAC(f, r, imOmega, []float64{wr})
	i, _ := SolveC(z, []complex128{1, -1i, 0, 0, 0, 0})
	want := f.Torques(i)[0]

	cosw := circuit.Waveform{Kind: circuit.WaveSin, Args: []float64{0, 1, 50, 0, 0, 90}}
	sinw := circuit.Waveform{Kind: circuit.WaveSin, Args: []float64{0, 1, 50, 0, 0, 0}}
	c, err := circuit.NewBuilder("induction cascade, frame I").Domain(exchange.Mechanical, "w").
		MachineModel("m1", primitiveMachine(imLs, imLr, imM, p1)).
		MachineModel("m2", primitiveMachine(imLs, imLr, imM, p2)).
		VoltageWave("VA", "sa", "0", cosw).VoltageWave("VB", "sb", "0", sinw).
		Resistor("RSA", "sa", "ia", imRs).Resistor("RSB", "sb", "ib", imRs).
		// Rotor 1 a: x → 0; stator 2 α: 0 → y; y → x through rm (one mesh).
		Machine("N1", "m1", [][2]string{{"ia", "0"}, {"ib", "0"}, {"xa", "0"}, {"xb", "0"}}, "w", "0").
		Resistor("RMA", "ya", "xa", rm).Resistor("RMB", "yb", "xb", rm).
		// Bleeders give the inter-machine nodes a DC path while the
		// windings are current sources at t = 0 (UIC); 1e9 Ω changes the
		// torque by about 1e-9.
		Resistor("RBA", "xa", "0", 1e9).Resistor("RBB", "xb", "0", 1e9).
		Machine("N2", "m2", [][2]string{{"0", "ya"}, {"0", "yb"}, {"qa", "0"}, {"qb", "0"}}, "w", "0").
		Resistor("RRA", "qa", "0", imRr).Resistor("RRB", "qb", "0", imRr).
		VoltageSource("VW", "w", "0", wr).BuildTransient()
	if err != nil {
		t.Fatal(err)
	}
	wf, err := analysis.Tran(c, analysis.TranSpec{Step: 2e-5, Stop: 1.2, UIC: true}, analysis.TranOptions{Options: analysis.Options{RelTol: 1e-6}})
	if err != nil {
		t.Fatal(err)
	}
	iw, _ := wf.ElementCurrent("VW")
	// Average over the last 0.1 s (five supply periods).
	sum, n := 0.0, 0
	for k, tk := range wf.Time {
		if tk >= 1.1 {
			sum += iw[k]
			n++
		}
	}
	got := sum / float64(n)
	// The source holding the shaft absorbs the machines' torque: its
	// current (+ → − through it) is the torque driven into node w.
	if d := math.Abs(got - want); d > 1e-4*math.Abs(want) {
		t.Errorf("frame-I transient torque %.6g N·m, frames III/IV equivalent circuit %.6g", got, want)
	}
	t.Logf("torque at %g rad/s: transient %.6g, equivalent circuit %.6g N·m", wr, got, want)
}

// A commutator (DC) machine: brushes fixed in space on a rotating winding
// are axes fixed to the stator (Kron 1951 Ch. 7). The primitive machine
// referred to stator axes and cut down to the field winding (stator α)
// and one brush axis of the armature (rotor axis b, in quadrature with
// the field) has the speed voltage G·i_f·ω on the armature only and the
// torque i_a·G·i_f. Started from rest in kronspice with an inertia and a
// friction load, it reaches the analytic DC-motor speed
// ω = V_a·g/(R_a/R_fr + g²), g = G_af·i_f.
func TestCommutatorMachine(t *testing.T) {
	const lf, la, m = 0.5, 0.06, 0.15
	const rf, ra, vf, va = 50.0, 4.0, 100.0, 24.0
	const j, rfr = 2e-4, 400.0 // inertia [kg·m²]; friction: torque = ω/rfr
	s2, err := RotatingFrame(primitiveMachine(lf, la, m, 1), RotorFrame(4, [][2]int{{2, 3}}, 1))
	if err != nil {
		t.Fatal(err)
	}
	// Keep stator α (field) and rotor b (brush axis).
	conn := [][]float64{{1, 0}, {0, 0}, {0, 0}, {0, 1}}
	dc, err := ConnectMachine(s2, conn)
	if err != nil {
		t.Fatal(err)
	}
	if dc.G[0][0] != 0 || dc.G[0][1] != 0 || dc.G[1][1] != 0 || math.Abs(math.Abs(dc.G[1][0])-m) > 1e-12 {
		t.Fatalf("brush-axis speed matrix %v, want only |G_af| = %g", dc.G, m)
	}
	if dc.L0[0][1] != 0 || dc.L0[0][0] != lf || dc.L0[1][1] != la {
		t.Fatalf("field and armature in quadrature should not couple: L = %v", dc.L0)
	}
	g := dc.G[1][0] * vf / rf
	want := va * g / (ra/rfr + g*g)
	c, err := circuit.NewBuilder("DC motor from Kron's primitive machine").Domain(exchange.Mechanical, "w").
		MachineModel("dc", dc).
		VoltageSource("VF", "f", "0", vf).Resistor("RF", "f", "fi", rf).
		VoltageSource("VA", "a", "0", va).Resistor("RA", "a", "ai", ra).
		Machine("N1", "dc", [][2]string{{"fi", "0"}, {"ai", "0"}}, "w", "0").
		CapacitorIC("CJ", "w", "0", j, 0).Resistor("RFR", "w", "0", rfr).BuildTransient()
	if err != nil {
		t.Fatal(err)
	}
	// Field L_f/R_f = 10 ms; the armature–inertia loop rings at about
	// 87 rad/s and decays at R_a/2L_a = 33 /s.
	wf, err := analysis.Tran(c, analysis.TranSpec{Step: 1e-5, Stop: 0.8, UIC: true}, analysis.TranOptions{Options: analysis.Options{RelTol: 1e-6}})
	if err != nil {
		t.Fatal(err)
	}
	w, _ := wf.NodeVoltage("w")
	got := w[len(w)-1]
	if d := math.Abs(got - want); d > 1e-5*math.Abs(want) {
		t.Errorf("final speed %.8g rad/s, DC-motor formula %.8g", got, want)
	}
	l := wf.Ledger
	if r := l.IntegrationMismatch / l.EnergyIn; math.Abs(r) > 1e-3 {
		t.Errorf("ledger mismatch %.2g of the input", r)
	}
	ia, _ := wf.ElementCurrent("RA")
	ifl, _ := wf.ElementCurrent("RF")
	t.Logf("G_af %g, speed %.6g rad/s (formula %.6g), w(T/2) %.6g, i_a %g, i_f %g", dc.G[1][0], got, want, w[len(w)/2], ia[len(ia)-1], ifl[len(ifl)-1])
}

// Kron's eq. 11 (Epilogue p. 259): with the impressed voltages and
// resistances set to zero the machine equation e = L·di/dt + F·i "also
// represents the classical … motion of a charged particle in an
// electromagnetic field". An N element of two windings with inductance
// matrix m·I (mass), currents the velocity components, the shaft held at
// 1 rad/s and speed matrix G = q·B·[[0, −1], [1, 0]] (the skew field
// tensor F for B along z), and impressed winding voltages q·E, moves as a
// charge q of mass m under the Lorentz force of em/lorentz.go: at every
// state its "voltage" m·dv/dt equals em.LorentzVector and em.LorentzGA,
// the speed term does no work (torque iᵀGi = 0), and the kronspice
// transient follows the exact cyclotron orbit with E×B drift.
func TestEq11LorentzTwin(t *testing.T) {
	const mass, q, b = 2.0, 0.5, 3.0
	e := [3]float64{1.2, -0.4, 0}
	bv := [3]float64{0, 0, b}
	spec := circuit.NewMachineSpec(2)
	spec.L0[0][0], spec.L0[1][1] = mass, mass
	spec.G[0][1], spec.G[1][0] = -q*b, q*b
	v0 := [2]float64{0.7, 0.3}
	spec.IC[0], spec.IC[1] = v0[0], v0[1]
	// Pointwise: m·dv/dt = qE − ω·G·v with ω = 1 is the Lorentz force.
	for _, v := range [][3]float64{{0.7, 0.3, 0}, {-2, 1, 0}, {0, -5, 0}} {
		var machine [2]float64
		for k := 0; k < 2; k++ {
			machine[k] = q * e[k]
			for c := 0; c < 2; c++ {
				machine[k] -= spec.G[k][c] * v[c]
			}
		}
		fv, pv := emLorentz(q, v, e, bv)
		fga, pga := emLorentzGA(q, v, e, bv)
		power := 0.0
		torque := 0.0
		for k := 0; k < 2; k++ {
			power += q * e[k] * v[k] // impressed winding power e·i
			for c := 0; c < 2; c++ {
				torque += v[k] * spec.G[k][c] * v[c]
			}
		}
		for k := 0; k < 2; k++ {
			if math.Abs(machine[k]-fv[k]) > 1e-12 || math.Abs(machine[k]-fga[k]) > 1e-12 {
				t.Fatalf("v %v: machine force %v, Lorentz %v (GA %v)", v, machine, fv, fga)
			}
		}
		if math.Abs(power-pv) > 1e-12 || math.Abs(power-pga) > 1e-12 || torque != 0 {
			t.Fatalf("v %v: power e·i %g, Lorentz %g (GA %g), speed-term torque %g", v, power, pv, pga, torque)
		}
	}
	// The orbit: v(t) = v_d + R(−ω_c t)·(v0 − v_d), ω_c = qB/m,
	// v_d = E×B/B².
	c, err := circuit.NewBuilder("charged particle as a Kron machine").Domain(exchange.Mechanical, "w").
		MachineModel("pt", spec).
		VoltageSource("EX", "x", "0", q*e[0]).VoltageSource("EY", "y", "0", q*e[1]).
		Machine("N1", "pt", [][2]string{{"x", "0"}, {"y", "0"}}, "w", "0").
		VoltageSource("VW", "w", "0", 1).BuildTransient()
	if err != nil {
		t.Fatal(err)
	}
	wc := q * b / mass
	stop := 3 * 2 * math.Pi / wc
	wf, err := analysis.Tran(c, analysis.TranSpec{Step: stop / 6000, Stop: stop, UIC: true}, analysis.TranOptions{Options: analysis.Options{RelTol: 1e-7}})
	if err != nil {
		t.Fatal(err)
	}
	vx, _ := wf.ElementCurrent("EX")
	vy, _ := wf.ElementCurrent("EY")
	tq, _ := wf.ElementCurrent("VW")
	vd := [2]float64{e[1] * b / (b * b), -e[0] * b / (b * b)}
	worst, tqMax := 0.0, 0.0
	for k, tk := range wf.Time {
		co, si := math.Cos(wc*tk), math.Sin(wc*tk)
		dx, dy := v0[0]-vd[0], v0[1]-vd[1]
		wx := vd[0] + co*dx + si*dy
		wy := vd[1] - si*dx + co*dy
		// The source's current runs + → − through it, opposite to the
		// winding current it drives.
		worst = math.Max(worst, math.Hypot(-vx[k]-wx, -vy[k]-wy))
		tqMax = math.Max(tqMax, math.Abs(tq[k]))
	}
	if worst > 1e-4 {
		t.Errorf("orbit off the exact cyclotron motion by %.3g m/s", worst)
	}
	if tqMax > 1e-9 {
		t.Errorf("the magnetic speed term did work: shaft torque up to %g", tqMax)
	}
	t.Logf("ω_c = %g rad/s, three orbits, worst velocity error %.2g m/s, shaft torque ≤ %.1g", wc, worst, tqMax)
}

func emLorentz(q float64, v, e, b [3]float64) ([3]float64, float64) {
	return em.LorentzVector(q, v, e, b)
}

func emLorentzGA(q float64, v, e, b [3]float64) ([3]float64, float64) {
	return em.LorentzGA(em.FieldMV(e, b), em.ElectricQ(q, v))
}
