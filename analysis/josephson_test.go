// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package analysis

import (
	"errors"
	"math"
	"math/cmplx"
	"strings"
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/device"
	"github.com/fdamador/kronspice/netlist"
)

const phi0 = device.FluxQuantum

func jjModel(b *circuit.Builder, ic, rn, c float64) {
	p := map[string]float64{"icrit": ic}
	if rn > 0 {
		p["rn"] = rn
	}
	if c > 0 {
		p["cap"] = c
	}
	b.Model("jj1", "jj", p)
}

// meanVoltage is the time average of node a's voltage over the last
// fraction of a run, by the trapezoid rule on the solver's own time points.
func meanVoltage(t *testing.T, wf interface {
	NodeVoltage(string) ([]float64, bool)
}, time []float64, node string, from float64) float64 {
	t.Helper()
	v, ok := wf.NodeVoltage(node)
	if !ok {
		t.Fatalf("no node %s", node)
	}
	s, span := 0.0, 0.0
	for k := 1; k < len(time); k++ {
		if time[k-1] < from {
			continue
		}
		dt := time[k] - time[k-1]
		s += 0.5 * (v[k] + v[k-1]) * dt
		span += dt
	}
	return s / span
}

// Φ₀ = h/2e = 2.067833848…e-15 Wb (CODATA 2018, exact).
func TestFluxQuantum(t *testing.T) {
	if math.Abs(phi0/2.067833848461929e-15-1) > 1e-15 {
		t.Fatalf("Φ₀ = %.16g", phi0)
	}
}

// A biased junction at DC is a short whose phase is arcsin(I/I_c); its
// small-signal model is L_J = Φ₀/(2π I_c cos φ) ∥ R_N ∥ C (Tinkham §6.3),
// resonating at the plasma frequency √(2π I_c cos φ/(Φ₀ C)).
func TestJosephsonOPAndAC(t *testing.T) {
	Ic, R, C, I := 1e-6, 50.0, 1e-12, 0.6e-6
	b := circuit.NewBuilder("jj ac")
	jjModel(b, Ic, R, C)
	b.Add(circuit.Element{Name: "I1", Kind: circuit.CurrentSource, Value: I, HasDC: true, ACMag: 1}, "0", "a")
	b.Josephson("J1", "a", "0", "jj1")
	c, err := b.Build()
	if err != nil {
		t.Fatal(err)
	}
	cosphi := math.Sqrt(1 - (I/Ic)*(I/Ic))
	LJ := phi0 / (2 * math.Pi * Ic * cosphi)
	wp := 1 / math.Sqrt(LJ*C)
	res, err := AC(c, ACSpec{Variation: "lin", Points: 5, FStart: 0.2 * wp / (2 * math.Pi), FStop: 3 * wp / (2 * math.Pi)}, Options{})
	if err != nil {
		t.Fatal(err)
	}
	a := c.NodeIndex("a")
	for k, f := range res.Freq {
		w := 2 * math.Pi * f
		z := 1 / (complex(1/R, w*C) + 1/complex(0, w*LJ))
		if d := cmplx.Abs(res.V[a][k]-z) / cmplx.Abs(z); d > 1e-9 {
			t.Errorf("f = %g: Z = %v, want %v (%.1e)", f, res.V[a][k], z, d)
		}
	}
	t.Logf("L_J = %.4g H, plasma frequency %.4g GHz", LJ, wp/(2*math.Pi)/1e9)

	// Above I_c there is no static phase.
	b2 := circuit.NewBuilder("over")
	jjModel(b2, Ic, R, C)
	b2.CurrentSource("I1", "0", "a", 1.5*Ic).Josephson("J1", "a", "0", "jj1")
	c2, err := b2.Build()
	if err != nil {
		t.Fatal(err)
	}
	if _, err := OP(c2, Options{}); !errors.Is(err, device.ErrOverCritical) {
		t.Errorf("over-critical OP: %v", err)
	}
}

// AC Josephson effect: a junction held at constant voltage V carries
// I_c·sin(2πVt/Φ₀), a supercurrent at f = V/Φ₀ = K_J·V (Josephson 1962;
// K_J = 483 597.8484 GHz/V, the SI realization of the volt).
func TestACJosephson(t *testing.T) {
	Ic, V := 1e-6, 10e-6
	b := circuit.NewBuilder("acj")
	jjModel(b, Ic, 0, 0)
	b.VoltageSource("V1", "a", "0", V).Josephson("J1", "a", "0", "jj1")
	c, err := b.BuildTransient()
	if err != nil {
		t.Fatal(err)
	}
	f := V / phi0
	T := 1 / f
	wf, err := Tran(c, TranSpec{Step: T / 200, Stop: 40 * T, MaxStep: T / 200, UIC: true}, TranOptions{})
	if err != nil {
		t.Fatal(err)
	}
	var ij []float64
	for e, n := range wf.ElementNames {
		if n == "J1" {
			ij = wf.I[e]
		}
	}
	var ups []float64
	for k := 1; k < len(ij); k++ {
		if ij[k-1] < 0 && ij[k] >= 0 {
			s := ij[k-1] / (ij[k-1] - ij[k])
			ups = append(ups, wf.Time[k-1]+s*(wf.Time[k]-wf.Time[k-1]))
		}
	}
	fm := float64(len(ups)-1) / (ups[len(ups)-1] - ups[0])
	if d := math.Abs(fm/f - 1); d > 1e-6 {
		t.Errorf("Josephson frequency %.9g Hz, want V/Φ₀ = %.9g Hz (%.1e)", fm, f, d)
	}
	if kj := f / V; math.Abs(kj/483597.8484e9-1) > 1e-10 {
		t.Errorf("K_J = %.10g Hz/V", kj)
	}
	t.Logf("f = %.6f GHz at %g µV, measured %.6f GHz", f/1e9, V*1e6, fm/1e9)
}

// Overdamped RSJ (C = 0) biased above I_c: the time-averaged voltage is
// R·√(I² − I_c²) (Tinkham, eq. 6.24; Ambegaokar & Baratoff), and below
// I_c it is zero.
func TestRSJAverageVoltage(t *testing.T) {
	Ic, R := 1e-6, 10.0
	for _, ratio := range []float64{1.2, 1.5, 3} {
		I := ratio * Ic
		b := circuit.NewBuilder("rsj")
		jjModel(b, Ic, R, 0)
		b.CurrentSource("I1", "0", "a", I).Josephson("J1", "a", "0", "jj1")
		c, err := b.BuildTransient()
		if err != nil {
			t.Fatal(err)
		}
		want := R * math.Sqrt(I*I-Ic*Ic)
		T := phi0 / want // period of the voltage pulses
		wf, err := Tran(c, TranSpec{Step: T / 400, Stop: 60 * T, MaxStep: T / 400, UIC: true}, TranOptions{})
		if err != nil {
			t.Fatal(err)
		}
		// Average over whole periods: from the 10th to the 60th phase slip.
		got := meanVoltage(t, wf, wf.Time, "a", 10*T)
		if d := math.Abs(got/want - 1); d > 2e-3 {
			t.Errorf("I/I_c = %g: ⟨V⟩ = %.6g V, want %.6g V (%.1e)", ratio, got, want, d)
		} else {
			t.Logf("I/I_c = %g: ⟨V⟩ %.6g, R√(I²−I_c²) %.6g (%.1e)", ratio, got, want, d)
		}
	}
}

// Shapiro steps: with an RF current at f added, the DC voltage locks to
// n·f·Φ₀ over a range of bias (Shapiro 1963; Tinkham §6.3.3). Each bias in
// the middle of the first step gives exactly f·Φ₀.
func TestShapiroStep(t *testing.T) {
	Ic, R := 1e-6, 10.0
	fc := Ic * R / phi0 // characteristic frequency I_cR_N/Φ₀
	f := 0.5 * fc
	step := f * phi0
	T := 1 / f
	for _, ratio := range []float64{1.1, 1.2} {
		b := circuit.NewBuilder("shapiro")
		jjModel(b, Ic, R, 0)
		b.CurrentSource("IDC", "0", "a", ratio*Ic).
			CurrentWave("IRF", "0", "a", circuit.Waveform{Kind: circuit.WaveSin, Args: []float64{0, 0.8 * Ic, f}}).
			Josephson("J1", "a", "0", "jj1")
		c, err := b.BuildTransient()
		if err != nil {
			t.Fatal(err)
		}
		wf, err := Tran(c, TranSpec{Step: T / 400, Stop: 200 * T, MaxStep: T / 400, UIC: true}, TranOptions{})
		if err != nil {
			t.Fatal(err)
		}
		got := meanVoltage(t, wf, wf.Time, "a", 100*T)
		if d := math.Abs(got/step - 1); d > 1e-4 {
			t.Errorf("I/I_c = %g: ⟨V⟩ = %.8g V, step f·Φ₀ = %.8g V (%.1e)", ratio, got, step, d)
		} else {
			t.Logf("I/I_c = %g: ⟨V⟩/(fΦ₀) = %.7f (unlocked RSJ would give %.4f)", ratio, got/step, R*math.Sqrt(ratio*ratio-1)*Ic/step)
		}
	}
}

// A JJ netlist line parses, validates and writes back.
func TestJosephsonNetlist(t *testing.T) {
	src := `* jj
.model q1 jj(icrit=2u rn=20 cap=0.5p)
I1 0 a DC 1u
J1 a 0 q1 2 IC=0.1
.end
`
	d, err := netlist.ParseString(src)
	if err != nil {
		t.Fatal(err)
	}
	c, err := circuit.FromDeck(d)
	if err != nil {
		t.Fatal(err)
	}
	e := c.Elements[1]
	if e.Kind != circuit.Josephson || e.Area != 2 || !e.HasIC || e.IC != 0.1 {
		t.Fatalf("parsed %+v", e)
	}
	var sb strings.Builder
	if err := c.WriteNetlist(&sb); err != nil {
		t.Fatal(err)
	}
	if !strings.Contains(strings.ToUpper(sb.String()), "J1 A 0 Q1 2 IC=0.1") {
		t.Errorf("written:\n%s", sb.String())
	}
	r, err := OP(c, Options{})
	if err != nil {
		t.Fatal(err)
	}
	_ = r
}
