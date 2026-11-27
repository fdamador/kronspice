// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package em

import (
	"errors"
	"math"
	"math/rand"
	"testing"
)

// TestTLMScatterEnergy: the SCN scattering conserves Σ V² without loss and
// gives up exactly Ĝ·ΣV_a² with it, for random pulses and materials.
func TestTLMScatterEnergy(t *testing.T) {
	rng := rand.New(rand.NewSource(1))
	for _, m := range [][2]float64{{1, 0}, {3.4, 0}, {2.2, 0.05}} {
		er, sg := m[0], m[1]
		tl, err := NewTLM(TLMConfig{N: [3]int{1, 1, 1}, D: 1e-3, Walls: [6]TLMWall{MatchedWall, MatchedWall, MatchedWall, MatchedWall, MatchedWall, MatchedWall},
			Material: func(x, y, z float64) (float64, float64) { return er, sg }})
		if err != nil {
			t.Fatal(err)
		}
		for p := 0; p < 12; p++ {
			tl.vi[p][0] = rng.NormFloat64()
		}
		if tl.stubs {
			for a := 0; a < 3; a++ {
				tl.vs[a][0] = rng.NormFloat64()
			}
		}
		w0 := tl.Energy()
		tl.led = FieldLedger{W0: w0, W: w0}
		tl.Step() // every reflected pulse leaves through a matched wall
		l := tl.Ledger()
		stub := 0.0
		if tl.stubs {
			for a := 0; a < 3; a++ {
				stub += tl.yStub[0] * tl.vs[a][0] * tl.vs[a][0]
			}
		}
		if r := math.Abs(l.Residual()) / w0; r > 1e-14 {
			t.Errorf("εr %g σ %g: ledger residual %.3g of W0", er, sg, r)
		}
		if sg == 0 && math.Abs(l.MaterialLoss) > 0 {
			t.Errorf("lossless node booked loss %g", l.MaterialLoss)
		}
		t.Logf("εr %g σ %g: absorbed %.4g, heat %.4g, stub kept %.4g of W0, residual %.2g", er, sg, l.Absorbed/w0, l.MaterialLoss/w0, stub*tl.Dt/tlmEta0/w0, l.Residual()/w0)
	}
}

// TestTLMStatic: a uniform E field between electric walls normal to it and
// magnetic walls along it is a steady state of the lines.
func TestTLMStatic(t *testing.T) {
	w := [6]TLMWall{ElectricWall, ElectricWall, MagneticWall, MagneticWall, MagneticWall, MagneticWall}
	tl, err := NewTLM(TLMConfig{N: [3]int{4, 3, 3}, D: 0.01, Walls: w,
		Material: func(x, y, z float64) (float64, float64) { return 2.5, 0 }})
	if err != nil {
		t.Fatal(err)
	}
	tl.SetE(func(x, y, z float64) [3]float64 { return [3]float64{100, 0, 0} })
	want := 0.5 * Eps0 * 2.5 * 100 * 100 * 36 * 1e-6
	if e := math.Abs(tl.Energy()-want) / want; e > 1e-12 {
		t.Errorf("energy %g, ½εE²V %g", tl.Energy(), want)
	}
	for s := 0; s < 50; s++ {
		tl.Step()
	}
	E, B := tl.NodeField(2, 1, 1)
	if math.Abs(E[0]-100) > 1e-9 || math.Abs(E[1])+math.Abs(E[2]) > 1e-9 || math.Abs(B[2]) > 1e-15 {
		t.Errorf("after 50 steps E = %v, B = %v", E, B)
	}
}

// TestTLMConfigErrors: invalid regions are refused with ErrTLMConfig.
func TestTLMConfigErrors(t *testing.T) {
	bad := []TLMConfig{
		{N: [3]int{0, 2, 2}, D: 1},
		{N: [3]int{2, 2, 2}, D: 0},
		{N: [3]int{2, 2, 2}, D: math.NaN()},
		{N: [3]int{2, 2, 2}, D: 1, Material: func(x, y, z float64) (float64, float64) { return 0.5, 0 }},
		{N: [3]int{2, 2, 2}, D: 1, Material: func(x, y, z float64) (float64, float64) { return 1, -1 }},
	}
	for i, c := range bad {
		if _, err := NewTLM(c); !errors.Is(err, ErrTLMConfig) {
			t.Errorf("case %d: err %v", i, err)
		}
	}
	tl, _ := NewTLM(TLMConfig{N: [3]int{2, 2, 2}, D: 1})
	if err := tl.Inject(0, 0, 0, 1, 1, 0, 1); !errors.Is(err, ErrTLMConfig) {
		t.Errorf("inject with a = b: %v", err)
	}
}

// zeroCrossOmega measures the angular frequency of a ringing signal from
// its interpolated zero crossings.
func zeroCrossOmega(ts, v []float64) float64 {
	var cross []float64
	for n := 1; n < len(v); n++ {
		if (v[n-1] > 0) != (v[n] > 0) {
			cross = append(cross, ts[n-1]+(ts[n]-ts[n-1])*v[n-1]/(v[n-1]-v[n]))
		}
	}
	if len(cross) < 2 {
		return 0
	}
	return math.Pi * float64(len(cross)-1) / (cross[len(cross)-1] - cross[0])
}

// TestTLMCavityTM110 (CLAUDE.md §3g: TLM and FDTD agree on the resonant
// modes of a closed rectangular cavity): the TM110 mode of an a×b×c box
// with electric walls rings in TLM at the continuum frequency to second
// order in D/λ, and em/fdtd.go on the same box agrees with it to the sum of
// their discretization errors.
func TestTLMCavityTM110(t *testing.T) {
	const cells = 20
	d := 0.005
	a, b := cells*d, 0.75*cells*d
	nb := int(math.Round(b / d))
	nc := 4
	wc := SpeedOfLight * math.Pi * math.Hypot(1/a, 1/b)
	mode := func(x, y, z float64) [3]float64 {
		return [3]float64{0, 0, math.Sin(math.Pi*x/a) * math.Sin(math.Pi*y/b)}
	}

	tl, err := NewTLM(TLMConfig{N: [3]int{cells, nb, nc}, D: d})
	if err != nil {
		t.Fatal(err)
	}
	tl.SetE(mode)
	period := 2 * math.Pi / wc
	var ts, v []float64
	for tl.Time() < 12*period {
		tl.Step()
		e, _ := tl.NodeField(3, 2, 1)
		ts = append(ts, tl.Time())
		v = append(v, e[2])
	}
	wt := zeroCrossOmega(ts, v)
	if r := math.Abs(tl.Ledger().Residual()) / tl.Ledger().W0; r > 1e-12 {
		t.Errorf("TLM ledger residual %.3g of W0", r)
	}
	if e := math.Abs(tl.Ledger().W-tl.Ledger().W0) / tl.Ledger().W0; e > 1e-12 {
		t.Errorf("closed lossless cavity changed energy by %.3g", e)
	}

	f, err := NewFDTD(FDTDConfig{N: [3]int{cells + 1, nb + 1, nc + 1}, D: [3]float64{d, d, d}})
	if err != nil {
		t.Fatal(err)
	}
	f.SetE(mode)
	ts, v = ts[:0], v[:0]
	for f.Time() < 12*period {
		f.Step()
		e, _ := f.FieldAt(3.5*d, 2.5*d, 1.5*d)
		ts = append(ts, f.Time())
		v = append(v, e[2])
	}
	wf := zeroCrossOmega(ts, v)

	et, ef := wt/wc-1, wf/wc-1
	if math.Abs(et) > 3e-3 {
		t.Errorf("TLM ω/ω_continuum − 1 = %.4g", et)
	}
	if math.Abs(ef) > 3e-3 {
		t.Errorf("FDTD ω/ω_continuum − 1 = %.4g", ef)
	}
	if d := math.Abs(wt-wf) / wc; d > math.Abs(et)+math.Abs(ef)+1e-4 {
		t.Errorf("TLM vs FDTD %.4g exceeds their summed errors", d)
	}
	t.Logf("TM110, %d cells per a: TLM %.5g, FDTD %+.5g of the continuum ω (TLM − FDTD %.3g)", cells, et, ef, (wt-wf)/wc)
}

// TestTLMLinePulse (§3g: a step pulse on a lossless line travels at the
// expected speed and reflects correctly from open, shorted and matched ends):
// a TEM pulse between electric walls (x) and magnetic walls (y), launched
// along z, arrives at c, comes back inverted from an electric wall,
// upright from a magnetic wall and not at all from a matched one; the
// ledger closes in every case.
func TestTLMLinePulse(t *testing.T) {
	const nz = 120
	d := 0.01
	launch, probe := 10, 60
	pulse := func(n int) float64 { // Gaussian, 6 steps wide
		u := float64(n-30) / 6
		return math.Exp(-u * u)
	}
	for _, end := range []TLMWall{ElectricWall, MagneticWall, MatchedWall} {
		w := [6]TLMWall{ElectricWall, ElectricWall, MagneticWall, MagneticWall, MatchedWall, end}
		tl, err := NewTLM(TLMConfig{N: [3]int{3, 3, nz}, D: d, Walls: w})
		if err != nil {
			t.Fatal(err)
		}
		var ts, ex []float64
		for n := 0; n < 4*nz+200; n++ {
			if v := pulse(n); v > 1e-12 {
				for i := 0; i < 3; i++ {
					for j := 0; j < 3; j++ {
						if err := tl.Inject(i, j, launch, 0, 2, 0, v); err != nil {
							t.Fatal(err)
						}
					}
				}
			}
			tl.Step()
			e, _ := tl.NodeField(1, 1, probe)
			ts = append(ts, tl.Time())
			ex = append(ex, e[0])
		}
		// First arrival: peak before the reflection can come back.
		half := len(ex) / 2
		peak, tp := 0.0, 0.0
		for n := 0; n < half; n++ {
			if math.Abs(ex[n]) > math.Abs(peak) {
				peak, tp = ex[n], ts[n]
			}
		}
		// Reflection: largest excursion after the incident pulse has passed.
		refl, tr := 0.0, 0.0
		for n := 0; n < len(ex); n++ {
			if ts[n] > tp+40*d/SpeedOfLight && math.Abs(ex[n]) > math.Abs(refl) {
				refl, tr = ex[n], ts[n]
			}
		}
		// Speed from the round trip probe → end wall → probe.
		path := 2 * (float64(nz-1-probe) + 0.5) * d
		v := path / (tr - tp)
		l := tl.Ledger()
		if r := math.Abs(l.Residual()) / l.SourceWork; r > 1e-12 {
			t.Errorf("end %d: ledger residual %.3g", end, r)
		}
		switch end {
		case ElectricWall:
			if refl/peak > -0.99 || math.Abs(v/SpeedOfLight-1) > 0.01 {
				t.Errorf("electric end: reflection %.4g, speed %.5g c", refl/peak, v/SpeedOfLight)
			}
		case MagneticWall:
			if refl/peak < 0.99 || math.Abs(v/SpeedOfLight-1) > 0.01 {
				t.Errorf("magnetic end: reflection %.4g, speed %.5g c", refl/peak, v/SpeedOfLight)
			}
		case MatchedWall:
			if math.Abs(refl/peak) > 1e-6 || l.Absorbed/l.SourceWork < 1-1e-9 {
				t.Errorf("matched end: reflection %.3g, absorbed %.9g of the source work", refl/peak, l.Absorbed/l.SourceWork)
			}
		}
		t.Logf("end %d: incident peak %.4g V/m at %.4g ns, reflection %+.4g, round-trip speed %.6g c, absorbed %.6g, residual %.2g",
			end, peak, tp*1e9, refl/peak, v/SpeedOfLight, l.Absorbed/l.SourceWork, l.Residual()/l.SourceWork)
	}
}

// TestTLMConductorDecay: a uniform field in a conductor relaxes as
// exp(−σt/ε), and the heat booked equals the energy lost.
func TestTLMConductorDecay(t *testing.T) {
	er, sg := 4.0, 2e-3
	w := [6]TLMWall{ElectricWall, ElectricWall, MagneticWall, MagneticWall, MagneticWall, MagneticWall}
	tl, err := NewTLM(TLMConfig{N: [3]int{3, 3, 3}, D: 0.01, Walls: w,
		Material: func(x, y, z float64) (float64, float64) { return er, sg }})
	if err != nil {
		t.Fatal(err)
	}
	tl.SetE(func(x, y, z float64) [3]float64 { return [3]float64{1, 0, 0} })
	tau := Eps0 * er / sg
	tl.Run(tau)
	E, _ := tl.NodeField(1, 1, 1)
	if e := math.Abs(E[0]/math.Exp(-1) - 1); e > 2e-3 {
		t.Errorf("E(τ)/e⁻¹ − 1 = %.3g", e)
	}
	l := tl.Ledger()
	if r := math.Abs(l.Residual()) / l.W0; r > 1e-12 {
		t.Errorf("ledger residual %.3g", r)
	}
	t.Logf("relaxation over τ = %.4g ns (%d steps): E/e⁻¹ − 1 = %.3g, heat %.6g of W0, residual %.2g", tau*1e9, tl.Steps, E[0]/math.Exp(-1)-1, l.MaterialLoss/l.W0, l.Residual()/l.W0)
}

func BenchmarkTLMStep(b *testing.B) {
	tl, _ := NewTLM(TLMConfig{N: [3]int{20, 20, 20}, D: 0.01})
	tl.SetE(func(x, y, z float64) [3]float64 { return [3]float64{0, 0, math.Sin(math.Pi * x / 0.2)} })
	b.ReportAllocs()
	for i := 0; i < b.N; i++ {
		tl.Step()
	}
}
