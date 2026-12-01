// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package em

import (
	"bytes"
	"errors"
	"math"
	"strings"
	"testing"
)

// analytic is a FieldSampler from closed-form fields.
type analytic struct {
	t float64
	f func(x, y, z, t float64) (E, B [3]float64)
}

func (a *analytic) FieldAt(x, y, z float64) (E, B [3]float64) { return a.f(x, y, z, a.t) }
func (a *analytic) Time() float64                             { return a.t }

func amplitude(v []float64, from int) float64 {
	m := 0.0
	for _, x := range v[from:] {
		m = math.Max(m, math.Abs(x))
	}
	return m
}

// TestProbesUniformField: B-dot and D-dot in a uniform sinusoidal field read
// N·A·ω·B0 and R·A·ε0·ω·E0; a probe of bandwidth f passes 1/√2 of it; the
// current loop round a wire reads its current.
func TestProbesUniformField(t *testing.T) {
	f0, B0, E0, I0 := 10e6, 1e-3, 1e4, 7.0
	w := 2 * math.Pi * f0
	src := &analytic{f: func(x, y, z, t float64) (E, B [3]float64) {
		r2 := x*x + y*y
		k := Mu0 * I0 / (2 * math.Pi * r2)
		return [3]float64{E0 * math.Sin(w*t), 0, 0}, [3]float64{-k * y, k * x, B0 * math.Sin(w*t)}
	}}
	rec, err := NewRecorder([]Probe{
		{Name: "bdot", Kind: BDot, Pos: [3]float64{0.3, 0, 0}, Normal: [3]float64{0, 0, 2}, Area: 1e-4, Turns: 5},
		{Name: "bdot_bw", Kind: BDot, Pos: [3]float64{0.3, 0, 0}, Normal: [3]float64{0, 0, 1}, Area: 1e-4, Turns: 5, Bandwidth: f0},
		{Name: "ddot", Kind: DDot, Pos: [3]float64{0.3, 0, 0}, Normal: [3]float64{1, 0, 0}, Area: 1e-4},
		{Name: "e", Kind: EField, Pos: [3]float64{0.3, 0, 0}, Normal: [3]float64{1, 0, 0}},
		{Name: "i", Kind: CurrentLoop, Pos: [3]float64{0, 0, 0.1}, Normal: [3]float64{0, 0, 1}, Radius: 0.02},
	})
	if err != nil {
		t.Fatal(err)
	}
	dt := 1 / (f0 * 2000)
	for n := 0; n < 40000; n++ {
		src.t = float64(n) * dt
		rec.Sample(src)
	}
	tail := 20000
	bd := amplitude(rec.Data.V[0], tail)
	want := 5 * 1e-4 * w * B0
	if e := math.Abs(bd/want - 1); e > 1e-5 {
		t.Errorf("B-dot amplitude %g, N·A·ω·B0 %g (%.2g)", bd, want, e)
	}
	if e := math.Abs(amplitude(rec.Data.V[1], tail)/want - 1/math.Sqrt2); e > 2e-3 {
		t.Errorf("B-dot at its bandwidth: %.5g of the ideal, want 0.7071", amplitude(rec.Data.V[1], tail)/want)
	}
	if e := math.Abs(amplitude(rec.Data.V[2], tail)/(50*1e-4*Eps0*w*E0) - 1); e > 1e-5 {
		t.Errorf("D-dot amplitude off by %.2g", e)
	}
	if e := math.Abs(amplitude(rec.Data.V[3], tail)/E0 - 1); e > 1e-6 {
		t.Errorf("E probe off by %.2g", e)
	}
	if e := math.Abs(rec.Data.V[4][100]/I0 - 1); e > 1e-12 {
		t.Errorf("current loop reads %g A, wire %g A", rec.Data.V[4][100], I0)
	}
	if _, err := NewRecorder([]Probe{{Name: "x", Kind: BDot, Normal: [3]float64{0, 0, 1}}}); !errors.Is(err, ErrProbe) {
		t.Errorf("zero-area loop: %v", err)
	}
}

// TestProbesFDTD: a B-dot probe beside a driven FDTD dipole reads what
// Faraday's law gives from the solver's own B.
func TestProbesFDTD(t *testing.T) {
	f, err := NewFDTD(FDTDConfig{N: [3]int{24, 24, 24}, D: [3]float64{0.01, 0.01, 0.01}, Absorber: 6})
	if err != nil {
		t.Fatal(err)
	}
	if err := f.AddSource(EdgeSource{Comp: 2, I: 12, J: 12, K: 11, Current: func(t float64) float64 {
		u := (t - 0.6e-9) / 0.15e-9
		return math.Exp(-u * u)
	}}); err != nil {
		t.Fatal(err)
	}
	rec, _ := NewRecorder([]Probe{
		{Name: "bdot", Kind: BDot, Pos: [3]float64{0.12, 0.155, 0.115}, Normal: [3]float64{1, 0, 0}, Area: 1e-6},
		{Name: "e", Kind: EField, Pos: [3]float64{0.12, 0.155, 0.115}, Normal: [3]float64{0, 0, 1}},
	})
	var bx []float64
	for f.Steps < 300 {
		f.Step()
		rec.Sample(f)
		_, b := f.FieldAt(0.12, 0.155, 0.115)
		bx = append(bx, b[0])
	}
	peak := 0.0
	for n := 1; n < len(bx); n++ {
		d := -1e-6 * (bx[n] - bx[n-1]) / f.Dt
		if e := math.Abs(rec.Data.V[0][n] - d); e > 1e-12*math.Abs(d)+1e-30 {
			t.Fatalf("sample %d: probe %g, −A·ΔB/Δt %g", n, rec.Data.V[0][n], d)
		}
		peak = math.Max(peak, math.Abs(d))
	}
	if peak == 0 {
		t.Fatal("probe saw nothing")
	}
	t.Logf("B-dot beside the dipole peaks at %.3g V (A = 1 mm²)", peak)
}

// TestProbeCSVRoundTrip: write, read back, compare; a known shift and a
// known error are recovered; malformed files are refused.
func TestProbeCSVRoundTrip(t *testing.T) {
	sim := &ProbeData{Names: []string{"a", "b"}}
	for n := 0; n <= 1000; n++ {
		tt := float64(n) * 1e-9
		sim.T = append(sim.T, tt)
		if n == 0 {
			sim.V = make([][]float64, 2)
		}
		sim.V[0] = append(sim.V[0], math.Sin(2*math.Pi*1e6*tt))
		sim.V[1] = append(sim.V[1], math.Cos(2*math.Pi*1e6*tt))
	}
	var buf bytes.Buffer
	if err := sim.WriteCSV(&buf); err != nil {
		t.Fatal(err)
	}
	back, err := ReadProbeCSV(&buf)
	if err != nil {
		t.Fatal(err)
	}
	d, err := CompareProbes(sim, back, 0)
	if err != nil || len(d) != 2 || d[0].RMSDiff != 0 || d[1].MaxDiff != 0 {
		t.Fatalf("round trip: %+v, %v", d, err)
	}
	// Bench = sim delayed by 50 ns plus a 1 % gain error on b, at its own times.
	bench := &ProbeData{Names: []string{"b", "c"}, V: make([][]float64, 2)}
	for n := 0; n < 300; n++ {
		tt := 60e-9 + float64(n)*3.1e-9
		bench.T = append(bench.T, tt)
		bench.V[0] = append(bench.V[0], 1.01*math.Cos(2*math.Pi*1e6*(tt-50e-9)))
		bench.V[1] = append(bench.V[1], 0)
	}
	d, err = CompareProbes(sim, bench, 50e-9)
	if err != nil || len(d) != 1 || d[0].Name != "b" {
		t.Fatalf("compare: %+v, %v", d, err)
	}
	if math.Abs(d[0].Relative-0.01/1.01) > 2e-5 {
		t.Errorf("relative rms %.6g, want %.6g", d[0].Relative, 0.01/1.01)
	}
	for _, bad := range []string{"", "t\n1\n", "t,a\n1,2\n1,3\n", "t,a\n1,x\n", "t,a\n1,2,3\n", "t,a\n"} {
		if _, err := ReadProbeCSV(strings.NewReader(bad)); !errors.Is(err, ErrProbe) {
			t.Errorf("%q: err %v", bad, err)
		}
	}
	if _, err := ReadProbeCSV(strings.NewReader("# bench, scope 2\nt, ch1\n0, 1\n1e-9, 2\n")); err != nil {
		t.Errorf("comment and spaces: %v", err)
	}
}
