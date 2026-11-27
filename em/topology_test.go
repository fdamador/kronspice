// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package em

import (
	"errors"
	"math"
	"testing"
)

// toroidalSolenoid returns N poloidal turns on a torus (R, a) in segments.
func toroidalSolenoid(R, a float64, N, M int, I float64) []CurrentElement {
	var el []CurrentElement
	for n := 0; n < N; n++ {
		phi := 2 * math.Pi * (float64(n) + 0.5) / float64(N)
		cp, sp := math.Cos(phi), math.Sin(phi)
		for m := 0; m < M; m++ {
			psi := 2 * math.Pi * (float64(m) + 0.5) / float64(M)
			rho := R + a*math.Cos(psi)
			dl := 2 * math.Pi * a / float64(M)
			el = append(el, CurrentElement{
				Pos: [3]float64{rho * cp, rho * sp, a * math.Sin(psi)},
				IdL: [3]float64{-I * dl * math.Sin(psi) * cp, -I * dl * math.Sin(psi) * sp, I * dl * math.Cos(psi)},
			})
		}
	}
	return el
}

func TestToroidalMoment(t *testing.T) {
	R, a, I := 0.1, 0.02, 2.0
	el := toroidalSolenoid(R, a, 48, 200, I)
	T := ToroidalMoment(el)
	want := 48 * I * math.Pi * a * a * R / 2
	if e := math.Abs(math.Abs(T[2])/want - 1); e > 1e-9 || math.Abs(T[0])+math.Abs(T[1]) > 1e-12*want {
		t.Errorf("toroidal solenoid T = %v, |T_z| want %g (%.2g)", T, want, e)
	}
	if m := MagneticMoment(el); math.Sqrt(m[0]*m[0]+m[1]*m[1]+m[2]*m[2]) > 1e-12*want/R {
		t.Errorf("toroidal solenoid has magnetic moment %v", m)
	}
	// A plain loop is a magnetic dipole with no toroidal moment.
	var loop []CurrentElement
	for m := 0; m < 400; m++ {
		p := 2 * math.Pi * (float64(m) + 0.5) / 400
		dl := 2 * math.Pi * R / 400
		loop = append(loop, CurrentElement{Pos: [3]float64{R * math.Cos(p), R * math.Sin(p), 0}, IdL: [3]float64{-I * dl * math.Sin(p), I * dl * math.Cos(p), 0}})
	}
	if T := ToroidalMoment(loop); math.Abs(T[0])+math.Abs(T[1])+math.Abs(T[2]) > 1e-15 {
		t.Errorf("loop T = %v", T)
	}
	if m := MagneticMoment(loop); math.Abs(m[2]/(I*math.Pi*R*R)-1) > 1e-4 {
		t.Errorf("loop m_z %g, I·πR² %g", m[2], I*math.Pi*R*R)
	}
}

// TestTraceLineRing: the B lines of a straight wire are rings around it,
// traced closed with the right radius and normal along the current.
func TestTraceLineRing(t *testing.T) {
	I := 10.0
	F := func(p [3]float64) [3]float64 { // wire along z through the origin
		r2 := p[0]*p[0] + p[1]*p[1]
		k := Mu0 * I / (2 * math.Pi * r2)
		return [3]float64{-k * p[1], k * p[0], 0}
	}
	line, err := TraceLine(F, [3]float64{0.05, 0, 0.3}, TraceOptions{Step: 0.001})
	if err != nil {
		t.Fatal(err)
	}
	if !line.Closed {
		t.Fatalf("ring not closed after %d points", len(line.Points))
	}
	if math.Abs(line.Radius/0.05-1) > 1e-6 || math.Abs(line.Length/(2*math.Pi*0.05)-1) > 2e-3 ||
		math.Abs(line.Normal[2]-1) > 1e-9 || math.Abs(line.Centroid[2]-0.3) > 1e-9 {
		t.Errorf("ring radius %.6g, length %.6g, normal %v, centroid %v", line.Radius, line.Length, line.Normal, line.Centroid)
	}
	// An open line (uniform field) leaves the region and is not closed.
	U := func(p [3]float64) [3]float64 { return [3]float64{1, 0, 0} }
	in := func(p [3]float64) bool { return math.Abs(p[0]) < 1 }
	ol, _ := TraceLine(U, [3]float64{}, TraceOptions{Step: 0.01, Inside: in})
	if ol.Closed || math.Abs(ol.Length-0.99) > 0.011 {
		t.Errorf("open line closed %v, length %g", ol.Closed, ol.Length)
	}
	if _, err := TraceLine(U, [3]float64{}, TraceOptions{}); !errors.Is(err, ErrTrace) {
		t.Errorf("zero step: %v", err)
	}
	Z := func(p [3]float64) [3]float64 { return [3]float64{} }
	if _, err := TraceLine(Z, [3]float64{}, TraceOptions{Step: 1}); !errors.Is(err, ErrTrace) {
		t.Errorf("null start: %v", err)
	}
}

// TestDivBMapFDTD: a driven FDTD run keeps div B at round-off; a planted
// defect is found at its cell.
func TestDivBMapFDTD(t *testing.T) {
	f, err := NewFDTD(FDTDConfig{N: [3]int{16, 16, 16}, D: [3]float64{0.01, 0.01, 0.01}})
	if err != nil {
		t.Fatal(err)
	}
	if err := f.AddSource(EdgeSource{Comp: 2, I: 8, J: 8, K: 7, Current: func(t float64) float64 { return math.Sin(2e9 * t) }}); err != nil {
		t.Fatal(err)
	}
	for s := 0; s < 60; s++ {
		f.Step()
	}
	cells, worst := DivBMap(f, 1e-10)
	clean := worst
	if len(cells) != 0 || worst > 1e-12 {
		t.Errorf("clean run: %d cells above 1e-10, worst %.3g", len(cells), worst)
	}
	// The source's toroidal moment is zero (a straight element), its loop of B rings it.
	line, err := TraceLine(BLine(f), [3]float64{0.08 + 0.025, 0.08, 0.075}, TraceOptions{Step: 0.0005})
	if err != nil || !line.Closed || math.Abs(line.Normal[2]) < 0.99 {
		t.Errorf("B line around the source: closed %v, normal %v, err %v", line.Closed, line.Normal, err)
	}
	f.B[0][f.index(4, 5, 6)] += 1e-3
	cells, worst = DivBMap(f, 1e-6)
	if len(cells) != 2 || !(cells[0].I == 4 && cells[0].J == 5 && cells[0].K == 6 || cells[0].I == 3 && cells[0].J == 5 && cells[0].K == 6) {
		t.Errorf("planted defect: %d cells, first %+v", len(cells), cells)
	}
	t.Logf("clean run worst div B %.2g; ring around source radius %.4g m; planted defect found at %d cells (worst %.3g)", clean, line.Radius, len(cells), worst)
}
