// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

import (
	"errors"
	"math"
	"math/cmplx"
	"testing"

	"github.com/fdamador/kronspice/analysis"
)

// With a separable potential V = V_x(x) + V_y(y) and a product start, the
// 2-D split step is the product of the two 1-D split steps to round-off
// (the axes' factors commute), and the 1-D split step approaches
// Crank–Nicolson as dt² (Lattice, Q6).
func TestGridSeparableProduct(t *testing.T) {
	dx := 0.2e-9
	nx, ny := 90, 70
	w := 3e13
	vx := func(x float64) float64 { return 0.5 * mGaAs * w * w * x * x }
	vy := func(y float64) float64 {
		if math.Abs(y) < 0.6e-9 {
			return 0.1 * eV
		}
		return 0
	}
	g := Grid{N: [3]int{nx, ny, 1}, X0: [3]float64{-float64(nx/2) * dx, -float64(ny/2) * dx}, Dx: [3]float64{dx, dx}, Mass: mGaAs}
	g.Potential = make([]float64, nx*ny)
	for n := range g.Potential {
		x := g.X(n)
		g.Potential[n] = vx(x[0]) + vy(x[1])
	}
	gx := Grid{N: [3]int{nx, 1, 1}, X0: g.X0, Dx: g.Dx, Mass: mGaAs, Potential: make([]float64, nx)}
	gy := Grid{N: [3]int{ny, 1, 1}, X0: [3]float64{g.X0[1]}, Dx: g.Dx, Mass: mGaAs, Potential: make([]float64, ny)}
	for i := 0; i < nx; i++ {
		gx.Potential[i] = vx(gx.X(i)[0])
	}
	for j := 0; j < ny; j++ {
		gy.Potential[j] = vy(gy.X(j)[0])
	}
	s0 := 1.5e-9
	k0 := [3]float64{0.3e9, -0.6e9}
	psi := g.Gaussian([3]float64{1e-9, -3e-9}, [3]float64{s0, s0}, k0)
	px := gx.Gaussian([3]float64{1e-9}, [3]float64{s0}, [3]float64{k0[0]})
	py := gy.Gaussian([3]float64{-3e-9}, [3]float64{s0}, [3]float64{k0[1]})
	dt, steps := 2e-16, 300
	out, err := g.Split(psi, dt, steps)
	if err != nil {
		t.Fatal(err)
	}
	ox, _ := gx.Split(px, dt, steps)
	oy, _ := gy.Split(py, dt, steps)
	worst := 0.0
	for n := range out {
		c := g.Cell(n)
		worst = math.Max(worst, cmplx.Abs(out[n]-ox[c[0]]*oy[c[1]]))
	}
	peak := 0.0
	for _, p := range out {
		peak = math.Max(peak, cmplx.Abs(p))
	}
	if worst > 1e-12*peak {
		t.Errorf("2-D vs product of 1-D: %.2g of the peak", worst/peak)
	}
	if d := math.Abs(g.Norm(out) - 1); d > 1e-12 {
		t.Errorf("norm drift %.2g", d)
	}
	// 1-D split against Crank–Nicolson: the gap falls as dt².
	l := Lattice{N: nx, X0: g.X0[0], Dx: dx, Mass: mGaAs, Potential: gx.Potential}
	gap := func(dt float64, steps int) float64 {
		a, _ := gx.Split(px, dt, steps)
		b, _ := l.CrankNicolson(px, dt, steps)
		m := 0.0
		for i := range a {
			m = math.Max(m, cmplx.Abs(a[i]-b[i]))
		}
		return m
	}
	g1, g2 := gap(4e-16, 150), gap(2e-16, 300)
	if r := g1 / g2; r < 3.6 || r > 4.4 {
		t.Errorf("split vs CN gap %.3g → %.3g (ratio %.2f, want 4)", g1, g2, r)
	}
	t.Logf("2-D = 1-D ⊗ 1-D to %.1e; split vs CN %.2e → %.2e (ratio %.2f)", worst/peak, g1, g2, g1/g2)
}

// A free anisotropic packet spreads along each axis as
// σ_k(t) = σ_k√(1 + (ħt/2mσ_k²)²).
func TestGrid2DSpreading(t *testing.T) {
	dx := 0.25e-9
	n := 240
	g := Grid{N: [3]int{n, n, 1}, X0: [3]float64{-30e-9, -30e-9}, Dx: [3]float64{dx, dx}, Mass: mGaAs}
	sx, sy := 2.5e-9, 4e-9
	psi := g.Gaussian([3]float64{}, [3]float64{sx, sy}, [3]float64{})
	tt := 2 * 2 * mGaAs * sx * sx / HBar
	out, err := g.Split(psi, tt/800, 800)
	if err != nil {
		t.Fatal(err)
	}
	_, s := g.Moments(out)
	for k, s0 := range []float64{sx, sy} {
		want := s0 * math.Sqrt(1+sq(HBar*tt/(2*mGaAs*s0*s0)))
		if d := rel(s[k], want); d > 3e-3 {
			t.Errorf("axis %d: spread %g nm, analytic %g (%.1e)", k, s[k]*1e9, want*1e9, d)
		}
	}
	if d := math.Abs(g.Norm(out) - 1); d > 1e-12 {
		t.Errorf("norm drift %.2g", d)
	}
	t.Logf("2-D spreading: σx %.4f nm, σy %.4f nm", s[0]*1e9, s[1]*1e9)
}

// A coherent state in a 3-D anisotropic oscillator: the 3-D split step is
// the product of the three 1-D ones to round-off (the 1-D oscillator is
// checked against the analytic orbit in TestCoherentStateHO), and on this
// coarse grid (Δx/σ ≈ 0.2) the orbit x₀cos ω_x t, (p₀/mω_y)sin ω_y t is
// followed to the lattice error, (Δx/σ)² order; norm to round-off.
func TestGrid3DOrbit(t *testing.T) {
	dx := 0.35e-9
	n := 56
	w := [3]float64{2e14, 3e14, 4e14}
	h := float64(n-1) / 2 * dx
	g := Grid{N: [3]int{n, n, n}, X0: [3]float64{-h, -h, -h}, Dx: [3]float64{dx, dx, dx}, Mass: mGaAs}
	g.Potential = make([]float64, n*n*n)
	var line [3]Grid
	for k := 0; k < 3; k++ {
		line[k] = Grid{N: [3]int{n, 1, 1}, X0: [3]float64{-h}, Dx: [3]float64{dx}, Mass: mGaAs, Potential: make([]float64, n)}
		for i := 0; i < n; i++ {
			x := line[k].X(i)[0]
			line[k].Potential[i] = 0.5 * mGaAs * w[k] * w[k] * x * x
		}
	}
	for c := range g.Potential {
		x := g.X(c)
		for k := 0; k < 3; k++ {
			g.Potential[c] += 0.5 * mGaAs * w[k] * w[k] * x[k] * x[k]
		}
	}
	var s0 [3]float64
	for k := range s0 {
		s0[k] = math.Sqrt(HBar / (2 * mGaAs * w[k]))
	}
	x0 := 1.5 * s0[0]
	ky := 1.5 * s0[1] * mGaAs * w[1] / HBar // ⟨y⟩ amplitude 1.5σ_y
	psi := g.Gaussian([3]float64{x0, 0, 0}, s0, [3]float64{0, ky, 0})
	var p1 [3][]complex128
	p1[0] = line[0].Gaussian([3]float64{x0}, [3]float64{s0[0]}, [3]float64{})
	p1[1] = line[1].Gaussian([3]float64{}, [3]float64{s0[1]}, [3]float64{ky})
	p1[2] = line[2].Gaussian([3]float64{}, [3]float64{s0[2]}, [3]float64{})
	E0 := g.Energy(psi)
	T := 2 * math.Pi / w[0]
	steps := 400
	worstX, worstP := 0.0, 0.0
	cur := psi
	for q := 1; q <= 4; q++ {
		var err error
		dt := T / 4 / float64(steps)
		cur, err = g.Split(cur, dt, steps)
		if err != nil {
			t.Fatal(err)
		}
		for k := 0; k < 3; k++ {
			p1[k], _ = line[k].Split(p1[k], dt, steps)
		}
		dev, peak := 0.0, 0.0
		for c, v := range cur {
			ijk := g.Cell(c)
			dev = math.Max(dev, cmplx.Abs(v-p1[0][ijk[0]]*p1[1][ijk[1]]*p1[2][ijk[2]]))
			peak = math.Max(peak, cmplx.Abs(v))
		}
		worstP = math.Max(worstP, dev/peak)
		tt := float64(q) * T / 4
		m, _ := g.Moments(cur)
		worstX = math.Max(worstX, math.Abs(m[0]-x0*math.Cos(w[0]*tt))/x0)
		worstX = math.Max(worstX, math.Abs(m[1]-1.5*s0[1]*math.Sin(w[1]*tt))/(1.5*s0[1]))
	}
	if worstP > 1e-11 {
		t.Errorf("3-D vs product of 1-D: %.2g of the peak", worstP)
	}
	if worstX > 0.1 {
		t.Errorf("3-D orbit off by %.2g", worstX)
	}
	if d := math.Abs(g.Norm(cur) - 1); d > 1e-11 {
		t.Errorf("norm drift %.2g", d)
	}
	t.Logf("3-D oscillator (%d³ cells): 3-D = 1-D⊗1-D⊗1-D to %.1e, orbit %.1e (lattice), norm %.1e, energy %.1e",
		n, worstP, worstX, math.Abs(g.Norm(cur)-1), rel(g.Energy(cur), E0))
}

// A non-separable potential, V = a·r⁴: the split solver against the full
// Crank–Nicolson that kronspice's .TRAN performs on the grid's circuit, and
// the angular momentum of a rotating packet kept by the symmetric
// potential.
func TestGridNonSeparableNetwork(t *testing.T) {
	dx := 0.5e-9
	n := 14
	h := float64(n-1) / 2 * dx
	g := Grid{N: [3]int{n, n, 1}, X0: [3]float64{-h, -h}, Dx: [3]float64{dx, dx}, Mass: mGaAs}
	g.Potential = make([]float64, n*n)
	a := 0.05 * eV / math.Pow(2e-9, 4)
	for c := range g.Potential {
		x := g.X(c)
		r2 := x[0]*x[0] + x[1]*x[1]
		g.Potential[c] = a * r2 * r2
	}
	psi := g.Gaussian([3]float64{0.8e-9, 0}, [3]float64{1.2e-9, 1.2e-9}, [3]float64{0, 0.5e9})
	tEnd := 3e-14 // ≈ 100 hop times ħ/t
	ref, err := g.Split(psi, tEnd/4000, 4000)
	if err != nil {
		t.Fatal(err)
	}
	c, err := g.Network(psi, 1e-12, 1)
	if err != nil {
		t.Fatal(err)
	}
	wf, err := analysis.Tran(c, analysis.TranSpec{Step: tEnd / 100, Stop: tEnd, MaxStep: tEnd / 4000, UIC: true},
		analysis.TranOptions{TrTol: 1, ChgTol: 1e-24})
	if err != nil {
		t.Fatal(err)
	}
	k := len(wf.Time) - 1
	got := g.State(func(node string) float64 { v, _ := wf.NodeVoltage(node); return v[k] }, 1)
	worst, peak := 0.0, 0.0
	for i := range got {
		worst = math.Max(worst, cmplx.Abs(got[i]-ref[i]))
		peak = math.Max(peak, cmplx.Abs(ref[i]))
	}
	if worst > 2e-3*peak {
		t.Errorf("kronspice network vs split solver: %.2g of the peak", worst/peak)
	}
	if d := math.Abs(g.Norm(got) - 1); d > 1e-5 {
		t.Errorf("kronspice probability drift %.2g", d)
	}
	t.Logf("non-separable r⁴ well (%d×%d): network vs split %.1e of peak, probability %.1e",
		n, n, worst/peak, math.Abs(g.Norm(got)-1))
}

// In the same r⁴ well on a fine grid, a packet launched sideways circles
// the centre and its ⟨L_z⟩ is kept (the potential is round; the square
// lattice breaks the symmetry only at order (Δx/σ)²).
func TestGridAngularMomentum(t *testing.T) {
	dx := 0.1e-9
	n := 160
	h := float64(n-1) / 2 * dx
	g := Grid{N: [3]int{n, n, 1}, X0: [3]float64{-h, -h}, Dx: [3]float64{dx, dx}, Mass: mGaAs}
	g.Potential = make([]float64, n*n)
	a := 0.05 * eV / math.Pow(2e-9, 4)
	for c := range g.Potential {
		x := g.X(c)
		r2 := x[0]*x[0] + x[1]*x[1]
		g.Potential[c] = a * r2 * r2
	}
	psi := g.Gaussian([3]float64{1.5e-9, 0}, [3]float64{1e-9, 1e-9}, [3]float64{0, 0.4e9})
	out, err := g.Split(psi, 1e-17, 20000)
	if err != nil {
		t.Fatal(err)
	}
	L0, L1 := g.AngularMomentum(psi), g.AngularMomentum(out)
	m, _ := g.Moments(out)
	if math.Abs(L1-L0) > 0.01*math.Abs(L0) {
		t.Errorf("⟨L_z⟩ %g ħ → %g ħ", L0/HBar, L1/HBar)
	}
	t.Logf("r⁴ well, %d×%d: ⟨L_z⟩ %.4f → %.4f ħ over 0.2 ps, centre at (%.2f, %.2f) nm", n, n, L0/HBar, L1/HBar, m[0]*1e9, m[1]*1e9)
}

func TestGridErrors(t *testing.T) {
	cases := []Grid{
		{N: [3]int{1, 1, 1}, Mass: 1},
		{N: [3]int{10, 2, 1}, Dx: [3]float64{1, 1}, Mass: 1},
		{N: [3]int{10, 1, 1}, Dx: [3]float64{0}, Mass: 1},
		{N: [3]int{10, 1, 1}, Dx: [3]float64{1}, Mass: 1, Potential: make([]float64, 3)},
	}
	for i, g := range cases {
		if _, err := g.Split(make([]complex128, g.size()), 1, 1); !errors.Is(err, ErrBadGrid) {
			t.Errorf("case %d: %v", i, err)
		}
	}
}
