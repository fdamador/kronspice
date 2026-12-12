// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

import (
	"errors"
	"fmt"
	"math"
	"math/cmplx"
	"math/rand"
	"testing"
)

// The recursive algorithm against the dense inverse: diag G^r and
// diag G^r·Σ^in·G^a of a random complex-symmetric tridiagonal matrix.
func TestRGFTwin(t *testing.T) {
	rng := rand.New(rand.NewSource(3))
	const n = 9
	M := make([]complex128, n)
	off := make([]float64, n-1)
	sin := make([]float64, n)
	for i := range M {
		M[i] = complex(rng.NormFloat64(), 0.1+rng.Float64())
		sin[i] = rng.Float64()
	}
	for i := range off {
		off[i] = rng.NormFloat64()
	}
	gL, G := make([]complex128, n), make([]complex128, n)
	gn, Gn := make([]float64, n), make([]float64, n)
	rgfSolve(M, off, sin, gL, G, gn, Gn)
	// Dense inverse by Gauss–Jordan.
	A := make([][]complex128, n)
	inv := make([][]complex128, n)
	for i := range A {
		A[i] = make([]complex128, n)
		inv[i] = make([]complex128, n)
		A[i][i] = M[i]
		inv[i][i] = 1
		if i > 0 {
			A[i][i-1] = complex(off[i-1], 0)
		}
		if i < n-1 {
			A[i][i+1] = complex(off[i], 0)
		}
	}
	for c := 0; c < n; c++ {
		p := c
		for r := c + 1; r < n; r++ {
			if cmplx.Abs(A[r][c]) > cmplx.Abs(A[p][c]) {
				p = r
			}
		}
		A[c], A[p] = A[p], A[c]
		inv[c], inv[p] = inv[p], inv[c]
		d := A[c][c]
		for j := 0; j < n; j++ {
			A[c][j] /= d
			inv[c][j] /= d
		}
		for r := 0; r < n; r++ {
			if r != c && A[r][c] != 0 {
				f := A[r][c]
				for j := 0; j < n; j++ {
					A[r][j] -= f * A[c][j]
					inv[r][j] -= f * inv[c][j]
				}
			}
		}
	}
	worst := 0.0
	for i := 0; i < n; i++ {
		worst = math.Max(worst, cmplx.Abs(G[i]-inv[i][i])/cmplx.Abs(inv[i][i]))
		gnd := 0.0
		for j := 0; j < n; j++ {
			gnd += abs2(inv[i][j]) * sin[j]
		}
		worst = math.Max(worst, math.Abs(Gn[i]-gnd)/gnd)
	}
	if worst > 1e-12 {
		t.Errorf("RGF vs dense: worst relative %g", worst)
	}
}

func shortWolak(well, barrier, T float64) Device {
	d := wolakDevice(well, barrier, T)
	d.Regions[0].Width, d.Regions[len(d.Regions)-1].Width = 20e-9, 20e-9
	return d
}

// Without scattering and with the window over the whole device, the NEGF
// density and current on a fixed band equal the scattering-state ones of
// Device.Solve (both are the coherent limit: Caroli's formula is
// Tsu–Esaki's, and G^r·Γ·G^a is the sum of scattering states).
func TestNEGFBallisticTwin(t *testing.T) {
	d := shortWolak(4.5e-9, 1.4e-9, 300)
	r, err := d.Solve(0.3, nil)
	if err != nil {
		t.Fatal(err)
	}
	g, _ := d.grid()
	qa, qb := quantumRegion(g)
	N := len(g.z)
	mu := r.Fermi
	n1 := make([]float64, N)
	n2 := make([]float64, N)
	J1 := d.density(g, r.Band, mu, mu-0.3*Charge, n1, qa, qb)
	opt := NEGFOptions{Scattering: Scattering{PhononEnergy: 36e-3 * Charge}, Margin: 1, CollectorMargin: 1}
	opt.defaults()
	s := &negf{opt: opt, d: d, dE: opt.PhononEnergy / float64(opt.Cells)}
	J2, _, _, err := s.density(g, r.Band, mu, mu-0.3*Charge, n2, qa, qb)
	if err != nil {
		t.Fatal(err)
	}
	worst := 0.0
	for j := qa; j <= qb; j++ {
		worst = math.Max(worst, math.Abs(n2[j]-n1[j])/n1[j])
	}
	cons := math.Abs(sum(s.jl)+sum(s.jr)) / math.Abs(sum(s.jl))
	if rel(J2, J1) > 2e-3 || worst > 2e-3 || cons > 1e-3 {
		t.Errorf("NEGF vs scattering states: J %g vs %g (%.2g), density worst %.2g, conservation %.2g", J2, J1, rel(J2, J1), worst, cons)
	}
	t.Logf("coherent twin at 0.3 V: J %.5g vs %.5g A/m² (%.1e), density worst %.1e, |J_L + J_R|/J %.1e, %d cells",
		J2, J1, rel(J2, J1), worst, cons, len(s.jl))
}

func sum(v []float64) float64 {
	s := 0.0
	for _, x := range v {
		s += x
	}
	return s
}

// At zero bias with every scattering on, Pauli blocking makes the Born
// fixed point the equilibrium one, G^n = f·A at every node and energy
// (the Kubo–Martin–Schwinger condition), and no current flows.
func TestNEGFEquilibrium(t *testing.T) {
	d := shortWolak(4.5e-9, 1.4e-9, 300)
	r, err := d.Solve(0, nil)
	if err != nil {
		t.Fatal(err)
	}
	g, _ := d.grid()
	qa, qb := quantumRegion(g)
	opt := NEGFOptions{Scattering: GaAsScattering(300)}
	opt.defaults()
	s := &negf{opt: opt, d: d, dE: opt.PhononEnergy / float64(opt.Cells)}
	n := make([]float64, len(g.z))
	J, _, _, err := s.density(g, r.Band, r.Fermi, r.Fermi, n, qa, qb)
	if err != nil {
		t.Fatal(err)
	}
	kT := Boltzmann * 300
	worst, top := 0.0, 0.0
	for k := range s.aE {
		f := 1 / (1 + math.Exp((float64(s.k0+k)*s.dE-r.Fermi)/kT))
		for i := range s.aE[k] {
			worst = math.Max(worst, math.Abs(s.nE[k][i]-f*s.aE[k][i]))
			top = math.Max(top, f*s.aE[k][i])
		}
	}
	jabs := 0.0
	for _, v := range s.jl {
		jabs += math.Abs(v)
	}
	if worst > 1e-2*top || math.Abs(J) > 1e-3*jabs {
		t.Errorf("equilibrium: |n − f·a| %.2g of the largest, J %g of Σ|j| %g", worst/top, J, jabs)
	}
	t.Logf("equilibrium with scattering: |G^n − f·A| ≤ %.1e of the largest, J %.1e A/m² (Σ|j(E)| %.2g), %d Born iterations",
		worst/top, J, jabs, s.total)
}

// With scattering at 0.4 V: both leads carry the same current, and the
// heat left in the window by the electrons' energy flux equals what the
// phonons took away (emission − absorption, ħω each), and is less than
// the electrical power J·V. Below the peak, phonon-assisted paths add to
// the coherent current.
func TestNEGFScattering(t *testing.T) {
	d := shortWolak(4.5e-9, 1.4e-9, 300)
	opt := NEGFOptions{Scattering: GaAsScattering(300), SCBATol: 1e-4}
	r, err := d.SolveNEGF(0.4, nil, opt)
	if err != nil {
		t.Fatal(err)
	}
	b, err := d.Solve(0.4, nil)
	if err != nil {
		t.Fatal(err)
	}
	cons := math.Abs(r.JLeft+r.JRight) / r.JLeft
	ledger := math.Abs(r.Heat-r.HeatPhonons) / r.HeatPhonons
	if cons > 2e-3 || ledger > 1e-2 || !(r.Heat > 0 && r.Heat < r.Current*0.4) || !(r.Current > b.Current) {
		t.Errorf("J_L %g, J_R %g (%.2g); heat %g vs phonons %g (%.2g), J·V %g; coherent J %g",
			r.JLeft, r.JRight, cons, r.Heat, r.HeatPhonons, ledger, r.Current*0.4, b.Current)
	}
	t.Logf("0.4 V with scattering: J %.1f kA/cm² (coherent %.1f), |J_L + J_R|/J %.1e, heat in window %.3g W/m² = %.1f %% of J·V, phonon count %.3g (%.1e), %d Born iterations",
		r.Current/1e7, b.Current/1e7, cons, r.Heat, 100*r.Heat/(r.Current*0.4), r.HeatPhonons, ledger, r.SCBAIter)
}

func quantumRegion(g *spGrid) (int, int) {
	qa, qb := -1, -1
	for j := range g.offset {
		if g.offset[j] != 0 {
			if qa < 0 {
				qa = j
			}
			qb = j
		}
	}
	return qa, qb
}

func TestNEGFErrors(t *testing.T) {
	d := shortWolak(4.5e-9, 1.4e-9, 300)
	if _, err := d.SolveNEGF(0, nil, NEGFOptions{}); !errors.Is(err, ErrBadStructure) {
		t.Errorf("no phonon energy: %v", err)
	}
	o := NEGFOptions{Scattering: GaAsScattering(300)}
	o.Polar = -1
	if _, err := d.SolveNEGF(0, nil, o); !errors.Is(err, ErrBadStructure) {
		t.Errorf("negative coupling: %v", err)
	}
}

// The Wolak et al. (1991) diodes (TestRTDMeasuredWolak, TestSPWolak) with
// the NEGF model: GaAs polar optical and acoustic phonons in a window holding
// 12 nm of the emitter (its accumulation layer and notch, filled by a
// 0.1 ps contact relaxation) and 1 nm of the collector; up-sweeps at
// 300 K and 77 K on a 50 mV grid to 1.4 V, against the measured
// room-temperature peaks and 77 K peak-to-valley ratios. One subtest per
// wafer and temperature (e.g. -run 'TestNEGFWolak/300K_iii').
func TestNEGFWolak(t *testing.T) {
	if testing.Short() {
		t.Skip("long: six NEGF I(V) sweeps")
	}
	type wafer struct {
		name          string
		well, barrier float64
		jp300, pvr77  float64
	}
	for _, T := range []float64{300, 77} {
		for _, w := range []wafer{{"i", 4.5e-9, 1.7e-9, 1.4e9, 3.3}, {"ii", 5.1e-9, 1.4e-9, 2.5e9, 3.1}, {"iii", 4.5e-9, 1.4e-9, 2.0e9, 3.0}} {
			T, w := T, w
			t.Run(fmt.Sprintf("%gK_%s", T, w.name), func(t *testing.T) {
				opt := NEGFOptions{Scattering: GaAsScattering(T), Margin: 12e-9, ContactRelaxation: HBar / 1e-13,
					SCBATol: 1e-3, Tol: 1e-3, Cells: 18}
				d := wolakDevice(w.well, w.barrier, T)
				var r *NEGFResult
				var vs, js []float64
				for i := 0; i <= 28; i++ {
					v := 0.05 * float64(i)
					next, err := d.SolveNEGF(v, r, opt)
					if errors.Is(err, ErrNoSCBA) && len(js) > 2 && js[len(js)-1] < js[len(js)-2] {
						// Deep in the valley at 77 K the Born loop can stall
						// (wafer (i) at 0.8 V); the valley read so far is
						// then an upper bound on it.
						t.Logf("%.3f V: %v; sweep ends, valley is an upper bound", v, err)
						break
					}
					if err != nil {
						t.Fatalf("%.3f V: %v", v, err)
					}
					r = next
					if c := math.Abs(r.JLeft+r.JRight) / r.JLeft; v > 0 && c > 0.05 {
						t.Errorf("%.3f V: |J_L + J_R|/J %.2g", v, c)
					}
					vs, js = append(vs, v), append(js, r.Current)
					t.Logf("%.3f V: %.2f kA/cm², heat in window %.1f %% of J·V, %d Born", v, r.Current/1e7, 100*r.Heat/(r.Current*v+1e-300), r.SCBAIter)
				}
				// The first peak (the ground resonance) and the valley after
				// it, before the current rises again toward the next
				// resonance and over the barriers.
				ip := 0
				for ip+1 < len(js) && js[ip+1] >= js[ip] {
					ip++
				}
				iv := ip
				for iv+1 < len(js) && js[iv+1] <= js[iv] {
					iv++
				}
				if ip >= len(js)-1 {
					t.Fatalf("no peak below %.2f V", vs[ip])
				}
				t.Logf("wafer (%s), %g K: peak %.1f kA/cm² at %.2f V, valley %.1f kA/cm² at %.2f V, PVR %.2f (measured: peak %.0f kA/cm² at 300 K, PVR %.1f at 77 K)",
					w.name, T, js[ip]/1e7, vs[ip], js[iv]/1e7, vs[iv], js[ip]/js[iv], w.jp300/1e7, w.pvr77)
			})
		}
	}
}
