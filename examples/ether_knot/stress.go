// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

// The ether's stress tensor. For a static field with energy density
//
//	e = κ2 Σ_i ∂_i n·∂_i n + κ4 Σ_{i<j} F_ij²,   F_ij = n·(∂_i n × ∂_j n)
//
// (F_12 = B_n,3 and so on, so the second term is κ4|B_n|²), the
// momentum flux (stress with pressure positive) is
//
//	T_ij = ∂e/∂(∂_i n)·∂_j n − δ_ij e = 2κ2 ∂_i n·∂_j n + 2κ4 Σ_l F_il F_jl − δ_ij e
//
// (the canonical tensor of a Lagrangian L = (kinetic) − e, here already
// symmetric; Faddeev & Niemi's model, as in the Skyrme case of Cebulla,
// Goeke, Ossmann & Schweitzer, Prog. Theor. Phys. 117, 2007). Its two
// parts:
//
//   - the magnetic term alone gives κ4(δ_ij|B|² − 2B_iB_j): Maxwell's
//     magnetic stress with 1/2μ0 → κ4 — pressure |B|² across the lines,
//     tension |B|² along them — and trace +e4: it pushes outward everywhere;
//   - the stiffness term alone gives trace −e2: it pulls inward
//     everywhere (a tension; for the knot, the Poincaré stress).
//
// A static solution has ∂_i T_ij = 0 at every point (force balance), so
// ∫T_ij d³x = 0 for each component (von Laue's condition); its trace is
// Derrick's virial E4 − E2 = 0.

import (
	"bufio"
	"fmt"
	"math"
	"os"
	"sync"
)

// StressAt is T_ab for the derivatives D[a] = ∂_a n along orthonormal
// directions a, at a point where the field is n.
func StressAt(n [3]float64, D [3][3]float64, k2, k4 float64) (T [3][3]float64, e2, e4 float64) {
	var F [3][3]float64
	for a := 0; a < 3; a++ {
		for b := 0; b < 3; b++ {
			F[a][b] = dot(n, cross(D[a], D[b]))
		}
	}
	for a := 0; a < 3; a++ {
		e2 += dot(D[a], D[a])
		for b := a + 1; b < 3; b++ {
			e4 += F[a][b] * F[a][b]
		}
	}
	e := k2*e2 + k4*e4
	for a := 0; a < 3; a++ {
		for b := 0; b < 3; b++ {
			s := 2 * k2 * dot(D[a], D[b])
			for l := 0; l < 3; l++ {
				s += 2 * k4 * F[a][l] * F[b][l]
			}
			if a == b {
				s -= e
			}
			T[a][b] = s
		}
	}
	return T, e2, e4
}

// StressMap is the stress of an axisymmetric field on the nodes
// (i = 0..NR−2, j = 1..NZ−2), in the cylindrical frame (ρ, φ, z) = (0, 1, 2).
type StressMap struct {
	NR, NZ int
	H      float64
	T      [][3][3]float64 // per node a.at(i, j); zero on the edges
	E2, E4 []float64       // per-node densities (couplings excluded)
}

// Stress evaluates T at every interior node with central differences (as
// the magnetic energy is discretized): ∂_ρ n = m_ρ, (1/ρ)∂_φ n = (ẑ × m)/ρ,
// ∂_z n = m_z, at φ = 0. Next to the axis the mirror node R_z(π)m is used.
func (a *Axi) Stress() *StressMap {
	s := &StressMap{NR: a.NR, NZ: a.NZ, H: a.H}
	N := a.NR * a.NZ
	s.T = make([][3][3]float64, N)
	s.E2 = make([]float64, N)
	s.E4 = make([]float64, N)
	h := a.H
	for j := 1; j < a.NZ-1; j++ {
		for i := 0; i < a.NR-1; i++ {
			n := a.at(i, j)
			p := a.vec(n)
			pm := [3]float64{-p[0], -p[1], p[2]}
			if i > 0 {
				pm = a.vec(a.at(i-1, j))
			}
			r := a.rho(i)
			var D [3][3]float64
			D[0] = scale(sub(a.vec(a.at(i+1, j)), pm), 1/(2*h))
			D[1] = scale(zc(p), 1/r)
			D[2] = scale(sub(a.vec(a.at(i, j+1)), a.vec(a.at(i, j-1))), 1/(2*h))
			s.T[n], s.E2[n], s.E4[n] = StressAt(p, D, a.K2, a.K4)
		}
	}
	return s
}

func (s *StressMap) at(i, j int) int   { return i + s.NR*j }
func (s *StressMap) rho(i int) float64 { return (float64(i) + 0.5) * s.H }

// Laue holds the integrals that vanish for a static solution, each
// divided by the energy E = ∫(κ2e2 + κ4e4) d³x of the same map.
type Laue struct {
	E            float64 // ∫e d³x
	Zz           float64 // ∫T_zz d³x / E
	Perp         float64 // ∫(T_ρρ + T_φφ) d³x / E  (= 2∫T_xx)
	Rz           float64 // ∫T_ρz d³x / E (zero by the z ↔ −z symmetry too)
	PhiPlane     float64 // 2π∫T_φφ dρ dz / (E/ℓ): radial balance, ∂_ρ(ρT_ρρ) + … = T_φφ
	Trace        float64 // ∫tr T d³x / E = (E4 − E2)/E
	PushOut      float64 // ∫ max(tr T, 0) d³x / E: where the field pushes outward
	ForceResidRM float64 // rms of ∂_i T_ij over rms of its separate terms, ρ ≥ 0.3 ℓ (0 at a static solution)
	ForceAxis    float64 // the same within 0.3 ℓ of the axis, where the 1/ρ terms carry the grid error
}

// Laue integrates the map (weight 2πρh² per node) and measures the local
// force balance in cylindrical components:
//
//	f_ρ = ∂_ρT_ρρ + ∂_zT_ρz + (T_ρρ − T_φφ)/ρ
//	f_φ = ∂_ρT_ρφ + ∂_zT_zφ + 2T_ρφ/ρ
//	f_z = ∂_ρT_ρz + ∂_zT_zz + T_ρz/ρ
//
// on nodes two or more away from every edge, reported apart for ρ ≥ 0.3 ℓ
// and nearer the axis (there (T_ρρ − T_φφ)/ρ is a difference of large
// terms over a small ρ, and the grid's axis treatment does not converge).
func (s *StressMap) Laue(k2, k4 float64) Laue {
	var L Laue
	h := s.H
	var zz, perp, rz, phi, tr, out float64
	for j := 1; j < s.NZ-1; j++ {
		for i := 0; i < s.NR-1; i++ {
			n := s.at(i, j)
			r := s.rho(i)
			w := 2 * math.Pi * r * h * h
			T := s.T[n]
			L.E += w * (k2*s.E2[n] + k4*s.E4[n])
			zz += w * T[2][2]
			perp += w * (T[0][0] + T[1][1])
			rz += w * T[0][2]
			phi += 2 * math.Pi * h * h * T[1][1]
			t := T[0][0] + T[1][1] + T[2][2]
			tr += w * t
			if t > 0 {
				out += w * t
			}
		}
	}
	L.Zz, L.Perp, L.Rz, L.Trace, L.PushOut = zz/L.E, perp/L.E, rz/L.E, tr/L.E, out/L.E
	L.PhiPlane = phi / L.E
	var num, den, numA, denA float64
	for j := 2; j < s.NZ-2; j++ {
		for i := 1; i < s.NR-2; i++ {
			r := s.rho(i)
			w := r
			c := s.T[s.at(i, j)]
			dr := func(a, b int) float64 { return (s.T[s.at(i+1, j)][a][b] - s.T[s.at(i-1, j)][a][b]) / (2 * h) }
			dz := func(a, b int) float64 { return (s.T[s.at(i, j+1)][a][b] - s.T[s.at(i, j-1)][a][b]) / (2 * h) }
			terms := [3][3]float64{
				{dr(0, 0), dz(0, 2), (c[0][0] - c[1][1]) / r},
				{dr(0, 1), dz(2, 1), 2 * c[0][1] / r},
				{dr(0, 2), dz(2, 2), c[0][2] / r},
			}
			for _, t := range terms {
				f := t[0] + t[1] + t[2]
				q := t[0]*t[0] + t[1]*t[1] + t[2]*t[2]
				if r >= 0.3 {
					num += w * f * f
					den += w * q
				} else {
					numA += w * f * f
					denA += w * q
				}
			}
		}
	}
	if den > 0 {
		L.ForceResidRM = math.Sqrt(num / den)
	}
	if denA > 0 {
		L.ForceAxis = math.Sqrt(numA / denA)
	}
	return L
}

// runStress relaxes the knot on a sequence of grids (box 8 ℓ, in parallel), prints
// the von Laue integrals and the local force balance for each, and writes
// each map as CSV (ρ, z, T_ρρ, T_φφ, T_zz, T_ρz, T_ρφ, T_zφ, e2, e4).
func runStress(dir string) error {
	fmt.Println("ether_knot stress tensor: T_ij = 2κ2 ∂_i n·∂_j n + 2κ4 Σ_l F_il F_jl − δ_ij e (pressure positive)")
	fmt.Println("magnetic part = Maxwell's magnetic stress (trace +e4, outward); stiffness part trace −e2 (inward)")
	fmt.Println("static solution: ∂_i T_ij = 0 everywhere and ∫T_ij d³x = 0 (von Laue). Integrals divided by E.")
	fmt.Println("   h (ℓ) | steps | E | ∫T_zz | ∫(T_ρρ+T_φφ) | ∫T_ρz | 2π∫T_φφ dρdz | ∫tr T = (E4−E2) | ∫(tr T)>0 | force residual ρ≥0.3 | ρ<0.3")
	hs := []float64{0.14, 0.1, 0.07}
	rows := make([]string, len(hs))
	maps := make([]*StressMap, len(hs))
	var wg sync.WaitGroup
	for k, h := range hs {
		wg.Add(1)
		go func(k int, h float64) {
			defer wg.Done()
			a := NewAxi(8, 8, h, 1, 1, 1)
			_, _, n := a.Relax(60000, 0.05, 1e-8, 0, nil)
			s := a.Stress()
			l := s.Laue(1, 1)
			maps[k] = s
			rows[k] = fmt.Sprintf("   %5g | %6d | %.2f | %+.4f | %+.4f | %+.1e | %+.4f | %+.4f | %.4f | %.4f | %.3f",
				h, n, l.E, l.Zz, l.Perp, l.Rz, l.PhiPlane, l.Trace, l.PushOut, l.ForceResidRM, l.ForceAxis)
		}(k, h)
	}
	wg.Wait()
	for k, h := range hs {
		fmt.Println(rows[k])
		if err := maps[k].WriteCSV(fmt.Sprintf("%s/stress_b8_h%g.csv", dir, h)); err != nil {
			return err
		}
	}
	return nil
}

// WriteCSV writes the map, one row per interior node.
func (s *StressMap) WriteCSV(path string) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	w := bufio.NewWriter(f)
	fmt.Fprintln(w, "rho,z,Trr,Tpp,Tzz,Trz,Trp,Tzp,e2,e4")
	for j := 1; j < s.NZ-1; j++ {
		z := -float64(s.NZ-1)/2*s.H + float64(j)*s.H
		for i := 0; i < s.NR-1; i++ {
			n := s.at(i, j)
			T := s.T[n]
			fmt.Fprintf(w, "%.4f,%.4f,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e\n", s.rho(i), z,
				T[0][0], T[1][1], T[2][2], T[0][2], T[0][1], T[2][1], s.E2[n], s.E4[n])
		}
	}
	if err := w.Flush(); err != nil {
		f.Close()
		return err
	}
	return f.Close()
}
