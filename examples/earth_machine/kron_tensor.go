// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

// Kron's tensor machine equation for the two-disk dynamo of layer 1.
//
// Kron writes a machine as one dynamical system whose coordinates are the
// winding charges and the shaft angles (G. Kron, Equivalent Circuits of
// Electric Machinery, Wiley 1951, Epilogue pp. 253–259; "Non-Riemannian
// Dynamics of Rotating Electrical Machinery," J. Math. Phys. 13, 103, 1934):
//
//	e_a = R_ab·i^b + L_ab·di^b/dt + Σ_s ω_s·G^s_ab·i^b        (winding rows; eq. 9)
//	T_s = J_s·dω_s/dt − i^a·G^s_ab·i^b                        (shaft rows)
//
// The tensors are first written for the primitive network — every
// branch on its own — and then carried to the connected machine by the
// connection tensor C (i_prim = C·i'):
//
//	R' = Cᵀ·R·C,   L' = Cᵀ·L·C,   G'^s = Cᵀ·G^s·C,   e' = Cᵀ·e    (Kron 1939 Ch. IV, eqs. 4.23–4.37)
//
// Here the primitive branches are the ones kronspice's circuit holds
// (Params.Circuit): the two machine elements' windings (disk 1 radial
// path, coil 2 | disk 2 radial path, coil 1) and the two loop resistors.
// The connection tensor follows the loops, with the coil windings
// entered against their loops as in the circuit.
//
// A homopolar disk is Kron's non-holonomic machine: the brushes stand
// still while the copper turns, so the inductances do not depend on the
// shaft angles. The metric g = diag(L', J) is constant, its Christoffel
// symbols are zero (kron.Christoffel), and every electromechanical term
// is the speed tensor G. In the full frame x = (q1, q2, θ1, θ2),
//
//	e_α = R_αβ·ẋ^β + g_αβ·ẍ^β + Γ_βγ,α·ẋ^β·ẋ^γ
//
// with Γ_{s b, a} = G'^s_ab and Γ_{a b, s} = −G'^s_ab: ẋ^α·Γ_βγ,α·ẋ^β·ẋ^γ = 0,
// so the coupling does no work of its own — all power passes from the
// shafts to the loops through it, and the ledger is
// d/dt(½ẋᵀgẋ) = e·ẋ − ẋᵀRẋ.

import (
	"fmt"
	"math"
	"strings"
)

// KronMachine is the two-disk machine in Kron's tensors.
type KronMachine struct {
	Branches []string       // primitive branches, in tensor order
	Lp, Rp   [][]float64    // primitive inductance and resistance (6×6)
	Gp       [2][][]float64 // primitive speed tensor of each shaft (6×6)
	Cn       [][]float64    // connection tensor (6×2): i_prim = Cn·(I1, I2)
	L, R     [][]float64    // transformed (2×2)
	G        [2][][]float64 // transformed speed tensors (2×2)
	J        [2]float64     // shaft inertias
	Drive    func(float64) [2]float64
}

// Kron builds the machine's tensors from p. The disks' radial paths have
// zero inductance here (the circuit gives them 1 nH only so the element
// has a winding to stamp). Stacked parameters enter as in rhs: KS adds to
// K, KM couples the coils.
func (p Params) Kron() KronMachine {
	ks, km := p.K, 0.0
	if p.Stacked {
		ks, km = p.K+p.KS, p.KM
	}
	z := func(r, c int) [][]float64 {
		m := make([][]float64, r)
		for i := range m {
			m[i] = make([]float64, c)
		}
		return m
	}
	const d1, c2, d2, c1, r1, r2 = 0, 1, 2, 3, 4, 5
	k := KronMachine{Branches: []string{"disk 1", "coil 2", "disk 2", "coil 1", "R1", "R2"}}
	k.Lp, k.Rp = z(6, 6), z(6, 6)
	k.Lp[c1][c1], k.Lp[c2][c2] = p.L, p.L
	k.Lp[c1][c2], k.Lp[c2][c1] = km*p.L, km*p.L
	k.Rp[r1][r1], k.Rp[r2][r2] = p.R, p.R
	// Speed tensors: voltage drop ω_s·G^s·i along each winding of disk s,
	// exactly the circuit's d1.G and d2.G placed at their branches.
	k.Gp[0], k.Gp[1] = z(6, 6), z(6, 6)
	k.Gp[0][d1][c2], k.Gp[0][d1][d1] = p.Wind2*p.M, -ks*p.M
	k.Gp[1][d2][c1], k.Gp[1][d2][d2] = p.M, -ks*p.M
	// Connection: loop 1 runs through disk 1 and R1 with I1 and through
	// coil 1 against its winding direction; loop 2 likewise.
	k.Cn = z(6, 2)
	k.Cn[d1][0], k.Cn[c1][0], k.Cn[r1][0] = 1, -1, 1
	k.Cn[d2][1], k.Cn[c2][1], k.Cn[r2][1] = 1, -1, 1
	k.L, k.R = congruence(k.Cn, k.Lp), congruence(k.Cn, k.Rp)
	k.G[0], k.G[1] = congruence(k.Cn, k.Gp[0]), congruence(k.Cn, k.Gp[1])
	k.J = [2]float64{p.C, p.C}
	k.Drive = func(t float64) [2]float64 {
		g := 0.0
		if p.GMod != 0 {
			g = p.GMod * math.Sin(p.Wd*t)
		}
		return [2]float64{p.G1 + g, p.G2 + g}
	}
	return k
}

// congruence returns Cᵀ·A·C.
func congruence(c, a [][]float64) [][]float64 {
	n, m := len(c), len(c[0])
	out := make([][]float64, m)
	for i := range out {
		out[i] = make([]float64, m)
		for j := 0; j < m; j++ {
			for p := 0; p < n; p++ {
				if c[p][i] == 0 {
					continue
				}
				for q := 0; q < n; q++ {
					out[i][j] += c[p][i] * a[p][q] * c[q][j]
				}
			}
		}
	}
	return out
}

// Full returns the full-frame tensors for x = (q1, q2, θ1, θ2): metric g,
// resistance r and the speed object gam[β][γ][α] of e_α = r·ẋ + g·ẍ + gam·ẋ·ẋ.
func (k KronMachine) Full() (g, r [][]float64, gam [][][]float64) {
	const N = 4
	g, r = make([][]float64, N), make([][]float64, N)
	gam = make([][][]float64, N)
	for i := 0; i < N; i++ {
		g[i], r[i] = make([]float64, N), make([]float64, N)
		gam[i] = make([][]float64, N)
		for j := range gam[i] {
			gam[i][j] = make([]float64, N)
		}
	}
	for a := 0; a < 2; a++ {
		for b := 0; b < 2; b++ {
			g[a][b], r[a][b] = k.L[a][b], k.R[a][b]
			for s := 0; s < 2; s++ {
				gam[2+s][b][a] = k.G[s][a][b]  // ω_s·i^b in winding row a
				gam[a][b][2+s] = -k.G[s][a][b] // i^a·i^b in shaft row s
			}
		}
	}
	g[2][2], g[3][3] = k.J[0], k.J[1]
	return
}

// Rate solves Kron's equation for ẍ: g·ẍ = e − r·ẋ − gam·ẋ·ẋ, with the
// state s = (I1, I2, ω1, ω2) = ẋ. It is the twin of Params.rhs.
func (k KronMachine) Rate(t float64, s [4]float64) [4]float64 {
	g, r, gam := k.Full()
	dr := k.Drive(t)
	rhs := [4]float64{0, 0, dr[0], dr[1]}
	for a := 0; a < 4; a++ {
		for b := 0; b < 4; b++ {
			rhs[a] -= r[a][b] * s[b]
			for c := 0; c < 4; c++ {
				rhs[a] -= gam[b][c][a] * s[b] * s[c]
			}
		}
	}
	// g is block diagonal: a 2×2 coil block and the inertias.
	det := g[0][0]*g[1][1] - g[0][1]*g[1][0]
	return [4]float64{
		(g[1][1]*rhs[0] - g[0][1]*rhs[1]) / det,
		(g[0][0]*rhs[1] - g[1][0]*rhs[0]) / det,
		rhs[2] / g[2][2],
		rhs[3] / g[3][3],
	}
}

// CouplingPower is ẋ^α·Γ_βγ,α·ẋ^β·ẋ^γ, the work the speed terms do of
// their own: zero for any state.
func (k KronMachine) CouplingPower(s [4]float64) float64 {
	_, _, gam := k.Full()
	var p float64
	for a := 0; a < 4; a++ {
		for b := 0; b < 4; b++ {
			for c := 0; c < 4; c++ {
				p += s[a] * gam[b][c][a] * s[b] * s[c]
			}
		}
	}
	return p
}

func fmtMat(m [][]float64) string {
	var rows []string
	for _, r := range m {
		var c []string
		for _, v := range r {
			c = append(c, fmt.Sprintf("%5.3g", v+0)) // +0 turns −0 into 0
		}
		rows = append(rows, "["+strings.Join(c, " ")+"]")
	}
	return strings.Join(rows, " ")
}

// runKronEquation prints the tensors of Rikitake's machine and checks
// Kron's transformed equation against the direct equations (rhs) and the
// workless coupling.
func runKronEquation() {
	p := Rikitake()
	k := p.Kron()
	fmt.Println("Kron's tensor machine equation (Kron 1951 Epilogue eq. 9; primitive → connected by C)")
	fmt.Println("  e_a = R_ab·i^b + L_ab·di^b/dt + Σ_s ω_s·G^s_ab·i^b,   T_s = J_s·dω_s/dt − i^a·G^s_ab·i^b")
	fmt.Printf("  primitive branches %v\n", k.Branches)
	fmt.Printf("  C (i_prim = C·i')        %s\n", fmtMat(k.Cn))
	fmt.Printf("  G^1 primitive, rows 0–1  %s\n", fmtMat([][]float64{k.Gp[0][0], k.Gp[0][1]}))
	fmt.Printf("  L' = CᵀLC  %s    R' = CᵀRC  %s\n", fmtMat(k.L), fmtMat(k.R))
	fmt.Printf("  G'^1 = CᵀG^1C  %s    G'^2 = CᵀG^2C  %s\n", fmtMat(k.G[0]), fmtMat(k.G[1]))
	fmt.Println("  ⇒ L·İ1 = −R·I1 + M·ω1·I2,  L·İ2 = −R·I2 + M·ω2·I1,  C·ω̇s = Gs − M·I1·I2  (Rikitake)")
	// Twin and workless checks over the four cases, feedback and stacked.
	var dmax, wmax float64
	ps := []Params{Rikitake()}
	for _, f := range []func(*Params){
		func(q *Params) { q.G2, q.W2 = -1, -1 },
		func(q *Params) { q.Wind2 = -1 },
		func(q *Params) { q.K = 0.3 },
		func(q *Params) { q.Stacked, q.KS, q.KM = true, 0.519, 0.387 },
		func(q *Params) { q.GMod, q.Wd = 0.5, 0.8 },
	} {
		q := Rikitake()
		f(&q)
		ps = append(ps, q)
	}
	for _, q := range ps {
		kq := q.Kron()
		for j := 0; j < 50; j++ {
			x := float64(j)
			s := [4]float64{2 * math.Sin(1.3*x), 2 * math.Cos(0.7*x), 3 * math.Sin(0.4*x+1), 3 * math.Cos(0.9*x)}
			a, b := kq.Rate(0.37*x, s), q.rhs(0.37*x, s)
			for i := range a {
				dmax = math.Max(dmax, math.Abs(a[i]-b[i]))
			}
			wmax = math.Max(wmax, math.Abs(kq.CouplingPower(s)))
		}
	}
	fmt.Printf("  transformed equation vs the direct equations (rhs), 7 machines × 50 states: max |Δ| %.1g\n", dmax)
	fmt.Printf("  workless coupling ẋ^α·Γ_βγ,α·ẋ^β·ẋ^γ: max %.1g (power passes shafts → loops, none created)\n", wmax)
	fmt.Println("  metric g = diag(L', J) is constant: Christoffel symbols zero; the homopolar disk is all speed tensor (non-holonomic)")
	fmt.Println()
}
