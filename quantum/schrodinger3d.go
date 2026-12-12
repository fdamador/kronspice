// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

// Q6 in two and three dimensions.
//
// Kron's field network of 1944–45 is a grid of cells; for the Schrödinger
// equation each cell is a node joined to its neighbours along every axis by
// the kinetic coupling −t_k = −ħ²/(2mΔx_k²), with 2Σt_k + V on the node
// (Kron, Phys. Rev. 67, 39, 1945, extended from his radial ladder to the
// full grid as in his J. Appl. Phys. 16, 172, 1945 field networks). Walls
// are short circuits, ψ = 0.
//
// A full Crank–Nicolson step in 2-D or 3-D needs a sparse solve; the split
// form used here keeps every factor unitary and costs only tridiagonal
// solves (Strang, SIAM J. Numer. Anal. 5, 506, 1968):
//
//	U(dt) ≈ e^(−iVdt/2ħ) · CN_x · CN_y · CN_z · e^(−iVdt/2ħ),
//
// CN_k the Crank–Nicolson (Cayley) step of the kinetic operator along axis
// k, solved line by line. The kinetic factors commute with each other, so
// the step is second order and conserves the norm to round-off. The full,
// unsplit Crank–Nicolson is what kronspice's trapezoidal rule does on the
// circuit form (Grid.Network), the twin of the split solver.

import (
	"fmt"
	"math"
	"math/cmplx"
	"strconv"

	"github.com/fdamador/kronspice/circuit"
)

// Grid is the 1-, 2- or 3-D network of cells (N[k] = 1 on an unused axis).
// Cell (i, j, l) is at X0 + (i·Dx[0], j·Dx[1], l·Dx[2]); its index is
// (i·N[1] + j)·N[2] + l.
type Grid struct {
	N         [3]int
	X0, Dx    [3]float64
	Mass      float64
	Potential []float64 // per cell [J]; nil = 0
}

func (g Grid) size() int { return g.N[0] * g.N[1] * g.N[2] }

func (g Grid) check() error {
	if !(g.Mass > 0) || g.N[0] < 1 || g.N[1] < 1 || g.N[2] < 1 {
		return fmt.Errorf("%w: N %v, m %g", ErrBadGrid, g.N, g.Mass)
	}
	active := 0
	for k := 0; k < 3; k++ {
		if g.N[k] > 1 {
			active++
			if g.N[k] < 3 || !(g.Dx[k] > 0) {
				return fmt.Errorf("%w: axis %d: N %d, Δx %g", ErrBadGrid, k, g.N[k], g.Dx[k])
			}
		}
	}
	if active == 0 || (g.Potential != nil && len(g.Potential) != g.size()) {
		return fmt.Errorf("%w: no axis, or potential of %d cells for %d", ErrBadGrid, len(g.Potential), g.size())
	}
	if g.size() > 50_000_000 {
		return fmt.Errorf("%w: %d cells", ErrBadGrid, g.size())
	}
	return nil
}

// Hop is t_k = ħ²/(2mΔx_k²) along axis k (0 on an unused axis).
func (g Grid) Hop(k int) float64 {
	if g.N[k] < 2 {
		return 0
	}
	return HBar * HBar / (2 * g.Mass * g.Dx[k] * g.Dx[k])
}

func (g Grid) stride(k int) int {
	switch k {
	case 0:
		return g.N[1] * g.N[2]
	case 1:
		return g.N[2]
	}
	return 1
}

// Cell returns the (i, j, l) of index n.
func (g Grid) Cell(n int) [3]int {
	return [3]int{n / (g.N[1] * g.N[2]), (n / g.N[2]) % g.N[1], n % g.N[2]}
}

// X is the position of cell n.
func (g Grid) X(n int) [3]float64 {
	c := g.Cell(n)
	var x [3]float64
	for k := 0; k < 3; k++ {
		x[k] = g.X0[k] + float64(c[k])*g.Dx[k]
	}
	return x
}

func (g Grid) dv() float64 {
	v := 1.0
	for k := 0; k < 3; k++ {
		if g.N[k] > 1 {
			v *= g.Dx[k]
		}
	}
	return v
}

func (g Grid) pot(n int) float64 {
	if g.Potential == nil {
		return 0
	}
	return g.Potential[n]
}

// Apply returns Hψ on the grid.
func (g Grid) Apply(psi []complex128) []complex128 {
	out := make([]complex128, len(psi))
	diag := 0.0
	for k := 0; k < 3; k++ {
		diag += 2 * g.Hop(k)
	}
	for n := range psi {
		out[n] = complex(diag+g.pot(n), 0) * psi[n]
	}
	for k := 0; k < 3; k++ {
		if g.N[k] < 2 {
			continue
		}
		t, s := complex(g.Hop(k), 0), g.stride(k)
		for n := range psi {
			i := g.Cell(n)[k]
			if i > 0 {
				out[n] -= t * psi[n-s]
			}
			if i+1 < g.N[k] {
				out[n] -= t * psi[n+s]
			}
		}
	}
	return out
}

// Gaussian is the normalized product packet with centre x0, widths sigma
// and wave vector k0 on the active axes.
func (g Grid) Gaussian(x0, sigma, k0 [3]float64) []complex128 {
	psi := make([]complex128, g.size())
	for n := range psi {
		x := g.X(n)
		var re, im float64
		for k := 0; k < 3; k++ {
			if g.N[k] < 2 {
				continue
			}
			d := x[k] - x0[k]
			re -= d * d / (4 * sigma[k] * sigma[k])
			im += k0[k] * x[k]
		}
		psi[n] = cmplx.Exp(complex(re, im))
	}
	s := math.Sqrt(g.Norm(psi))
	for n := range psi {
		psi[n] /= complex(s, 0)
	}
	return psi
}

// Norm is Σ|ψ|²ΔV.
func (g Grid) Norm(psi []complex128) float64 {
	s := 0.0
	for _, p := range psi {
		s += real(p)*real(p) + imag(p)*imag(p)
	}
	return s * g.dv()
}

// Moments returns ⟨x_k⟩ and the spreads along each axis.
func (g Grid) Moments(psi []complex128) (mean, spread [3]float64) {
	var s0 float64
	var s1, s2 [3]float64
	for n, p := range psi {
		w := real(p)*real(p) + imag(p)*imag(p)
		x := g.X(n)
		s0 += w
		for k := 0; k < 3; k++ {
			s1[k] += w * x[k]
			s2[k] += w * x[k] * x[k]
		}
	}
	for k := 0; k < 3; k++ {
		mean[k] = s1[k] / s0
		spread[k] = math.Sqrt(math.Max(0, s2[k]/s0-mean[k]*mean[k]))
	}
	return mean, spread
}

// Energy is ⟨ψ|H|ψ⟩ΔV.
func (g Grid) Energy(psi []complex128) float64 {
	h := g.Apply(psi)
	var s complex128
	for n := range psi {
		s += cmplx.Conj(psi[n]) * h[n]
	}
	return real(s) * g.dv()
}

// AngularMomentum is ⟨L_z⟩ = −iħ⟨x∂_y − y∂_x⟩ with centred differences.
func (g Grid) AngularMomentum(psi []complex128) float64 {
	if g.N[0] < 3 || g.N[1] < 3 {
		return 0
	}
	var s complex128
	sx, sy := g.stride(0), g.stride(1)
	for n, p := range psi {
		c := g.Cell(n)
		x := g.X(n)
		var dy, dxv complex128
		if c[1] > 0 && c[1]+1 < g.N[1] {
			dy = (psi[n+sy] - psi[n-sy]) / complex(2*g.Dx[1], 0)
		}
		if c[0] > 0 && c[0]+1 < g.N[0] {
			dxv = (psi[n+sx] - psi[n-sx]) / complex(2*g.Dx[0], 0)
		}
		s += cmplx.Conj(p) * (complex(x[0], 0)*dy - complex(x[1], 0)*dxv)
	}
	return real(complex(0, -HBar)*s) * g.dv()
}

// Split advances ψ by `steps` Strang steps of dt (unitary, second order).
func (g Grid) Split(psi []complex128, dt float64, steps int) ([]complex128, error) {
	if err := g.check(); err != nil {
		return nil, err
	}
	if len(psi) != g.size() || !(dt > 0) || steps < 0 {
		return nil, fmt.Errorf("%w: state length %d, dt %g", ErrBadGrid, len(psi), dt)
	}
	cur := append([]complex128(nil), psi...)
	half := make([]complex128, len(cur))
	for n := range half {
		half[n] = cmplx.Exp(complex(0, -g.pot(n)*dt/(2*HBar)))
	}
	maxN := 0
	for k := 0; k < 3; k++ {
		maxN = max(maxN, g.N[k])
	}
	line := make([]complex128, maxN)
	rhs := make([]complex128, maxN)
	cp := make([]complex128, maxN)
	dp := make([]complex128, maxN)
	a := complex(0, dt/(2*HBar))
	for s := 0; s < steps; s++ {
		for n := range cur {
			cur[n] *= half[n]
		}
		for k := 0; k < 3; k++ {
			L := g.N[k]
			if L < 2 {
				continue
			}
			t := complex(g.Hop(k), 0)
			st := g.stride(k)
			off := -a * t
			b := 1 + a*2*t
			for n0 := range cur {
				if g.Cell(n0)[k] != 0 {
					continue
				}
				for i := 0; i < L; i++ {
					line[i] = cur[n0+i*st]
				}
				// rhs = (1 − aT)ψ, T = tridiag(−t, 2t, −t) along the line.
				for i := 0; i < L; i++ {
					v := 2 * t * line[i]
					if i > 0 {
						v -= t * line[i-1]
					}
					if i+1 < L {
						v -= t * line[i+1]
					}
					rhs[i] = line[i] - a*v
				}
				for i := 0; i < L; i++ {
					if i == 0 {
						cp[0], dp[0] = off/b, rhs[0]/b
						continue
					}
					den := b - off*cp[i-1]
					cp[i] = off / den
					dp[i] = (rhs[i] - off*dp[i-1]) / den
				}
				cur[n0+(L-1)*st] = dp[L-1]
				for i := L - 2; i >= 0; i-- {
					cur[n0+i*st] = dp[i] - cp[i]*cur[n0+(i+1)*st]
				}
			}
		}
		for n := range cur {
			cur[n] *= half[n]
		}
	}
	return cur, nil
}

// Network builds the grid as a kronspice circuit, as Lattice.Network does
// for one axis: capacitors C for Re ψ and Im ψ on every cell and gyrator
// VCCS of transconductance C·H_nm/ħ to the cell itself and to each
// neighbour. .TRAN's trapezoidal rule on it is the full Crank–Nicolson.
func (g Grid) Network(psi []complex128, C, scale float64) (*circuit.Circuit, error) {
	if err := g.check(); err != nil {
		return nil, err
	}
	if len(psi) != g.size() || !(C > 0) || !(scale > 0) {
		return nil, fmt.Errorf("%w: state length, C or scale", ErrBadGrid)
	}
	b := circuit.NewBuilder("kron schrodinger grid")
	sq := math.Sqrt(g.dv()) * scale
	u := func(n int) string { return "u" + strconv.Itoa(n) }
	w := func(n int) string { return "w" + strconv.Itoa(n) }
	for n := range psi {
		b.CapacitorIC("CU"+strconv.Itoa(n), u(n), "0", C, real(psi[n])*sq)
		b.CapacitorIC("CW"+strconv.Itoa(n), w(n), "0", C, imag(psi[n])*sq)
	}
	couple := func(n, m int, h float64) {
		id := strconv.Itoa(n) + "_" + strconv.Itoa(m)
		b.VCCS("GU"+id, "0", u(n), w(m), "0", C*h/HBar)
		b.VCCS("GW"+id, "0", w(n), u(m), "0", -C*h/HBar)
	}
	diag := 0.0
	for k := 0; k < 3; k++ {
		diag += 2 * g.Hop(k)
	}
	for n := range psi {
		couple(n, n, diag+g.pot(n))
		c := g.Cell(n)
		for k := 0; k < 3; k++ {
			if g.N[k] < 2 {
				continue
			}
			if c[k] > 0 {
				couple(n, n-g.stride(k), -g.Hop(k))
			}
			if c[k]+1 < g.N[k] {
				couple(n, n+g.stride(k), -g.Hop(k))
			}
		}
	}
	return b.BuildTransient()
}

// State reads ψ back from the network's node voltages.
func (g Grid) State(voltage func(node string) float64, scale float64) []complex128 {
	sq := math.Sqrt(g.dv()) * scale
	psi := make([]complex128, g.size())
	for n := range psi {
		psi[n] = complex(voltage("u"+strconv.Itoa(n))/sq, voltage("w"+strconv.Itoa(n))/sq)
	}
	return psi
}
