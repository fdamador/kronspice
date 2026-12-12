// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

// Q6: the time-dependent Schrödinger equation on Kron's network.
//
// Kron's 1945 network (Phys. Rev. 67, 39) represents the stationary
// equation on a line of cells: series inductors for the kinetic term,
// shunt elements for the potential and the energy. In the time domain the
// wave function splits into ψ = u + iw and
//
//	ħ du/dt = H w,   ħ dw/dt = −H u,
//
// with H the same three-point network operator (−t to each neighbour,
// 2t + V on the diagonal, t = ħ²/2m·Δx², hard walls = Kron's short circuit
// at a point of zero voltage). As a circuit: two lines of capacitors C
// (u and w as node voltages) joined by voltage-controlled current sources
// of transconductance C·H_jk/ħ, an antisymmetric (gyrator) coupling that
// does no net work. The capacitors' stored energy ½C(u² + w²) is then
// ½C|ψ|², so probability is what the ledger conserves, and kronspice's
// trapezoidal rule on this circuit is Crank–Nicolson (Crank & Nicolson,
// Proc. Camb. Phil. Soc. 43, 50, 1947), unitary for Hermitian H.

import (
	"errors"
	"fmt"
	"math"
	"math/cmplx"
	"strconv"

	"github.com/fdamador/kronspice/circuit"
)

// ErrBadGrid reports an unusable lattice or state.
var ErrBadGrid = errors.New("quantum: bad Schrödinger lattice")

// Lattice is the 1-D three-point discretization of H = −(ħ²/2m)∂² + V(x)
// on x_j = X0 + j·Dx, j = 0 … N−1, with ψ = 0 beyond both ends.
type Lattice struct {
	N         int
	X0, Dx    float64 // [m]
	Mass      float64 // [kg]
	Potential []float64
}

func (l Lattice) check() error {
	if l.N < 3 || !(l.Dx > 0) || !(l.Mass > 0) || (l.Potential != nil && len(l.Potential) != l.N) {
		return fmt.Errorf("%w: N %d, Δx %g, m %g", ErrBadGrid, l.N, l.Dx, l.Mass)
	}
	return nil
}

// Hop is t = ħ²/(2mΔx²) [J], the coupling between neighbouring cells.
func (l Lattice) Hop() float64 { return HBar * HBar / (2 * l.Mass * l.Dx * l.Dx) }

// X is the position of cell j.
func (l Lattice) X(j int) float64 { return l.X0 + float64(j)*l.Dx }

func (l Lattice) diag(j int) float64 {
	d := 2 * l.Hop()
	if l.Potential != nil {
		d += l.Potential[j]
	}
	return d
}

// Apply returns Hψ.
func (l Lattice) Apply(psi []complex128) []complex128 {
	out := make([]complex128, l.N)
	t := complex(l.Hop(), 0)
	for j := range psi {
		out[j] = complex(l.diag(j), 0) * psi[j]
		if j > 0 {
			out[j] -= t * psi[j-1]
		}
		if j+1 < l.N {
			out[j] -= t * psi[j+1]
		}
	}
	return out
}

// Gaussian is the normalized packet (2πσ²)^(−¼)·e^(−(x−x0)²/4σ² + ik0x)
// sampled on the lattice, renormalized so Σ|ψ_j|²Δx = 1.
func (l Lattice) Gaussian(x0, sigma, k0 float64) []complex128 {
	psi := make([]complex128, l.N)
	for j := range psi {
		d := l.X(j) - x0
		psi[j] = cmplx.Exp(complex(-d*d/(4*sigma*sigma), k0*l.X(j)))
	}
	l.normalize(psi)
	return psi
}

func (l Lattice) normalize(psi []complex128) {
	n := math.Sqrt(l.Norm(psi))
	for j := range psi {
		psi[j] /= complex(n, 0)
	}
}

// Norm is Σ|ψ_j|²Δx.
func (l Lattice) Norm(psi []complex128) float64 {
	s := 0.0
	for _, p := range psi {
		s += real(p)*real(p) + imag(p)*imag(p)
	}
	return s * l.Dx
}

// Moments returns ⟨x⟩ and the spread √(⟨x²⟩ − ⟨x⟩²).
func (l Lattice) Moments(psi []complex128) (mean, spread float64) {
	s0, s1, s2 := 0.0, 0.0, 0.0
	for j, p := range psi {
		w := real(p)*real(p) + imag(p)*imag(p)
		x := l.X(j)
		s0 += w
		s1 += w * x
		s2 += w * x * x
	}
	mean = s1 / s0
	return mean, math.Sqrt(s2/s0 - mean*mean)
}

// Energy is ⟨ψ|H|ψ⟩Δx (for a normalized ψ).
func (l Lattice) Energy(psi []complex128) float64 {
	h := l.Apply(psi)
	var s complex128
	for j := range psi {
		s += cmplx.Conj(psi[j]) * h[j]
	}
	return real(s) * l.Dx
}

// CrankNicolson advances ψ by `steps` steps of dt:
// (1 + iHdt/2ħ)ψ' = (1 − iHdt/2ħ)ψ, solved by the Thomas algorithm.
// Unitary: the norm is kept to round-off whatever dt.
func (l Lattice) CrankNicolson(psi []complex128, dt float64, steps int) ([]complex128, error) {
	if err := l.check(); err != nil {
		return nil, err
	}
	if len(psi) != l.N || !(dt > 0) || steps < 0 {
		return nil, fmt.Errorf("%w: state length %d, dt %g", ErrBadGrid, len(psi), dt)
	}
	a := complex(0, dt/(2*HBar))
	t := complex(l.Hop(), 0)
	cur := append([]complex128(nil), psi...)
	off := -a * t // off-diagonal of (1 + aH): −a·t
	cp := make([]complex128, l.N)
	dp := make([]complex128, l.N)
	for s := 0; s < steps; s++ {
		hp := l.Apply(cur)
		for j := range hp {
			hp[j] = cur[j] - a*hp[j]
		}
		// Thomas on (1 + aH) x = hp.
		for j := 0; j < l.N; j++ {
			b := 1 + a*complex(l.diag(j), 0)
			if j == 0 {
				cp[j] = off / b
				dp[j] = hp[j] / b
				continue
			}
			den := b - off*cp[j-1]
			cp[j] = off / den
			dp[j] = (hp[j] - off*dp[j-1]) / den
		}
		cur[l.N-1] = dp[l.N-1]
		for j := l.N - 2; j >= 0; j-- {
			cur[j] = dp[j] - cp[j]*cur[j+1]
		}
	}
	return cur, nil
}

// Network builds the lattice as a kronspice circuit: nodes u0…, w0… with a
// capacitor C [F] to ground on each, initial voltages u = Re ψ_j·√Δx·scale,
// w = Im ψ_j·√Δx·scale [V], and the gyrator coupling as VCCS elements of
// transconductance C·H_jk/ħ. Run it with analysis.Tran (UIC); State reads
// ψ back from the node voltages.
func (l Lattice) Network(psi []complex128, C, scale float64) (*circuit.Circuit, error) {
	if err := l.check(); err != nil {
		return nil, err
	}
	if len(psi) != l.N || !(C > 0) || !(scale > 0) {
		return nil, fmt.Errorf("%w: state length, C or scale", ErrBadGrid)
	}
	b := circuit.NewBuilder("kron schrodinger lattice")
	sq := math.Sqrt(l.Dx) * scale
	u := func(j int) string { return "u" + strconv.Itoa(j) }
	w := func(j int) string { return "w" + strconv.Itoa(j) }
	for j := 0; j < l.N; j++ {
		b.CapacitorIC("CU"+strconv.Itoa(j), u(j), "0", C, real(psi[j])*sq)
		b.CapacitorIC("CW"+strconv.Itoa(j), w(j), "0", C, imag(psi[j])*sq)
	}
	g := func(h float64) float64 { return C * h / HBar }
	for j := 0; j < l.N; j++ {
		for k := j - 1; k <= j+1; k++ {
			if k < 0 || k >= l.N {
				continue
			}
			h := -l.Hop()
			if k == j {
				h = l.diag(j)
			}
			id := strconv.Itoa(j) + "_" + strconv.Itoa(k)
			// C du_j/dt = (C/ħ)H_jk w_k: current into u_j from ground.
			b.VCCS("GU"+id, "0", u(j), w(k), "0", g(h))
			// C dw_j/dt = −(C/ħ)H_jk u_k.
			b.VCCS("GW"+id, "0", w(j), u(k), "0", -g(h))
		}
	}
	return b.BuildTransient()
}

// State reads ψ from node voltages (the inverse of Network's scaling).
func (l Lattice) State(voltage func(node string) float64, scale float64) []complex128 {
	sq := math.Sqrt(l.Dx) * scale
	psi := make([]complex128, l.N)
	for j := range psi {
		psi[j] = complex(voltage("u"+strconv.Itoa(j))/sq, voltage("w"+strconv.Itoa(j))/sq)
	}
	return psi
}
