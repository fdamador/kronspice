// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package optics

// Photon sources as circuit parts. Each returns a ket on the given space
// and the probability its truncation leaves out (0 for exact states); the
// ket is the truncated, unnormalized one, so its norm is 1 − Lost and the
// missing probability stays visible instead of being spread over the rest.

import (
	"fmt"
	"math"
	"math/cmplx"
)

// Source is a prepared state with its truncation loss.
type Source struct {
	Ket  []complex128
	Lost float64 // probability outside the space
}

// Fock returns the number state with the given occupations (exact).
func Fock(s *Space, occ ...int) (*Source, error) {
	k, err := s.Basis(occ...)
	if err != nil {
		return nil, err
	}
	return &Source{Ket: k}, nil
}

// Coherent returns the coherent state |α⟩ in mode k, the others in vacuum
// (a laser; Glauber, Phys. Rev. 131, 2766, 1963): c_n = e^(−|α|²/2) αⁿ/√n!.
func Coherent(s *Space, k int, alpha complex128) (*Source, error) {
	if k < 0 || k >= len(s.Dims) {
		return nil, ErrMode
	}
	psi := make([]complex128, s.Dim())
	occ := make([]int, len(s.Dims))
	c := complex(math.Exp(-0.5*sq(cmplx.Abs(alpha))), 0)
	kept := 0.0
	for n := 0; ; n++ {
		occ[k] = n
		i, ok := s.Index(occ)
		if !ok {
			break
		}
		psi[i] = c
		kept += sq(cmplx.Abs(c))
		c *= alpha / complex(math.Sqrt(float64(n+1)), 0)
	}
	return &Source{Ket: psi, Lost: math.Max(0, 1-kept)}, nil
}

// TwoModeSqueezed returns the two-mode squeezed vacuum of modes a and b,
// the state of one spontaneous parametric down-conversion beam pair
// (Gerry & Knight 2005, §7.7): S(r)|0,0⟩ = Σ_n (tanh r)ⁿ / cosh r |n, n⟩.
// Mean pair number sinh²r; the pairs are photon-number entangled.
func TwoModeSqueezed(s *Space, a, b int, r float64) (*Source, error) {
	if a < 0 || b < 0 || a >= len(s.Dims) || b >= len(s.Dims) || a == b {
		return nil, ErrMode
	}
	if r < 0 || math.IsNaN(r) || math.IsInf(r, 0) {
		return nil, fmt.Errorf("%w: squeezing %g", ErrParam, r)
	}
	psi := make([]complex128, s.Dim())
	occ := make([]int, len(s.Dims))
	t := math.Tanh(r)
	c := 1 / math.Cosh(r)
	kept := 0.0
	for n := 0; ; n++ {
		occ[a], occ[b] = n, n
		i, ok := s.Index(occ)
		if !ok {
			break
		}
		psi[i] = complex(c, 0)
		kept += c * c
		c *= t
	}
	return &Source{Ket: psi, Lost: math.Max(0, 1-kept)}, nil
}

// PolarizationPair returns the type-II SPDC state of two beams A and B,
// each with an H and a V mode (Kwiat et al., PRL 75, 4337, 1995):
//
//	exp(r(a_H†b_V† − a_V†b_H†) − h.c.)|0⟩ = Σ_{n,m} (tanh r)^(n+m)(−1)^m / cosh²r |n_AH, m_AV, m_BH, n_BV⟩,
//
// whose one-pair part is the Bell state |Ψ⁻⟩ = (|H,V⟩ − |V,H⟩)/√2 and
// whose higher terms are the multi-pair emissions that limit a Bell test
// at high pump power.
func PolarizationPair(s *Space, aH, aV, bH, bV int, r float64) (*Source, error) {
	m := len(s.Dims)
	for _, k := range []int{aH, aV, bH, bV} {
		if k < 0 || k >= m {
			return nil, ErrMode
		}
	}
	if aH == aV || aH == bH || aH == bV || aV == bH || aV == bV || bH == bV {
		return nil, fmt.Errorf("%w: modes must differ", ErrParam)
	}
	if r < 0 || math.IsNaN(r) || math.IsInf(r, 0) {
		return nil, fmt.Errorf("%w: squeezing %g", ErrParam, r)
	}
	psi := make([]complex128, s.Dim())
	occ := make([]int, m)
	t := math.Tanh(r)
	c0 := 1 / (math.Cosh(r) * math.Cosh(r))
	kept := 0.0
	for n := 0; n < 64; n++ {
		for k := 0; k < 64; k++ {
			occ[aH], occ[bV], occ[aV], occ[bH] = n, n, k, k
			i, ok := s.Index(occ)
			if !ok {
				continue
			}
			c := c0 * math.Pow(t, float64(n+k))
			if k%2 == 1 {
				c = -c
			}
			psi[i] = complex(c, 0)
			kept += c * c
		}
	}
	return &Source{Ket: psi, Lost: math.Max(0, 1-kept)}, nil
}

// Heralded returns the state of mode `signal` after a photon counter on
// `idler` registers exactly one photon, from a two-mode squeezed source
// (Hong & Mandel, PRL 56, 58, 1986): ideally a single photon. It returns
// the conditional state (normalized) and the herald probability.
func Heralded(s *Space, src *Source, idler int, eta float64) (*Op, float64, error) {
	rho := Pure(src.Ket)
	M, err := CountPOVM(s, idler, 1, eta)
	if err != nil {
		return nil, 0, err
	}
	// ρ' = Σ_k K_k ρ K_k† with K diagonal: since the POVM is diagonal in
	// the Fock basis, ρ'_ij = √(M_i M_j) ρ_ij is the Lüders update.
	n := rho.N
	out := NewOp(n)
	p := 0.0
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			out.A[i*n+j] = complex(math.Sqrt(M[i]*M[j]), 0) * rho.A[i*n+j]
		}
		p += real(out.A[i*n+i])
	}
	if p <= 0 {
		return nil, 0, fmt.Errorf("%w: herald never fires", ErrParam)
	}
	return out.Scale(complex(1/p, 0)), p, nil
}

func sq(x float64) float64 { return x * x }
