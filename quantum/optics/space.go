// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package optics

import (
	"fmt"
	"math"
)

// Space is a truncated Fock space of several modes: mode k holds 0 …
// Dims[k]−1 quanta, and, when Cap ≥ 0, the total number of quanta is at
// most Cap. A mode of dimension 2 is a qubit or two-level atom (its
// Destroy is σ₋). A space with every Dims[k] > Cap is closed under any
// number-conserving operation (linear optics, the rotating-wave
// Jaynes–Cummings coupling), so truncating by Cap is then exact for them.
type Space struct {
	Dims  []int
	Cap   int // −1: no cap (full tensor product)
	basis [][]int
	index map[int]int
	radix []int
}

// NewSpace builds the space; cap < 0 gives the full tensor product.
// The dimension is limited to 4096.
func NewSpace(dims []int, cap int) (*Space, error) {
	if len(dims) == 0 {
		return nil, fmt.Errorf("%w: no modes", ErrSpace)
	}
	total := 1
	for _, d := range dims {
		if d < 1 {
			return nil, fmt.Errorf("%w: mode dimension %d", ErrSpace, d)
		}
		total *= d
		if total > 1<<24 {
			return nil, fmt.Errorf("%w: product space too large", ErrSpace)
		}
	}
	s := &Space{Dims: append([]int(nil), dims...), Cap: cap, index: map[int]int{}}
	s.radix = make([]int, len(dims))
	r := 1
	for k := len(dims) - 1; k >= 0; k-- {
		s.radix[k] = r
		r *= dims[k]
	}
	occ := make([]int, len(dims))
	for code := 0; code < total; code++ {
		c, sum := code, 0
		for k := 0; k < len(dims); k++ {
			occ[k] = c / s.radix[k]
			c %= s.radix[k]
			sum += occ[k]
		}
		if cap >= 0 && sum > cap {
			continue
		}
		s.index[code] = len(s.basis)
		s.basis = append(s.basis, append([]int(nil), occ...))
		if len(s.basis) > 4096 {
			return nil, fmt.Errorf("%w: dimension above 4096", ErrSpace)
		}
	}
	return s, nil
}

// Modes returns a capped space of m modes each able to hold all nmax
// photons: the natural space for linear optics with at most nmax photons.
func Modes(m, nmax int) (*Space, error) {
	if m < 1 || nmax < 0 {
		return nil, fmt.Errorf("%w: %d modes, %d photons", ErrSpace, m, nmax)
	}
	d := make([]int, m)
	for i := range d {
		d[i] = nmax + 1
	}
	return NewSpace(d, nmax)
}

// Dim returns the number of basis states.
func (s *Space) Dim() int { return len(s.basis) }

// Occupation returns basis state i's occupation numbers (a copy).
func (s *Space) Occupation(i int) []int { return append([]int(nil), s.basis[i]...) }

// Index returns the basis index of an occupation pattern.
func (s *Space) Index(occ []int) (int, bool) {
	if len(occ) != len(s.Dims) {
		return 0, false
	}
	code := 0
	for k, n := range occ {
		if n < 0 || n >= s.Dims[k] {
			return 0, false
		}
		code += n * s.radix[k]
	}
	i, ok := s.index[code]
	return i, ok
}

// Basis returns the ket of one occupation pattern.
func (s *Space) Basis(occ ...int) ([]complex128, error) {
	i, ok := s.Index(occ)
	if !ok {
		return nil, fmt.Errorf("%w: occupation %v not in space", ErrSpace, occ)
	}
	psi := make([]complex128, s.Dim())
	psi[i] = 1
	return psi, nil
}

// Destroy returns the annihilation operator of mode k (σ₋ for a qubit).
func (s *Space) Destroy(k int) (*Op, error) {
	if k < 0 || k >= len(s.Dims) {
		return nil, ErrMode
	}
	o := NewOp(s.Dim())
	occ := make([]int, len(s.Dims))
	for j, b := range s.basis {
		if b[k] == 0 {
			continue
		}
		copy(occ, b)
		occ[k]--
		if i, ok := s.Index(occ); ok {
			o.Set(i, j, complex(math.Sqrt(float64(b[k])), 0))
		}
	}
	return o, nil
}

// Number returns n_k = a_k†a_k (exact, also on the truncation edge).
func (s *Space) Number(k int) (*Op, error) {
	if k < 0 || k >= len(s.Dims) {
		return nil, ErrMode
	}
	o := NewOp(s.Dim())
	for i, b := range s.basis {
		o.Set(i, i, complex(float64(b[k]), 0))
	}
	return o, nil
}

// Total returns the total-number operator Σ_k n_k.
func (s *Space) Total() *Op {
	o := NewOp(s.Dim())
	for i, b := range s.basis {
		n := 0
		for _, x := range b {
			n += x
		}
		o.Set(i, i, complex(float64(n), 0))
	}
	return o
}

// MustOps returns a_k for every mode (convenience for small builds).
func (s *Space) ops() []*Op {
	out := make([]*Op, len(s.Dims))
	for k := range s.Dims {
		out[k], _ = s.Destroy(k)
	}
	return out
}

// Marginal returns the photon-number distribution of mode k.
func (s *Space) Marginal(pop []float64, k int) ([]float64, error) {
	if k < 0 || k >= len(s.Dims) || len(pop) != s.Dim() {
		return nil, ErrDim
	}
	p := make([]float64, s.Dims[k])
	for i, b := range s.basis {
		p[b[k]] += pop[i]
	}
	return p, nil
}
