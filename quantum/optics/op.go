// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package optics

import (
	"errors"
	"fmt"
	"math"
	"math/cmplx"
)

// Errors returned by the package. No function panics on bad input.
var (
	ErrDim        = errors.New("optics: dimension mismatch")
	ErrMode       = errors.New("optics: mode index out of range")
	ErrSpace      = errors.New("optics: invalid space")
	ErrNotClosed  = errors.New("optics: space is not closed under the network (each mode needs room for every photon)")
	ErrTruncation = errors.New("optics: state truncated beyond tolerance")
	ErrParam      = errors.New("optics: invalid parameter")
	ErrSingular   = errors.New("optics: singular Liouvillian")
	ErrNotFinite  = errors.New("optics: evolution produced a non-finite value")
)

// Op is a dense complex n×n operator, row-major.
type Op struct {
	N int
	A []complex128
}

// NewOp returns the zero operator on an n-dimensional space.
func NewOp(n int) *Op { return &Op{N: n, A: make([]complex128, n*n)} }

// Identity returns the n×n identity.
func Identity(n int) *Op {
	o := NewOp(n)
	for i := 0; i < n; i++ {
		o.A[i*n+i] = 1
	}
	return o
}

// At returns element (i, j).
func (o *Op) At(i, j int) complex128 { return o.A[i*o.N+j] }

// Set sets element (i, j).
func (o *Op) Set(i, j int, v complex128) { o.A[i*o.N+j] = v }

// Clone returns a copy.
func (o *Op) Clone() *Op {
	c := NewOp(o.N)
	copy(c.A, o.A)
	return c
}

// Mul returns o·b.
func (o *Op) Mul(b *Op) *Op {
	n := o.N
	c := NewOp(n)
	mulInto(c.A, o.A, b.A, n)
	return c
}

func mulInto(c, a, b []complex128, n int) {
	for i := range c {
		c[i] = 0
	}
	for i := 0; i < n; i++ {
		ci := c[i*n : (i+1)*n]
		for k := 0; k < n; k++ {
			x := a[i*n+k]
			if x == 0 {
				continue
			}
			bk := b[k*n : (k+1)*n]
			for j, y := range bk {
				ci[j] += x * y
			}
		}
	}
}

// Add returns o + b.
func (o *Op) Add(b *Op) *Op {
	c := o.Clone()
	for i, v := range b.A {
		c.A[i] += v
	}
	return c
}

// Sub returns o − b.
func (o *Op) Sub(b *Op) *Op {
	c := o.Clone()
	for i, v := range b.A {
		c.A[i] -= v
	}
	return c
}

// Scale returns s·o.
func (o *Op) Scale(s complex128) *Op {
	c := o.Clone()
	for i := range c.A {
		c.A[i] *= s
	}
	return c
}

// Dag returns the Hermitian conjugate o†.
func (o *Op) Dag() *Op {
	n := o.N
	c := NewOp(n)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			c.A[j*n+i] = cmplx.Conj(o.A[i*n+j])
		}
	}
	return c
}

// Trace returns Tr o.
func (o *Op) Trace() complex128 {
	var t complex128
	for i := 0; i < o.N; i++ {
		t += o.A[i*o.N+i]
	}
	return t
}

// Expect returns Tr(ρ·o) for a density operator ρ.
func (o *Op) Expect(rho *Op) complex128 {
	n := o.N
	var t complex128
	for i := 0; i < n; i++ {
		for k := 0; k < n; k++ {
			t += rho.A[i*n+k] * o.A[k*n+i]
		}
	}
	return t
}

// Apply returns o·ψ.
func (o *Op) Apply(psi []complex128) []complex128 {
	n := o.N
	out := make([]complex128, n)
	for i := 0; i < n; i++ {
		var s complex128
		for j, v := range psi {
			s += o.A[i*n+j] * v
		}
		out[i] = s
	}
	return out
}

// ExpectKet returns ⟨ψ|o|ψ⟩.
func (o *Op) ExpectKet(psi []complex128) complex128 {
	v := o.Apply(psi)
	var s complex128
	for i, x := range psi {
		s += cmplx.Conj(x) * v[i]
	}
	return s
}

// Norm1 returns the largest absolute row sum (an operator norm bound).
func (o *Op) Norm1() float64 {
	m := 0.0
	for i := 0; i < o.N; i++ {
		s := 0.0
		for j := 0; j < o.N; j++ {
			s += cmplx.Abs(o.A[i*o.N+j])
		}
		m = math.Max(m, s)
	}
	return m
}

// Commutator returns [a, b].
func Commutator(a, b *Op) *Op { return a.Mul(b).Sub(b.Mul(a)) }

// Kron returns the tensor product a ⊗ b.
func Kron(a, b *Op) *Op {
	n := a.N * b.N
	c := NewOp(n)
	for i := 0; i < a.N; i++ {
		for j := 0; j < a.N; j++ {
			x := a.A[i*a.N+j]
			if x == 0 {
				continue
			}
			for k := 0; k < b.N; k++ {
				for l := 0; l < b.N; l++ {
					c.A[(i*b.N+k)*n+j*b.N+l] = x * b.A[k*b.N+l]
				}
			}
		}
	}
	return c
}

// Expm returns exp(o) by scaling and squaring of a Taylor series
// (Moler & Van Loan, SIAM Rev. 45, 3, 2003, method 3), adequate for the
// small, well-scaled generators used here (unitaries of optical elements).
func Expm(o *Op) (*Op, error) {
	nrm := o.Norm1()
	if math.IsNaN(nrm) || math.IsInf(nrm, 0) {
		return nil, ErrNotFinite
	}
	s := 0
	for nrm > 0.5 {
		nrm /= 2
		s++
	}
	a := o.Scale(complex(math.Ldexp(1, -s), 0))
	res := Identity(o.N)
	term := Identity(o.N)
	for k := 1; k <= 30; k++ {
		term = term.Mul(a).Scale(complex(1/float64(k), 0))
		res = res.Add(term)
		if term.Norm1() < 1e-18*res.Norm1() {
			break
		}
	}
	for i := 0; i < s; i++ {
		res = res.Mul(res)
	}
	return res, nil
}

// Pure returns |ψ⟩⟨ψ|.
func Pure(psi []complex128) *Op {
	n := len(psi)
	r := NewOp(n)
	for i, a := range psi {
		for j, b := range psi {
			r.A[i*n+j] = a * cmplx.Conj(b)
		}
	}
	return r
}

// Diagonal returns the populations ρ_ii.
func Diagonal(rho *Op) []float64 {
	d := make([]float64, rho.N)
	for i := range d {
		d[i] = real(rho.A[i*rho.N+i])
	}
	return d
}

// Populations returns |ψ_i|².
func Populations(psi []complex128) []float64 {
	p := make([]float64, len(psi))
	for i, a := range psi {
		p[i] = real(a)*real(a) + imag(a)*imag(a)
	}
	return p
}

// NormKet returns ⟨ψ|ψ⟩.
func NormKet(psi []complex128) float64 {
	s := 0.0
	for _, p := range Populations(psi) {
		s += p
	}
	return s
}

func checkSame(a, b *Op) error {
	if a == nil || b == nil || a.N != b.N {
		return fmt.Errorf("%w", ErrDim)
	}
	return nil
}
