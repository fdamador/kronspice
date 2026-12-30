// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
	"math/rand"
)

// The operator algebra of P. A. M. Dirac, "The Quantum Theory of the
// Electron", Proc. R. Soc. A 117, 610 (1928), checked by acting on
// 4-component wave functions whose components are polynomials in x1, x2, x3.
// Multiplying by x and differentiating are exact there, so every identity is
// tested to round-off. Units: Dirac's h (today's ħ) = 1, e' = e/c = 1.

type mat4 [4][4]complex128

func (a mat4) mul(b mat4) (c mat4) {
	for i := range a {
		for j := range a {
			for k := range a {
				c[i][j] += a[i][k] * b[k][j]
			}
		}
	}
	return
}

func (a mat4) lin(s complex128, b mat4, t complex128) (c mat4) {
	for i := range a {
		for j := range a {
			c[i][j] = s*a[i][j] + t*b[i][j]
		}
	}
	return
}

func (a mat4) dagger() (c mat4) {
	for i := range a {
		for j := range a {
			c[i][j] = cmplx.Conj(a[j][i])
		}
	}
	return
}

func (a mat4) maxAbs() (m float64) {
	for i := range a {
		for j := range a {
			m = math.Max(m, cmplx.Abs(a[i][j]))
		}
	}
	return
}

var one = mat4{{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}}

// The six matrices as printed on p. 614.
var sigma = [3]mat4{
	{{0, 1, 0, 0}, {1, 0, 0, 0}, {0, 0, 0, 1}, {0, 0, 1, 0}},
	{{0, -1i, 0, 0}, {1i, 0, 0, 0}, {0, 0, 0, -1i}, {0, 0, 1i, 0}},
	{{1, 0, 0, 0}, {0, -1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, -1}},
}
var rho = [3]mat4{
	{{0, 0, 1, 0}, {0, 0, 0, 1}, {1, 0, 0, 0}, {0, 1, 0, 0}},
	{{0, 0, -1i, 0}, {0, 0, 0, -1i}, {1i, 0, 0, 0}, {0, 1i, 0, 0}},
	{{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, -1, 0}, {0, 0, 0, -1}},
}

// alphas returns α1, α2, α3 = ρ1σr and α4 = ρ3 (p. 615).
func alphas() [4]mat4 {
	return [4]mat4{rho[0].mul(sigma[0]), rho[0].mul(sigma[1]), rho[0].mul(sigma[2]), rho[2]}
}

// gammas returns γr = ρ2σr, γ4 = ρ3 (eq. 10).
func gammas() [4]mat4 {
	return [4]mat4{rho[1].mul(sigma[0]), rho[1].mul(sigma[1]), rho[1].mul(sigma[2]), rho[2]}
}

// cliffordDefect is the largest entry of AμAν + AνAμ − 2δμν, eq. (6).
func cliffordDefect(a [4]mat4) (d float64) {
	for m := range a {
		for n := range a {
			s := a[m].mul(a[n]).lin(1, a[n].mul(a[m]), 1)
			if m == n {
				s = s.lin(1, one, -2)
			}
			d = math.Max(d, s.maxAbs())
		}
	}
	return
}

// swapDefect checks that the ρ's are the σ's with rows and columns 2 and 3
// interchanged (p. 614).
func swapDefect() (d float64) {
	p := [4]int{0, 2, 1, 3}
	for r := range sigma {
		for i := 0; i < 4; i++ {
			for j := 0; j < 4; j++ {
				d = math.Max(d, cmplx.Abs(rho[r][i][j]-sigma[r][p[i]][p[j]]))
			}
		}
	}
	return
}

// boost builds Dirac's c-number Lorentz matrix a (p4 = −ip0) for a boost of
// rapidity eta along x1 and the canonical transformation S that undoes it,
// S γ'μ S⁻¹ = γμ (§3). It returns the defect of the primed Clifford algebra,
// of that relation, and of S being unitary.
func boost(eta float64) (clifford, relation, nonUnitary float64) {
	ch, sh := complex(math.Cosh(eta), 0), complex(0, math.Sinh(eta))
	g := gammas()
	gp := g
	gp[0] = g[0].lin(ch, g[3], sh)
	gp[3] = g[0].lin(-sh, g[3], ch)
	c2, s2 := complex(math.Cosh(eta/2), 0), complex(0, math.Sinh(eta/2))
	g14 := g[0].mul(g[3])
	s := one.lin(c2, g14, s2)
	inv := one.lin(c2, g14, -s2)
	// choose the sign of the half angle that undoes the boost
	if s.mul(gp[0]).mul(inv).lin(1, g[0], -1).maxAbs() > inv.mul(gp[0]).mul(s).lin(1, g[0], -1).maxAbs() {
		s, inv = inv, s
	}
	for m := range g {
		relation = math.Max(relation, s.mul(gp[m]).mul(inv).lin(1, g[m], -1).maxAbs())
	}
	return cliffordDefect(gp), relation, s.dagger().mul(s).lin(1, one, -1).maxAbs()
}

// ---------------------------------------------------------------- operators

type poly map[[3]int]complex128
type spinor [4]poly
type op func(spinor) spinor

func (a spinor) add(b spinor, t complex128) (c spinor) {
	for i := range a {
		c[i] = poly{}
		for k, v := range a[i] {
			c[i][k] += v
		}
		for k, v := range b[i] {
			c[i][k] += t * v
		}
	}
	return
}

func (a spinor) norm() (m float64) {
	for i := range a {
		for _, v := range a[i] {
			m = math.Max(m, cmplx.Abs(v))
		}
	}
	return
}

func matOp(m mat4) op {
	return func(s spinor) (r spinor) {
		for i := range r {
			r[i] = poly{}
			for j := range s {
				if m[i][j] != 0 {
					for k, v := range s[j] {
						r[i][k] += m[i][j] * v
					}
				}
			}
		}
		return
	}
}

// field multiplies by a polynomial in x.
func field(f poly) op {
	return func(s spinor) (r spinor) {
		for i := range s {
			r[i] = poly{}
			for k, v := range s[i] {
				for q, w := range f {
					r[i][[3]int{k[0] + q[0], k[1] + q[1], k[2] + q[2]}] += v * w
				}
			}
		}
		return
	}
}

func deriv(f poly, r int) poly {
	d := poly{}
	for k, v := range f {
		if k[r] > 0 {
			n := k
			n[r]--
			d[n] += complex(float64(k[r]), 0) * v
		}
	}
	return d
}

func mom(r int) op { // p_r = −i ∂/∂x_r
	return func(s spinor) (o spinor) {
		for i := range s {
			o[i] = poly{}
			for k, v := range deriv(s[i], r) {
				o[i][k] = -1i * v
			}
		}
		return
	}
}

func seq(a ...op) op { // operator product a[0]·a[1]·…
	return func(s spinor) spinor {
		for i := len(a) - 1; i >= 0; i-- {
			s = a[i](s)
		}
		return s
	}
}

func sum(a ...op) op {
	return func(s spinor) spinor {
		r := a[0](s)
		for _, f := range a[1:] {
			r = r.add(f(s), 1)
		}
		return r
	}
}

func scale(t complex128, a op) op {
	return func(s spinor) spinor { return spinor{{}, {}, {}, {}}.add(a(s), t) }
}

func diff(a, b op) op { return sum(a, scale(-1, b)) }
func comm(a, b op) op { return diff(seq(a, b), seq(b, a)) }
func anti(a, b op) op { return sum(seq(a, b), seq(b, a)) }

func dot(a, b [3]op) op {
	return sum(seq(a[0], b[0]), seq(a[1], b[1]), seq(a[2], b[2]))
}

func cross(a, b [3]op) (c [3]op) {
	for r := range c {
		s, t := (r+1)%3, (r+2)%3
		c[r] = diff(seq(a[s], b[t]), seq(a[t], b[s]))
	}
	return
}

func randPoly(rng *rand.Rand, deg int) poly {
	p := poly{}
	for a := 0; a <= deg; a++ {
		for b := 0; a+b <= deg; b++ {
			for c := 0; a+b+c <= deg; c++ {
				p[[3]int{a, b, c}] = complex(rng.NormFloat64(), rng.NormFloat64())
			}
		}
	}
	return p
}

func realPoly(rng *rand.Rand, deg int) poly {
	p := randPoly(rng, deg)
	for k, v := range p {
		p[k] = complex(real(v), 0)
	}
	return p
}

type check struct {
	Eq, Page, Claim string
	Defect          float64 // largest coefficient of (left − right)ψ over that of ψ
}

// operatorChecks tests the paper's operator equations on a random spinor.
func operatorChecks(seed int64) []check {
	rng := rand.New(rand.NewSource(seed))
	var psi spinor
	for i := range psi {
		psi[i] = randPoly(rng, 3)
	}
	rel := func(o op) float64 { return o(psi).norm() / psi.norm() }

	var x, p, s [3]op
	for r := range x {
		k := [3]int{}
		k[r] = 1
		x[r], p[r], s[r] = field(poly{k: 1}), mom(r), matOp(sigma[r])
	}
	id := matOp(one)
	r1, r3 := matOp(rho[0]), matOp(rho[2])
	m := cross(x, p)

	// §4: static fields from random polynomials
	var A, pi, E, H [3]op
	var a [3]poly
	a0 := realPoly(rng, 2)
	for r := range A {
		a[r] = realPoly(rng, 2)
		A[r] = field(a[r])
		pi[r] = sum(p[r], A[r])
		E[r] = scale(-1, field(deriv(a0, r)))
	}
	for r := range H {
		u, v := (r+1)%3, (r+2)%3
		H[r] = diff(field(deriv(a[v], u)), field(deriv(a[u], v)))
	}
	const p0, mc = 1.3, 0.7
	pi0 := sum(scale(p0, id), field(a0))
	dir := sum(seq(r1, dot(s, pi)), scale(mc, r3))
	left := seq(sum(scale(-1, pi0), dir), sum(pi0, dir))
	gordon := sum(scale(-1, seq(pi0, pi0)), dot(pi, pi), scale(mc*mc, id))
	magnetic := dot(s, H)
	electric := scale(1i, seq(r1, dot(s, E)))

	// §5–6: central field V(r) = r² + 0.3 r⁴
	r2 := poly{{2, 0, 0}: 1, {0, 2, 0}: 1, {0, 0, 2}: 1}
	V := sum(field(r2), scale(0.3, seq(field(r2), field(r2))))
	F := sum(scale(p0, id), V, seq(r1, dot(s, p)), scale(mc, r3))
	sp := cross(s, p)
	M := [3]op{}
	for r := range M {
		M[r] = sum(m[r], scale(0.5, s[r]))
	}
	sm1 := sum(dot(s, m), id)
	j := seq(r3, sm1)
	M2 := dot(M, M)
	reps := seq(r1, dot(s, x))
	xp := dot(x, p)

	maxOf := func(f func(r int) op) float64 {
		d := 0.0
		for r := 0; r < 3; r++ {
			d = math.Max(d, rel(f(r)))
		}
		return d
	}
	return []check{
		{"(16)", "618", "(σ,B)(σ,C) = (B,C) + i(σ, B×C), here B = C = m", rel(diff(seq(dot(s, m), dot(s, m)), sum(dot(m, m), scale(1i, dot(s, cross(m, m))))))},
		{"§4", "619", "squaring (14) adds (eh/c)(σ,H) + (ieh/c)ρ1(σ,E) to (1)", rel(diff(left, sum(gordon, magnetic, electric)))},
		{"(17)", "619", "m × m = ihm", maxOf(func(r int) op { return diff(cross(m, m)[r], scale(1i, m[r])) })},
		{"(18)", "620", "mF − Fm = ihρ1 σ×p", maxOf(func(r int) op { return diff(comm(m[r], F), scale(1i, seq(r1, sp[r]))) })},
		{"§5", "620", "σF − Fσ = −2iρ1 σ×p", maxOf(func(r int) op { return diff(comm(s[r], F), scale(-2i, seq(r1, sp[r]))) })},
		{"§5", "620", "M = m + ½hσ is a constant of the motion", maxOf(func(r int) op { return comm(M[r], F) })},
		{"(20)", "621", "{(σ,m) + h}² = M² + ¼h²", rel(diff(seq(sm1, sm1), sum(M2, scale(0.25, id))))},
		{"§6", "621", "(σ,m) + h anticommutes with (σ,p)", rel(anti(sm1, dot(s, p)))},
		{"(21)", "621", "jh = ρ3{(σ,m) + h} is a constant of the motion", rel(comm(j, F))},
		{"(22)", "621", "(σ,x)(σ,p) = rp_r + iρ3 jh, with (x,p) = rp_r + ih", rel(diff(seq(dot(s, x), dot(s, p)), sum(xp, scale(-1i, id), scale(1i, seq(r3, j)))))},
		{"(23)", "622", "rε = ρ1(σ,x) squares to r² and commutes with j", math.Max(rel(diff(seq(reps, reps), field(r2))), rel(comm(reps, j)))},
	}
}

// orbitalNotConserved returns |[m², F]ψ|/|ψ|, which Dirac says is not zero
// (p. 620), beside |[(σ,m), F]ψ|/|ψ|.
func orbitalNotConserved(seed int64) float64 {
	rng := rand.New(rand.NewSource(seed))
	var psi spinor
	for i := range psi {
		psi[i] = randPoly(rng, 3)
	}
	var x, p, s [3]op
	for r := range x {
		k := [3]int{}
		k[r] = 1
		x[r], p[r], s[r] = field(poly{k: 1}), mom(r), matOp(sigma[r])
	}
	m := cross(x, p)
	F := seq(matOp(rho[0]), dot(s, p))
	return comm(dot(m, m), F)(psi).norm() / psi.norm()
}
