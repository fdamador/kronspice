// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

import (
	"errors"
	"fmt"
	"math"
	"sort"

	"github.com/fdamador/kronspice/circuit"
)

// Nonlinear LC circuits (doc/quantum-plan.md, Q1 extended toward Q3).
//
// One node a against ground, with any number of linear and nonlinear
// capacitors and inductors in parallel (circuit.NonlinearCapacitor,
// q = Q(v); circuit.NonlinearInductor, λ = Λ(i); piecewise-linear or
// smooth curves). The node flux Φ is the coordinate and the node charge Q
// its conjugate momentum, [Φ, Q] = iħ (Devoret 1995 §3). The energy
// functions are the Legendre co-energies of the element laws,
//
//	U(Φ) = Σ_L ∫₀^Φ i_L(λ) dλ,    E(Q) = ∫₀^Q v(q) dq,   v = (Σ_C Q_C)⁻¹,
//
// so H = E(Q) + U(Φ) is the classical energy function kronspice's
// transient ledger books as stored energy (charge-defined capacitors and
// flux-defined inductors, Chua 1969 ch. 2), with Φ, Q measured from the
// element laws' values at v = 0, i = 0. Every element sees the node flux,
// and the parallel capacitors share the node voltage, so their charges add.
//
// H is diagonalized in the eigenbasis of the small-signal oscillator
// (C₀ = dQ/dv, L₀ = dΛ/di at the origin): with Φ = √2·Φ_zpf·ξ and
// Q = √2·Q_zpf·η, ⟨m|U|n⟩ = ∫ψ_m(ξ)ψ_n(ξ)U dξ and, the momentum-space
// eigenfunctions being (−i)ⁿψ_n, ⟨m|E|n⟩ = i^(m−n)∫ψ_m(η)ψ_n(η)E dη.
// The integrals use the trapezoid rule on a uniform grid, which converges
// exponentially for these Gaussian-damped integrands (Trefethen & Weideman,
// SIAM Rev. 56, 385, 2014). Odd terms in E make H complex Hermitian; it is
// diagonalized through its real symmetric embedding [[A, −B], [B, A]].

// ErrNonlinearTopology: the nonlinear solver handles one node to ground.
var ErrNonlinearTopology = errors.New("quantum: nonlinear quantization needs one node with all elements to ground")

// ErrNotConverged: the energy levels changed by more than the tolerance
// when the basis grew by half.
var ErrNotConverged = errors.New("quantum: basis truncation not converged")

// NonlinearOptions controls QuantizeNonlinear.
type NonlinearOptions struct {
	// Levels is the number of energy levels wanted (default 6).
	Levels int
	// Basis is the number of oscillator states (default 80, max 400).
	Basis int
	// Tol is the relative convergence required of every requested level
	// between Basis and 3·Basis/2 states (default 1e-8).
	Tol float64
	// FluxBias is an external flux Φ_x [Wb] threading the loop that the
	// node's inductor closes with its junctions: each junction stores
	// E_J(1 − cos(2π(Φ − Φ_x)/Φ₀)) (rf SQUID, fluxonium).
	FluxBias float64
}

// NonlinearResult is the spectrum of a nonlinear LC node.
type NonlinearResult struct {
	// Energies are the absolute levels E_n of H [J], ascending.
	Energies []float64
	// Omega0 is the small-signal (linear) angular frequency [rad/s], and
	// Z0 the small-signal impedance √(L₀/C₀) [Ω].
	Omega0, Z0 float64
	// Transitions[n] = (E_{n+1} − E_n)/ħ [rad/s]; Anharmonicity =
	// (E₂ − E₁) − (E₁ − E₀) [J] (negative for a softening, e.g. Josephson-
	// like, inductor).
	Transitions   []float64
	Anharmonicity float64
	// GroundFluxVar ⟨Φ²⟩ − ⟨Φ⟩², GroundChargeVar ⟨Q²⟩ − ⟨Q⟩² of the ground
	// state; GroundInductive ⟨U⟩ and GroundCapacitive ⟨E⟩ its two energy
	// parts, which sum to Energies[0] (the ledger, residual in
	// EnergyResidual).
	GroundFluxVar, GroundChargeVar    float64
	GroundInductive, GroundCapacitive float64
	EnergyResidual                    float64
	// Basis is the size used; Convergence the largest relative change of
	// a requested level when the basis grew by half.
	Basis       int
	Convergence float64
	// Flux[i][j] = ⟨i|Φ|j⟩ [Wb] between the first Levels eigenstates: the
	// operator by which a resistor across the node couples to them (Q4).
	Flux [][]complex128
}

// law is one element's monotone constitutive curve y(x) through the
// origin shift y(0).
type law struct {
	xs, ys, ds []float64 // knots (ds: Hermite slopes; nil for PWL)
	lin        float64   // linear element: y = lin·x
}

func (l law) at(x float64) float64 {
	if l.xs == nil {
		return l.lin * x
	}
	return l.raw(x) - l.raw(0)
}

func (l law) raw(x float64) float64 {
	if l.ds != nil {
		y, _ := circuit.HermiteAt(l.xs, l.ys, l.ds, x)
		return y
	}
	n := len(l.xs)
	k := sort.SearchFloat64s(l.xs, x)
	switch {
	case k <= 0:
		k = 1
	case k >= n:
		k = n - 1
	}
	return l.ys[k-1] + (l.ys[k]-l.ys[k-1])*(x-l.xs[k-1])/(l.xs[k]-l.xs[k-1])
}

func (l law) slope0() float64 {
	if l.xs == nil {
		return l.lin
	}
	h := 1e-7 * (l.xs[len(l.xs)-1] - l.xs[0])
	return (l.raw(h) - l.raw(-h)) / (2 * h)
}

func newLaw(e circuit.Element) (law, error) {
	switch e.Kind {
	case circuit.Capacitor, circuit.Inductor:
		if !(e.Value > 0) || math.IsInf(e.Value, 0) {
			return law{}, fmt.Errorf("%w: %s = %g", ErrNotLossless, e.Name, e.Value)
		}
		return law{lin: e.Value}, nil
	}
	if e.Scale.Kind != circuit.WaveNone {
		return law{}, fmt.Errorf("%w: %s varies in time (parametric, stage Q4)", ErrNotLossless, e.Name)
	}
	if len(e.Curve) == 0 {
		if !(e.Value > 0) {
			return law{}, fmt.Errorf("%w: %s", ErrNotLossless, e.Name)
		}
		return law{lin: e.Value}, nil
	}
	n := len(e.Curve) / 2
	l := law{xs: make([]float64, n), ys: make([]float64, n)}
	for i := 0; i < n; i++ {
		l.xs[i], l.ys[i] = e.Curve[2*i], e.Curve[2*i+1]
		if i > 0 && !(l.ys[i] > l.ys[i-1]) {
			return law{}, fmt.Errorf("%w: %s curve not strictly increasing (no single-valued energy)", ErrNotLossless, e.Name)
		}
	}
	if e.Smooth {
		l.ds = circuit.HermiteSlopes(l.xs, l.ys)
	}
	return l, nil
}

// gl5 are the 5-point Gauss–Legendre nodes and weights on [−1, 1], exact
// for polynomials up to degree 9, so for every linear, PWL or cubic
// Hermite piece integrated between its knots.
var gl5x = [5]float64{-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640}
var gl5w = [5]float64{0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891}

// integral returns ∫₀^x l(x′) dx′, split at the knots so each piece is a
// polynomial and the quadrature is exact to round-off.
func (l law) integral(x float64) float64 {
	if l.xs == nil {
		return 0.5 * l.lin * x * x
	}
	pts := []float64{0, x}
	for _, k := range l.xs {
		if (k > 0 && k < x) || (k < 0 && k > x) {
			pts = append(pts, k)
		}
	}
	sort.Float64s(pts)
	s := 0.0
	for i := 0; i+1 < len(pts); i++ {
		a, b := pts[i], pts[i+1]
		h := 0.5 * (b - a)
		m := 0.5 * (a + b)
		for k := 0; k < 5; k++ {
			s += gl5w[k] * h * l.at(m+h*gl5x[k])
		}
	}
	if x < 0 {
		return -s // pts were sorted ascending, integral from x up to 0
	}
	return s
}

// energy returns the co-energy F(y) = ∫₀^y x dy′ = x·y − Σ∫₀^x l, where x
// solves Σ l(x) = y (the shared variable of parallel elements: the node
// voltage for capacitors, the node flux's current for one inductor).
func energy(laws []law, y float64) (float64, error) {
	sum := func(x float64) float64 {
		s := 0.0
		for _, l := range laws {
			s += l.at(x)
		}
		return s
	}
	lo, hi := -1.0, 1.0
	for sum(lo) > y {
		lo *= 2
		if lo < -1e300 {
			return 0, fmt.Errorf("%w: law does not reach %g", ErrSingular, y)
		}
	}
	for sum(hi) < y {
		hi *= 2
		if hi > 1e300 {
			return 0, fmt.Errorf("%w: law does not reach %g", ErrSingular, y)
		}
	}
	// Bisection, then Newton polish on the secant slope.
	for i := 0; i < 2000 && hi > lo; i++ {
		m := 0.5 * (lo + hi)
		if m == lo || m == hi {
			break
		}
		if sum(m) < y {
			lo = m
		} else {
			hi = m
		}
	}
	x := 0.5 * (lo + hi)
	g := 0.0
	for _, l := range laws {
		g += l.integral(x)
	}
	return x*y - g, nil
}

// hoFunctions returns ψ_n(x) for n < N on the grid, by the stable
// recurrence ψ_{n+1} = √(2/(n+1))·x·ψ_n − √(n/(n+1))·ψ_{n−1}.
func hoFunctions(N int, grid []float64) [][]float64 {
	psi := make([][]float64, N)
	for n := range psi {
		psi[n] = make([]float64, len(grid))
	}
	c0 := math.Pow(math.Pi, -0.25)
	for j, x := range grid {
		psi[0][j] = c0 * math.Exp(-x*x/2)
		if N > 1 {
			psi[1][j] = math.Sqrt2 * x * psi[0][j]
		}
		for n := 1; n+1 < N; n++ {
			psi[n+1][j] = math.Sqrt(2/float64(n+1))*x*psi[n][j] - math.Sqrt(float64(n)/float64(n+1))*psi[n-1][j]
		}
	}
	return psi
}

// QuantizeNonlinear computes the energy levels of a single nonlinear LC
// node.
func QuantizeNonlinear(c *circuit.Circuit, opt NonlinearOptions) (*NonlinearResult, error) {
	if c == nil {
		return nil, ErrNoModes
	}
	if c.NumNodes() != 2 {
		return nil, fmt.Errorf("%w: %d nodes", ErrNonlinearTopology, c.NumNodes()-1)
	}
	if c.ECE != nil {
		return nil, fmt.Errorf("%w: ECE terms (H48) are not quantized", ErrNotLossless)
	}
	var caps, inds []law
	var ejs []float64
	for _, e := range c.Elements {
		var dst *[]law
		switch e.Kind {
		case circuit.Josephson:
			p, err := junctionParams(c, e)
			if err != nil {
				return nil, err
			}
			ejs = append(ejs, p.EJ())
			if p.C > 0 {
				caps = append(caps, law{lin: p.C})
			}
			continue
		case circuit.Capacitor, circuit.NonlinearCapacitor:
			dst = &caps
		case circuit.Inductor, circuit.NonlinearInductor:
			dst = &inds
		case circuit.CurrentSource:
			continue
		default:
			return nil, fmt.Errorf("%w: %s (%v)", ErrNotLossless, e.Name, e.Kind)
		}
		l, err := newLaw(e)
		if err != nil {
			return nil, err
		}
		*dst = append(*dst, l)
	}
	if len(caps) == 0 {
		return nil, ErrNoModes
	}
	if len(inds) == 0 {
		if len(ejs) > 0 {
			return nil, ErrPeriodic
		}
		return nil, fmt.Errorf("%w: no inductor, free mode only", ErrSingular)
	}
	kap := 2 * math.Pi / fluxQuantum
	phx := kap * opt.FluxBias
	nLev := opt.Levels
	if nLev <= 0 {
		nLev = 6
	}
	N := opt.Basis
	if N <= 0 {
		N = 80
	}
	if N > 400 {
		N = 400
	}
	if nLev > N/2 {
		return nil, fmt.Errorf("%w: %d levels need a basis above %d", ErrNotConverged, nLev, N)
	}
	tol := opt.Tol
	if tol <= 0 {
		tol = 1e-8
	}
	C0, invL0 := 0.0, 0.0
	for _, l := range caps {
		C0 += l.slope0()
	}
	for _, l := range inds {
		invL0 += 1 / l.slope0()
	}
	if !(C0 > 0) || !(invL0 > 0) {
		return nil, fmt.Errorf("%w: zero small-signal C or 1/L at the origin", ErrSingular)
	}
	// The basis is the small-signal oscillator with the junctions' local
	// curvature E_Jκ²cos φ_x when that leaves it stable, else the linear
	// inductors alone (any basis converges; this one converges fastest).
	if inv := invL0 + sumEJ(ejs)*kap*kap*math.Cos(phx); inv > 0 {
		invL0 = inv
	}
	L0 := 1 / invL0
	Z0 := math.Sqrt(L0 / C0)
	w0 := 1 / math.Sqrt(L0*C0)
	phiZ := math.Sqrt(HBar * Z0 / 2)
	qZ := math.Sqrt(HBar / (2 * Z0))

	solve := func(N int) (*NonlinearResult, error) {
		// Grid wide enough for ψ_{N−1}: classical turning point √(2N+1).
		xmax := math.Sqrt(2*float64(N)+1) + 10
		ng := int(2*xmax/0.04) | 1
		grid := make([]float64, ng)
		dx := 2 * xmax / float64(ng-1)
		for j := range grid {
			grid[j] = -xmax + float64(j)*dx
		}
		psi := hoFunctions(N, grid)
		Ug := make([]float64, ng)
		Eg := make([]float64, ng)
		for j, x := range grid {
			for _, l := range inds {
				u, err := energy([]law{l}, math.Sqrt2*phiZ*x)
				if err != nil {
					return nil, err
				}
				Ug[j] += u
			}
			for _, ej := range ejs {
				Ug[j] += ej * (1 - math.Cos(kap*math.Sqrt2*phiZ*x-phx))
			}
			e, err := energy(caps, math.Sqrt2*qZ*x)
			if err != nil {
				return nil, err
			}
			Eg[j] = e
		}
		integ := func(f []float64, m, n int) float64 {
			s := 0.0
			for j := range grid {
				s += psi[m][j] * psi[n][j] * f[j]
			}
			return s * dx
		}
		U := newMat(N)
		E := newMat(N)
		for m := 0; m < N; m++ {
			for n := m; n < N; n++ {
				U[m][n] = integ(Ug, m, n)
				U[n][m] = U[m][n]
				E[m][n] = integ(Eg, m, n)
				E[n][m] = E[m][n]
			}
		}
		// H = U + P∘E with P_mn = i^(m−n): real part where m−n even
		// (sign (−1)^((m−n)/2)), imaginary where odd.
		A, B := newMat(N), newMat(N)
		complexH := false
		for m := 0; m < N; m++ {
			for n := 0; n < N; n++ {
				d := m - n
				A[m][n] = U[m][n]
				switch ((d % 4) + 4) % 4 {
				case 0:
					A[m][n] += E[m][n]
				case 2:
					A[m][n] -= E[m][n]
				case 1:
					B[m][n] = E[m][n]
				case 3:
					B[m][n] = -E[m][n]
				}
				if B[m][n] != 0 && math.Abs(B[m][n]) > 1e-14*math.Abs(E[0][0]) {
					complexH = true
				}
			}
		}
		var vals []float64
		var vecs [][]float64 // real parts (and imaginary in second half) of eigenvectors
		if !complexH {
			w, V, err := jacobiEigen(A)
			if err != nil {
				return nil, fmt.Errorf("%w: %v", ErrSingular, err)
			}
			idx := sortIdx(w)
			for _, k := range idx {
				vals = append(vals, w[k])
				v := make([]float64, 2*N)
				for i := 0; i < N; i++ {
					v[i] = V[i][k]
				}
				vecs = append(vecs, v)
			}
		} else {
			M := newMat(2 * N)
			for m := 0; m < N; m++ {
				for n := 0; n < N; n++ {
					M[m][n], M[m+N][n+N] = A[m][n], A[m][n]
					M[m][n+N], M[m+N][n] = -B[m][n], B[m][n]
				}
			}
			w, V, err := jacobiEigen(M)
			if err != nil {
				return nil, fmt.Errorf("%w: %v", ErrSingular, err)
			}
			idx := sortIdx(w)
			// Each eigenvalue appears twice ((x, y) and (−y, x)); take one.
			for i := 0; i < len(idx); i += 2 {
				k := idx[i]
				vals = append(vals, w[k])
				v := make([]float64, 2*N)
				for r := 0; r < 2*N; r++ {
					v[r] = V[r][k]
				}
				vecs = append(vecs, v)
			}
		}
		res := &NonlinearResult{Omega0: w0, Z0: Z0, Basis: N}
		for i := 0; i < nLev && i < len(vals); i++ {
			res.Energies = append(res.Energies, vals[i])
		}
		// ⟨m|Φ|n⟩ = φ_Z·√max(m, n) for |m − n| = 1 in the oscillator basis.
		res.Flux = make([][]complex128, len(res.Energies))
		for i := range res.Flux {
			res.Flux[i] = make([]complex128, len(res.Energies))
			for j := range res.Flux[i] {
				var s complex128
				for m := 0; m < N; m++ {
					ci := complex(vecs[i][m], -vecs[i][m+N]) // conjugate
					for _, n := range [2]int{m - 1, m + 1} {
						if n < 0 || n >= N {
							continue
						}
						cj := complex(vecs[j][n], vecs[j][n+N])
						s += ci * cj * complex(phiZ*math.Sqrt(float64(max(m, n))), 0)
					}
				}
				res.Flux[i][j] = s
			}
		}
		// Ground-state expectations: ψ(ξ) = Σ c_n ψ_n(ξ), c = x + i y.
		g := vecs[0]
		quad := func(f func(j int) float64, mom bool) float64 {
			// ⟨g| f(X) |g⟩ with X = ξ (or η: coefficients times (−i)^n).
			s := 0.0
			for j := range grid {
				re, im := 0.0, 0.0
				for n := 0; n < N; n++ {
					cr, ci := g[n], g[n+N]
					if mom { // multiply by (−i)^n
						switch n % 4 {
						case 1:
							cr, ci = ci, -cr
						case 2:
							cr, ci = -cr, -ci
						case 3:
							cr, ci = -ci, cr
						}
					}
					re += cr * psi[n][j]
					im += ci * psi[n][j]
				}
				s += (re*re + im*im) * f(j)
			}
			return s * dx
		}
		res.GroundInductive = quad(func(j int) float64 { return Ug[j] }, false)
		res.GroundCapacitive = quad(func(j int) float64 { return Eg[j] }, true)
		mPhi := quad(func(j int) float64 { return math.Sqrt2 * phiZ * grid[j] }, false)
		mQ := quad(func(j int) float64 { return math.Sqrt2 * qZ * grid[j] }, true)
		res.GroundFluxVar = quad(func(j int) float64 { x := math.Sqrt2 * phiZ * grid[j]; return x * x }, false) - mPhi*mPhi
		res.GroundChargeVar = quad(func(j int) float64 { x := math.Sqrt2 * qZ * grid[j]; return x * x }, true) - mQ*mQ
		res.EnergyResidual = math.Abs(res.GroundInductive+res.GroundCapacitive-vals[0]) / math.Abs(vals[0])
		for i := 0; i+1 < len(res.Energies); i++ {
			res.Transitions = append(res.Transitions, (res.Energies[i+1]-res.Energies[i])/HBar)
		}
		if len(res.Energies) >= 3 {
			res.Anharmonicity = (res.Energies[2] - res.Energies[1]) - (res.Energies[1] - res.Energies[0])
		}
		return res, nil
	}
	r, err := solve(N)
	if err != nil {
		return nil, err
	}
	r2, err := solve(N + N/2)
	if err != nil {
		return nil, err
	}
	for i := range r.Energies {
		d := math.Abs(r.Energies[i]-r2.Energies[i]) / math.Abs(r2.Energies[i])
		r.Convergence = math.Max(r.Convergence, d)
	}
	if r.Convergence > tol {
		return r, fmt.Errorf("%w: levels moved by %.2g between %d and %d states", ErrNotConverged, r.Convergence, N, N+N/2)
	}
	return r, nil
}

func sortIdx(w []float64) []int {
	idx := make([]int, len(w))
	for i := range idx {
		idx[i] = i
	}
	sort.SliceStable(idx, func(a, b int) bool { return w[idx[a]] < w[idx[b]] })
	return idx
}

func sumEJ(e []float64) float64 {
	s := 0.0
	for _, v := range e {
		s += v
	}
	return s
}
