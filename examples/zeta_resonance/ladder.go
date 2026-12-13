// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"math/cmplx"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

// Jacobi returns the tridiagonal matrix (diagonal a, off-diagonal b ≥ 0)
// whose eigenvalues are lambda and whose first eigenvector components are
// the weights w (Σ w² = 1): the inverse eigenvalue problem for Jacobi
// matrices, solved by the Lanczos recursion on diag(lambda) started from
// w, with full reorthogonalization (C. de Boor, G. H. Golub, "The
// numerically stable reconstruction of a Jacobi matrix from spectral
// data," Linear Algebra Appl. 21, 245–260, 1978; Golub & Van Loan,
// Matrix Computations, §9.1). Any list of distinct reals has such a
// matrix, which is why a network built from it says nothing about where
// the numbers came from.
func Jacobi(lambda, w []float64) (a, b []float64) {
	n := len(lambda)
	q := make([][]float64, 0, n)
	v := append([]float64(nil), w...)
	a, b = make([]float64, n), make([]float64, n-1)
	for k := 0; k < n; k++ {
		q = append(q, v)
		u := make([]float64, n)
		for i := range u {
			u[i] = lambda[i] * v[i]
		}
		a[k] = dot(v, u)
		for _, qj := range q { // full reorthogonalization (twice is enough)
			c := dot(qj, u)
			for i := range u {
				u[i] -= c * qj[i]
			}
		}
		for _, qj := range q {
			c := dot(qj, u)
			for i := range u {
				u[i] -= c * qj[i]
			}
		}
		if k == n-1 {
			break
		}
		b[k] = math.Sqrt(dot(u, u))
		v = make([]float64, n)
		for i := range v {
			v[i] = u[i] / b[k]
		}
	}
	return a, b
}

func dot(x, y []float64) float64 {
	s := 0.0
	for i := range x {
		s += x[i] * y[i]
	}
	return s
}

// Ladder is an LC chain whose resonances are ω_k² = κ(λ_k + Shift)/C:
// node i has a capacitor C to ground and an inductor to ground of
// 1/(κ·g_i); neighbours are joined by inductors 1/(κ·b_i). Its stiffness
// matrix is κ(J + Shift·I) for the Jacobi matrix J, so its node equation
// (K − ω²C)·v = drive has the eigenvalues of J shifted and scaled.
// Shift makes every ground branch an inductor: g_i = a_i + Shift −
// b_{i−1} − b_i ≥ 0 (diagonal dominance).
type Ladder struct {
	Lambda     []float64 // target eigenvalues (zero heights)
	A, B       []float64 // the Jacobi matrix
	Shift, Kap float64   // shift and stiffness scale [1/H per unit]
	C          float64   // capacitor per node [F]
	G          float64   // loss conductance per node [S], sets Q
	LSeries    []float64 // series inductors [H]
	LGround    []float64 // ground inductors [H]
}

// NewLadder builds the chain for the target eigenvalues with equal
// weights, so every mode is seen equally at node 1 (w_k² are the
// residues of the driving-point impedance there).
func NewLadder(lambda []float64, c, kap, q float64) Ladder {
	n := len(lambda)
	w := make([]float64, n)
	for i := range w {
		w[i] = 1 / math.Sqrt(float64(n))
	}
	a, b := Jacobi(lambda, w)
	shift := 0.0
	for i := 0; i < n; i++ {
		need := -a[i]
		if i > 0 {
			need += b[i-1]
		}
		if i < n-1 {
			need += b[i]
		}
		shift = math.Max(shift, need)
	}
	shift = math.Ceil(shift + 1)
	l := Ladder{Lambda: lambda, A: a, B: b, Shift: shift, Kap: kap, C: c}
	l.LSeries = make([]float64, n-1)
	for i := range b {
		l.LSeries[i] = 1 / (kap * b[i])
	}
	l.LGround = make([]float64, n)
	for i := 0; i < n; i++ {
		g := a[i] + shift
		if i > 0 {
			g -= b[i-1]
		}
		if i < n-1 {
			g -= b[i]
		}
		l.LGround[i] = 1 / (kap * g)
	}
	// Loss: a conductance G at every node gives each mode Q = ω_k C/G;
	// choose it so the lowest mode has quality q.
	l.G = l.Omega(0) * c / q
	return l
}

// Omega is the lossless angular frequency of mode k.
func (l Ladder) Omega(k int) float64 { return math.Sqrt(l.Kap * (l.Lambda[k] + l.Shift) / l.C) }

// Height maps an angular frequency back to a zero height: λ = ω²C/κ − Shift.
func (l Ladder) Height(w float64) float64 { return w*w*l.C/l.Kap - l.Shift }

// Circuit is the ladder as a kronspice circuit driven by a 1 A AC current
// source at node 1.
func (l Ladder) Circuit() (*circuit.Circuit, error) {
	bld := circuit.NewBuilder("zeta ladder")
	n := len(l.Lambda)
	node := func(i int) string { return fmt.Sprintf("n%d", i+1) }
	bld.Add(circuit.Element{Name: "IDRIVE", Kind: circuit.CurrentSource, ACMag: 1}, "0", node(0))
	for i := 0; i < n; i++ {
		bld.Capacitor(fmt.Sprintf("C%d", i+1), node(i), "0", l.C)
		// A resistance of Q = 1e9 in series with each ground inductor: the
		// inductors form loops (through ground), which have no DC
		// operating point without one; it moves no resonance by more
		// than ~1/Q² of its frequency.
		gnd := fmt.Sprintf("g%d", i+1)
		bld.Inductor(fmt.Sprintf("LG%d", i+1), node(i), gnd, l.LGround[i])
		bld.Resistor(fmt.Sprintf("RL%d", i+1), gnd, "0", l.Omega(0)*l.LGround[i]/1e9)
		bld.Resistor(fmt.Sprintf("RG%d", i+1), node(i), "0", 1/l.G)
		if i < n-1 {
			bld.Inductor(fmt.Sprintf("LS%d", i+1), node(i), node(i+1), l.LSeries[i])
		}
	}
	return bld.Build()
}

// MatrixEigen returns the eigenvalues of K/C, mapped back to heights,
// from the network's own matrix without the circuit: the check that the
// ladder is built right. K is symmetric tridiagonal, so its eigenvalues
// come from Sturm-sequence bisection (the number of sign changes of the
// leading principal minors below x counts the eigenvalues below x;
// Golub & Van Loan §8.4.1).
func (l Ladder) MatrixEigen() []float64 {
	n := len(l.Lambda)
	d, e := make([]float64, n), make([]float64, n-1)
	for i := 0; i < n; i++ {
		d[i] = 1 / l.LGround[i]
		if i > 0 {
			d[i] += 1 / l.LSeries[i-1]
		}
		if i < n-1 {
			d[i] += 1 / l.LSeries[i]
			e[i] = -1 / l.LSeries[i]
		}
	}
	// Gershgorin bounds.
	lo, hi := math.Inf(1), math.Inf(-1)
	for i := 0; i < n; i++ {
		r := 0.0
		if i > 0 {
			r += math.Abs(e[i-1])
		}
		if i < n-1 {
			r += math.Abs(e[i])
		}
		lo, hi = math.Min(lo, d[i]-r), math.Max(hi, d[i]+r)
	}
	out := make([]float64, n)
	for k := 0; k < n; k++ { // k-th smallest eigenvalue
		a, b := lo, hi
		for b-a > 4e-16*math.Max(math.Abs(a), math.Abs(b)) {
			m := 0.5 * (a + b)
			if sturmCount(d, e, m) > k {
				b = m
			} else {
				a = m
			}
		}
		out[k] = 0.5*(a+b)/l.Kap - l.Shift
	}
	return out
}

// sturmCount is the number of eigenvalues of the symmetric tridiagonal
// matrix (d, e) below x.
func sturmCount(d, e []float64, x float64) int {
	count := 0
	q := d[0] - x
	for i := 0; ; i++ {
		if q < 0 {
			count++
		}
		if i == len(d)-1 {
			return count
		}
		if q == 0 {
			q = 1e-300
		}
		q = d[i+1] - x - e[i]*e[i]/q
	}
}

// Resonances finds the n peaks of |V(n1)| with kronspice's AC analysis:
// a dense log sweep between the first and last modes brackets each peak
// (a local maximum), then a golden-section search on single-frequency AC
// runs refines it. Returns the heights the peak frequencies map to.
func (l Ladder) Resonances(points int) ([]float64, error) {
	res, _, _, err := l.ResonancesAndSweep(points)
	return res, err
}

// ResonancesAndSweep is Resonances that also returns the dense sweep
// (frequencies [Hz] and the driving-point voltage V(n1) for 1 A, i.e. the
// driving-point impedance [Ω]).
func (l Ladder) ResonancesAndSweep(points int) (heights, freq []float64, z []complex128, err error) {
	c, err := l.Circuit()
	if err != nil {
		return nil, nil, nil, err
	}
	n := len(l.Lambda)
	fLo := 0.97 * l.Omega(0) / (2 * math.Pi)
	fHi := 1.03 * l.Omega(n-1) / (2 * math.Pi)
	r, err := analysis.AC(c, analysis.ACSpec{Variation: "dec", Points: points, FStart: fLo, FStop: fHi}, analysis.Options{})
	if err != nil {
		return nil, nil, nil, err
	}
	v, _ := r.NodeVoltage("n1")
	freq, z = r.Freq, v
	mag := func(f float64) (float64, error) {
		r, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 1, FStart: f, FStop: f}, analysis.Options{})
		if err != nil {
			return 0, err
		}
		v, _ := r.NodeVoltage("n1")
		return cmplx.Abs(v[0]), nil
	}
	var out []float64
	for i := 1; i+1 < len(v); i++ {
		if !(cmplx.Abs(v[i]) > cmplx.Abs(v[i-1]) && cmplx.Abs(v[i]) >= cmplx.Abs(v[i+1])) {
			continue
		}
		// Golden-section search for the maximum in (f[i−1], f[i+1]).
		a, b := r.Freq[i-1], r.Freq[i+1]
		const g = 0.6180339887498949
		x1, x2 := b-g*(b-a), a+g*(b-a)
		m1, err := mag(x1)
		if err != nil {
			return nil, nil, nil, err
		}
		m2, err := mag(x2)
		if err != nil {
			return nil, nil, nil, err
		}
		for b-a > 1e-13*b {
			if m1 < m2 {
				a, x1, m1 = x1, x2, m2
				x2 = a + g*(b-a)
				if m2, err = mag(x2); err != nil {
					return nil, nil, nil, err
				}
			} else {
				b, x2, m2 = x2, x1, m1
				x1 = b - g*(b-a)
				if m1, err = mag(x1); err != nil {
					return nil, nil, nil, err
				}
			}
		}
		out = append(out, l.Height(2*math.Pi*0.5*(a+b)))
	}
	return out, freq, z, nil
}
