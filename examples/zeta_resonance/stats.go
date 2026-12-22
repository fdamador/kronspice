// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"math/cmplx"
	"math/rand/v2"
	"sort"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

// Level-spacing statistics. Montgomery (1973) conjectured, and Odlyzko
// (Math. Comp. 48, 273, 1987) confirmed numerically, that the zeros'
// spacings follow the Gaussian Unitary Ensemble (GUE) of random Hermitian
// matrices: the class of quantum systems without time-reversal symmetry
// (Berry & Keating, SIAM Rev. 41, 236, 1999). A reciprocal network of L
// and C has a real symmetric node matrix (GOE class, β = 1: Bohigas,
// Giannoni & Schmit, PRL 52, 1, 1984; networks as quantum graphs:
// Kottos & Smilansky, PRL 79, 4794, 1997; Hul et al., PRE 69, 056205,
// 2004). Gyrators break reciprocity, the circuit counterpart of breaking
// time-reversal symmetry, and move it to the GUE class (β = 2).

// Reference values of the mean spacing-ratio ⟨r̃⟩, r̃_n = min(s_n,
// s_{n+1})/max(s_n, s_{n+1}), which needs no unfolding (Y. Y. Atas,
// E. Bogomolny, O. Giraud, G. Roux, PRL 110, 084101, 2013): Poisson
// 2 ln 2 − 1, GOE 4 − 2√3, GUE 2√3/π − ½ (large-N values 0.5307, 0.5996).
var (
	RatioPoisson = 2*math.Ln2 - 1
	RatioGOE     = 0.5307
	RatioGUE     = 0.5996
)

// MeanRatio is ⟨r̃⟩ of sorted levels.
func MeanRatio(levels []float64) float64 {
	sum, n := 0.0, 0
	for i := 0; i+2 < len(levels); i++ {
		a, b := levels[i+1]-levels[i], levels[i+2]-levels[i+1]
		if a <= 0 || b <= 0 {
			continue
		}
		sum += math.Min(a, b) / math.Max(a, b)
		n++
	}
	return sum / float64(n)
}

// Wigner-surmise CDFs of the unit-mean nearest-neighbour spacing.
func CDFPoisson(s float64) float64 { return 1 - math.Exp(-s) }
func CDFGOE(s float64) float64     { return 1 - math.Exp(-math.Pi*s*s/4) }
func CDFGUE(s float64) float64 {
	return math.Erf(2*s/math.Sqrt(math.Pi)) - 4*s/math.Pi*math.Exp(-4*s*s/math.Pi)
}

// KS is the Kolmogorov–Smirnov distance between the empirical CDF of x and
// cdf.
func KS(x []float64, cdf func(float64) float64) float64 {
	s := append([]float64(nil), x...)
	sort.Float64s(s)
	d := 0.0
	n := float64(len(s))
	for i, v := range s {
		f := cdf(v)
		d = math.Max(d, math.Max(math.Abs(f-float64(i)/n), math.Abs(float64(i+1)/n-f)))
	}
	return d
}

// UnfoldedSpacings of zeros: x_n = N̄(t_n) = θ(t_n)/π + 1 has unit mean
// spacing.
func UnfoldedSpacings(z []float64) []float64 {
	s := make([]float64, len(z)-1)
	for i := range s {
		s[i] = SmoothCount(z[i+1]) - SmoothCount(z[i])
	}
	return s
}

// Network is a random lossless LC network with optional gyrators: node i
// has C to ground and an inductor to ground; random pairs are joined by
// inductors and, with gyrators, by ideal gyrators of conductance g (both
// ports to ground). K is its inductive (1/L) node matrix, Gy the gyrator
// conductance matrix (antisymmetric).
type Network struct {
	N        int
	C        float64
	K, Gy    [][]float64
	Branches []branch
}

type branch struct {
	kind byte // 'L' or 'Y'
	i, j int  // j = −1: to ground
	v    float64
}

// RandomNetwork draws a network with n nodes, link probability p and, if
// gyro > 0, gyrators on a fraction of the links with conductance up to
// gyro·ω̄C (ω̄ the network's typical angular frequency). Deterministic for
// a given seed.
func RandomNetwork(n int, p, gyro float64, seed uint64) Network {
	rng := rand.New(rand.NewPCG(seed, 0x5eed))
	nw := Network{N: n, C: 1e-6}
	nw.K, nw.Gy = square(n), square(n)
	logu := func(lo, hi float64) float64 { return lo * math.Exp(rng.Float64()*math.Log(hi/lo)) }
	addL := func(i, j int, l float64) {
		nw.Branches = append(nw.Branches, branch{'L', i, j, l})
		nw.K[i][i] += 1 / l
		if j >= 0 {
			nw.K[j][j] += 1 / l
			nw.K[i][j] -= 1 / l
			nw.K[j][i] -= 1 / l
		}
	}
	for i := 0; i < n; i++ {
		addL(i, -1, logu(1e-3, 1e-2))
	}
	for i := 0; i < n; i++ {
		for j := i + 1; j < n; j++ {
			if rng.Float64() < p {
				addL(i, j, logu(1e-3, 1e-2))
			}
		}
	}
	if gyro > 0 {
		// Typical ω²: mean diagonal of K/C.
		w2 := 0.0
		for i := 0; i < n; i++ {
			w2 += nw.K[i][i]
		}
		wbar := math.Sqrt(w2 / float64(n) / nw.C)
		for i := 0; i < n; i++ {
			for j := i + 1; j < n; j++ {
				if rng.Float64() < p {
					g := gyro * wbar * nw.C * (2*rng.Float64() - 1)
					nw.Branches = append(nw.Branches, branch{'Y', i, j, g})
					// Gyrator i1 = g·V2, i2 = −g·V1 (currents into the + nodes
					// from the element, circuit.Gyrator): the node current law
					// gains −g·V_j at i and +g·V_i at j.
					nw.Gy[i][j] -= g
					nw.Gy[j][i] += g
				}
			}
		}
	}
	return nw
}

func square(n int) [][]float64 {
	m := make([][]float64, n)
	for i := range m {
		m[i] = make([]float64, n)
	}
	return m
}

// Frequencies returns the network's angular resonance frequencies, sorted:
// the positive eigenvalues of the Hermitian matrix
//
//	H = [[0, S], [S, jΓ/C]],   S = (K/C)^½,
//
// which is (K − ω²C)v + jωΓv = 0 written as ω[y; z] = H[y; z] with
// y = S v, z = ω v. With Γ = 0 H is real (reciprocal network); with
// gyrators it is complex Hermitian. H is embedded as the real symmetric
// [[Re, −Im], [Im, Re]] (every eigenvalue twice), reduced to tridiagonal
// form by Householder and solved by Sturm bisection.
func (nw Network) Frequencies() []float64 {
	n := nw.N
	kc := square(n)
	for i := range kc {
		for j := range kc[i] {
			kc[i][j] = nw.K[i][j] / nw.C
		}
	}
	vals, vecs := jacobiEigen(kc)
	s := square(n) // S = V diag(√λ) Vᵀ
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			sum := 0.0
			for k := 0; k < n; k++ {
				sum += vecs[i][k] * math.Sqrt(vals[k]) * vecs[j][k]
			}
			s[i][j] = sum
		}
	}
	// Real embedding of H (2n complex → 4n real).
	m := 2 * n
	re, im := square(m), square(m)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			re[i][n+j] = s[i][j]
			re[n+i][j] = s[i][j]
			im[n+i][n+j] = nw.Gy[i][j] / nw.C // jΓ/C: imaginary part Γ/C (antisymmetric)
		}
	}
	big := square(2 * m)
	for i := 0; i < m; i++ {
		for j := 0; j < m; j++ {
			big[i][j], big[m+i][m+j] = re[i][j], re[i][j]
			big[i][m+j], big[m+i][j] = -im[i][j], im[i][j]
		}
	}
	all := symEigenvalues(big)
	var pos []float64
	for i := 0; i < len(all); i += 2 { // each eigenvalue appears twice
		if v := 0.5 * (all[i] + all[i+1]); v > 0 {
			pos = append(pos, v)
		}
	}
	return pos
}

// Circuit realizes the network in kronspice with a 1 A AC drive at node 0
// and conductance G at every node (Q ≈ q at the typical frequency), and
// the series resistance a DC operating point needs in every inductor.
func (nw Network) Circuit(q float64) (*circuit.Circuit, error) {
	b := circuit.NewBuilder("random network")
	node := func(i int) string {
		if i < 0 {
			return "0"
		}
		return fmt.Sprintf("n%d", i)
	}
	w2 := 0.0
	for i := 0; i < nw.N; i++ {
		w2 += nw.K[i][i]
	}
	wbar := math.Sqrt(w2 / float64(nw.N) / nw.C)
	b.Add(circuit.Element{Name: "IDRIVE", Kind: circuit.CurrentSource, ACMag: 1}, "0", node(0))
	for i := 0; i < nw.N; i++ {
		b.Capacitor(fmt.Sprintf("C%d", i), node(i), "0", nw.C)
		b.Resistor(fmt.Sprintf("RG%d", i), node(i), "0", q/(wbar*nw.C))
	}
	for k, br := range nw.Branches {
		switch br.kind {
		case 'L':
			mid := fmt.Sprintf("m%d", k)
			b.Inductor(fmt.Sprintf("L%d", k), node(br.i), mid, br.v)
			b.Resistor(fmt.Sprintf("RL%d", k), mid, node(br.j), wbar*br.v/1e6)
		case 'Y':
			b.Gyrator(fmt.Sprintf("Y%d", k), node(br.i), "0", node(br.j), "0", br.v)
		}
	}
	return b.Build()
}

// jacobiEigen is the cyclic Jacobi method for a real symmetric matrix:
// eigenvalues and eigenvectors (columns), to round-off (Golub & Van Loan
// §8.5). Used for S = (K/C)^½ (n ≤ a few hundred).
func jacobiEigen(a0 [][]float64) ([]float64, [][]float64) {
	n := len(a0)
	a := square(n)
	v := square(n)
	for i := range a {
		copy(a[i], a0[i])
		v[i][i] = 1
	}
	for sweep := 0; sweep < 100; sweep++ {
		off := 0.0
		for i := 0; i < n; i++ {
			for j := i + 1; j < n; j++ {
				off += a[i][j] * a[i][j]
			}
		}
		if off < 1e-30*frob(a) {
			break
		}
		for p := 0; p < n; p++ {
			for q := p + 1; q < n; q++ {
				if a[p][q] == 0 {
					continue
				}
				theta := (a[q][q] - a[p][p]) / (2 * a[p][q])
				t := math.Copysign(1, theta) / (math.Abs(theta) + math.Sqrt(theta*theta+1))
				c := 1 / math.Sqrt(t*t+1)
				s := t * c
				for k := 0; k < n; k++ {
					akp, akq := a[k][p], a[k][q]
					a[k][p], a[k][q] = c*akp-s*akq, s*akp+c*akq
				}
				for k := 0; k < n; k++ {
					apk, aqk := a[p][k], a[q][k]
					a[p][k], a[q][k] = c*apk-s*aqk, s*apk+c*aqk
				}
				for k := 0; k < n; k++ {
					vkp, vkq := v[k][p], v[k][q]
					v[k][p], v[k][q] = c*vkp-s*vkq, s*vkp+c*vkq
				}
			}
		}
	}
	vals := make([]float64, n)
	for i := range vals {
		vals[i] = a[i][i]
	}
	return vals, v
}

func frob(a [][]float64) float64 {
	s := 0.0
	for i := range a {
		for j := range a[i] {
			s += a[i][j] * a[i][j]
		}
	}
	return s
}

// symEigenvalues returns the sorted eigenvalues of a real symmetric
// matrix: Householder reduction to tridiagonal form (Golub & Van Loan
// §8.3.1), then Sturm bisection (sturmCount, ladder.go).
func symEigenvalues(a0 [][]float64) []float64 {
	n := len(a0)
	a := square(n)
	for i := range a {
		copy(a[i], a0[i])
	}
	d, e := make([]float64, n), make([]float64, n-1)
	v, p, w := make([]float64, n), make([]float64, n), make([]float64, n)
	for k := 0; k < n-2; k++ {
		// Householder vector for column k below the diagonal.
		alpha := 0.0
		for i := k + 1; i < n; i++ {
			alpha += a[i][k] * a[i][k]
		}
		alpha = math.Sqrt(alpha)
		if alpha == 0 {
			e[k] = 0
			continue
		}
		if a[k+1][k] > 0 {
			alpha = -alpha
		}
		e[k] = alpha
		for i := range v {
			v[i] = 0
		}
		v[k+1] = a[k+1][k] - alpha
		for i := k + 2; i < n; i++ {
			v[i] = a[i][k]
		}
		vv := 0.0
		for i := k + 1; i < n; i++ {
			vv += v[i] * v[i]
		}
		if vv == 0 {
			continue
		}
		// A ← (I − 2vvᵀ/vv) A (I − 2vvᵀ/vv) on the trailing block.
		for i := k + 1; i < n; i++ {
			s := 0.0
			for j := k + 1; j < n; j++ {
				s += a[i][j] * v[j]
			}
			p[i] = 2 * s / vv
		}
		kk := 0.0
		for i := k + 1; i < n; i++ {
			kk += v[i] * p[i]
		}
		kk /= vv
		for i := k + 1; i < n; i++ {
			w[i] = p[i] - kk*v[i]
		}
		for i := k + 1; i < n; i++ {
			for j := k + 1; j < n; j++ {
				a[i][j] -= v[i]*w[j] + w[i]*v[j]
			}
		}
	}
	for i := 0; i < n; i++ {
		d[i] = a[i][i]
	}
	if n >= 2 {
		e[n-2] = a[n-1][n-2]
	}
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
	for k := 0; k < n; k++ {
		x0, x1 := lo, hi
		for x1-x0 > 4e-16*math.Max(math.Abs(x0), math.Abs(x1))+1e-300 {
			m := 0.5 * (x0 + x1)
			if sturmCount(d, e, m) > k {
				x1 = m
			} else {
				x0 = m
			}
		}
		out[k] = 0.5 * (x0 + x1)
	}
	return out
}

// gyratorTwin checks the circuit against the matrix: for a 6-node network
// with gyrators, each peak of |V(n0)| under kronspice AC (golden-section
// search around the predicted frequency) against Frequencies. Returns the
// worst relative offset.
func gyratorTwin() (float64, error) {
	nw := RandomNetwork(6, 0.6, 0.5, 7)
	c, err := nw.Circuit(1e5)
	if err != nil {
		return 0, err
	}
	mag := func(w float64) (float64, error) {
		f := w / (2 * math.Pi)
		r, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 1, FStart: f, FStop: f}, analysis.Options{})
		if err != nil {
			return 0, err
		}
		v, _ := r.NodeVoltage("n0")
		return cmplx.Abs(v[0]), nil
	}
	worst := 0.0
	for _, om := range nw.Frequencies() {
		a, b := om*(1-2e-4), om*(1+2e-4)
		const g = 0.6180339887498949
		x1, x2 := b-g*(b-a), a+g*(b-a)
		m1, err := mag(x1)
		if err != nil {
			return 0, err
		}
		m2, err := mag(x2)
		if err != nil {
			return 0, err
		}
		for b-a > 1e-12*b {
			if m1 < m2 {
				a, x1, m1 = x1, x2, m2
				x2 = a + g*(b-a)
				if m2, err = mag(x2); err != nil {
					return 0, err
				}
			} else {
				b, x2, m2 = x2, x1, m1
				x1 = b - g*(b-a)
				if m1, err = mag(x1); err != nil {
					return 0, err
				}
			}
		}
		worst = math.Max(worst, math.Abs(0.5*(a+b)-om)/om)
	}
	return worst, nil
}
