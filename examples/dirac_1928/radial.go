// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import "math"

const (
	alpha   = 1 / 137.035999177 // CODATA 2022
	mc2Hz   = 1.235589964e20    // electron m c²/h [Hz]
	fsQED   = 10969.05          // 2P3/2 − 2P1/2 [MHz], the QED value used by examples/dirac_qed
	lambMHz = 1057.845          // 2S1/2 − 2P1/2 [MHz], Lundeen & Pipkin 1981
)

// jet is a function of r with its first two derivatives.
type jet struct{ v, d, dd float64 }

func (a jet) mul(b jet) jet {
	return jet{a.v * b.v, a.d*b.v + a.v*b.d, a.dd*b.v + 2*a.d*b.d + a.v*b.dd}
}

func (a jet) pow(n float64) jet {
	f := math.Pow(a.v, n)
	g := n * f / a.v
	return jet{f, g * a.d, g*a.dd + (n-1)*g/a.v*a.d*a.d}
}

// eq27Defects substitutes χ = B^s χ1 into eq. (26) for a test function χ1 and
// a Coulomb V, divides by B^s, and compares with three forms of eq. (27).
// The common part (the bracket with (p0+V)² − m²c² and j(j+1)) cancels, so
// only the spin terms are compared, relative to their size:
//
//	printed:   s = −½ and + [b j/r − ½B″/B + ¼b²]      (b = B′/B = V′/Bh)
//	corrected: s = +½ and − [b j/r − ½B″/B + ¾b²]
//	flipped:   the printed (27) from (26) with + in front of its last term
//
// r in units of h/mc, V = α/r, B = p0 + V + 1 with p0 = 1.
func eq27Defects(r float64, j int) (printed, corrected, flipped float64) {
	jj := float64(j)
	V := jet{alpha / r, -alpha / (r * r), 2 * alpha / (r * r * r)}
	B := jet{2 + V.v, V.d, V.dd}
	b, q := B.d/B.v, B.dd/B.v
	e := math.Exp(-0.7 * r)
	chi1 := jet{r, 1, 0}.mul(jet{e, -0.7 * e, 0.49 * e}) // any smooth function
	spin := func(s, sign float64) float64 {              // (26) on B^s χ1, less the common part
		chi := B.pow(s).mul(chi1)
		full := chi.dd + 2/r*chi.d + sign*b*(chi.d+(jj+1)/r*chi.v)
		return full/math.Pow(B.v, s) - chi1.dd - 2/r*chi1.d
	}
	asPrinted := (b*jj/r - q/2 + b*b/4) * chi1.v
	asCorrect := -(b*jj/r - q/2 + 0.75*b*b) * chi1.v
	rel := func(a, c float64) float64 { return math.Abs(a-c) / math.Abs(c) }
	return rel(spin(-0.5, -1), asPrinted), rel(spin(0.5, -1), asCorrect), rel(spin(-0.5, 1), asPrinted)
}

// diracLevel is the exact Coulomb level (Gordon 1928, Darwin 1928), m c² = 1.
// j is Dirac's 1928 quantum number: any non-zero integer.
func diracLevel(n, j int) float64 {
	k := math.Abs(float64(j))
	d := float64(n) - k + math.Sqrt(k*k-alpha*alpha)
	return 1 / math.Sqrt(1+alpha*alpha/(d*d))
}

// gordonLevel is the exact Coulomb level of eq. (1), the Gordon–Klein equation.
func gordonLevel(n, l int) float64 {
	h := float64(l) + 0.5
	d := float64(n) - h + math.Sqrt(h*h-alpha*alpha)
	return 1 / math.Sqrt(1+alpha*alpha/(d*d))
}

// orbital returns l for the component χ of (26): j(j+1) = l(l+1).
func orbital(j int) int {
	if j > 0 {
		return j
	}
	return -j - 1
}

// spinShift is the first-order energy [m c²] of Dirac's correction (28)/(28'),
// −(j+1) e²/(2mc²r³) in the squared Hamiltonian, i.e. −(j+1)α/(4r³) in energy,
// with ⟨1/r³⟩ = α³/(n³ l(l+½)(l+1)). For l = 0 the 1/r³ form is zero; what is
// left of −½∂²V/∂r² − (1/r)∂V/∂r is −½∇²V, a point term at r = 0, returned
// as contact = α⁴/(2n³).
func spinShift(n, j int) (shift, contact float64) {
	l := float64(orbital(j))
	n3 := float64(n * n * n)
	a4 := math.Pow(alpha, 4)
	if l == 0 {
		return 0, a4 / (2 * n3)
	}
	return -float64(j+1) * a4 / (4 * n3 * l * (l + 0.5) * (l + 1)), 0
}

type levelRow struct {
	N, J, L          int
	TwoJ             int     // twice the total angular momentum, 2|j| − 1
	Gordon, Dirac    float64 // MHz above the common Bohr level's lowest-order value
	FirstOrder, Miss float64 // MHz: Gordon + (28), and its distance from Dirac without the contact term
	Contact          float64
}

// levels compares, for each n and j, Dirac's first approximation with the
// exact solution. Energies in MHz relative to 1 − α²/2n².
func levels(nmax int) (out []levelRow) {
	mhz := mc2Hz / 1e6
	for n := 1; n <= nmax; n++ {
		bohr := 1 - alpha*alpha/(2*float64(n*n))
		for j := -n; j < n; j++ {
			if j == 0 {
				continue
			}
			l := orbital(j)
			k := j
			if k < 0 {
				k = -k
			}
			s, c := spinShift(n, j)
			g := (gordonLevel(n, l) - bohr) * mhz
			d := (diracLevel(n, j) - bohr) * mhz
			out = append(out, levelRow{n, j, l, 2*k - 1, g, d, g + s*mhz, g + s*mhz - d, c * mhz})
		}
	}
	return
}

// stateCount returns the number of bound states of principal number n in
// Schrödinger's equation and in (14) after half are rejected, 2|j| for each j.
func stateCount(n int) (schrodinger, dirac int) {
	for j := -n; j < n; j++ {
		if j < 0 {
			dirac -= 2 * j
		} else {
			dirac += 2 * j
		}
	}
	return n * n, dirac
}

// negativeShare is the probability that an electron at rest, given a sudden
// momentum kick q [mc] by a potential e^{iqx}, is found among the solutions
// Dirac rejects: ½(1 − 1/√(1+q²)), from the matrices themselves.
func negativeShare(q float64) float64 {
	// H = ρ1σ3 q + ρ3; projector on negative energies ½(1 − H/E)
	h := rho[0].mul(sigma[2]).lin(complex(q, 0), rho[2], 1)
	e := math.Sqrt(1 + q*q)
	return real(one.lin(0.5, h, complex(-0.5/e, 0))[0][0])
}
