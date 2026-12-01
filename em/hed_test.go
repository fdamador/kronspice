// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package em

import (
	"math"
	"math/cmplx"
	"testing"

	"github.com/fdamador/kronspice/hyper/quat"
)

func qvAbs(v QVec) float64 { return math.Sqrt(QInner(v, v)) }

// TestHEDCrossSymplectic: the ordered product equals Giardino's eq. (4) in
// symplectic form, and A×A = β̄×β + 2iα×β j (eq. 3).
func TestHEDCrossSymplectic(t *testing.T) {
	cross := func(a, b [3]complex128) [3]complex128 {
		return [3]complex128{a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0]}
	}
	conj := func(a [3]complex128) [3]complex128 {
		return [3]complex128{cmplx.Conj(a[0]), cmplx.Conj(a[1]), cmplx.Conj(a[2])}
	}
	// X = X0 + X1 j with X0 = w + x i, X1 = y + z i.
	toQ := func(z0, z1 [3]complex128) QVec {
		var q QVec
		for n := 0; n < 3; n++ {
			q[n] = quat.Q{W: real(z0[n]), X: imag(z0[n]), Y: real(z1[n]), Z: imag(z1[n])}
		}
		return q
	}
	x0 := [3]complex128{1 + 2i, -0.5 + 0.3i, 0.7 - 1i}
	x1 := [3]complex128{0.2 - 0.4i, 1.1 + 0.6i, -0.9 + 0.1i}
	y0 := [3]complex128{-0.3 + 0.8i, 0.4 + 0.2i, 1.3 - 0.7i}
	y1 := [3]complex128{0.5 + 0.5i, -1.2 + 0.3i, 0.6 + 0.9i}
	got := QCross(toQ(x0, x1), toQ(y0, y1))
	a, b := cross(x0, y0), cross(x1, conj(y1))
	c, d := cross(x0, y1), cross(x1, conj(y0))
	var z0, z1 [3]complex128
	for n := 0; n < 3; n++ {
		z0[n], z1[n] = a[n]-b[n], c[n]+d[n]
	}
	want := toQ(z0, z1)
	for n := 0; n < 3; n++ {
		if got[n].Sub(want[n]).Abs() > 1e-14 {
			t.Errorf("component %d: %v vs %v", n, got[n], want[n])
		}
	}
	al := [3]float64{0.3, -1.2, 0.8}
	be := [3]complex128{1 - 0.5i, 0.2 + 0.7i, -0.4 + 0.1i}
	p := HEDPotential{Alpha: func(x [3]float64, t float64) [3]float64 { return al },
		Beta: func(x [3]float64, t float64) [3]complex128 { return be }}
	A := p.A([3]float64{}, 0)
	aa := QCross(A, A)
	ab := cross([3]complex128{complex(al[0], 0), complex(al[1], 0), complex(al[2], 0)}, be)
	bb := cross(conj(be), be)
	for n := 0; n < 3; n++ {
		w := quat.Q{W: real(bb[n]), X: imag(bb[n]), Y: real(2i * ab[n]), Z: imag(2i * ab[n])}
		if aa[n].Sub(w).Abs() > 1e-14 {
			t.Errorf("A×A component %d: %v, eq. 3 %v", n, aa[n], w)
		}
	}
}

// TestHEDMaxwellLimit: with β = 0, B = ∇×α and no magnetic sources.
func TestHEDMaxwellLimit(t *testing.T) {
	w := 2 * math.Pi * 3e8
	p := HEDPotential{
		Alpha: func(x [3]float64, t float64) [3]float64 {
			return [3]float64{x[1] * x[2] * math.Cos(w*t), x[0] * x[0], math.Sin(x[0]) * x[1]}
		},
		Phi: func(x [3]float64, t float64) float64 { return x[0] * x[1] * math.Sin(w*t) },
	}
	x := [3]float64{0.3, -0.7, 1.1}
	_, B := HEDFields(p, x, 0.2e-9, 1e-4)
	want := [3]float64{math.Sin(x[0]), x[1]*math.Cos(w*0.2e-9) - math.Cos(x[0])*x[1], 2*x[0] - x[2]*math.Cos(w*0.2e-9)}
	for n := 0; n < 3; n++ {
		if math.Abs(B[n].X-want[n]) > 1e-7 || math.Abs(B[n].W)+math.Abs(B[n].Y)+math.Abs(B[n].Z) > 1e-12 {
			t.Errorf("B[%d] = %v, curl α %g", n, B[n], want[n])
		}
	}
	s := HEDSourcesAt(p, x, 0.2e-9, 1e-3)
	if s.RhoM.Abs() > 1e-6 || qvAbs(s.JM) > 1e-6*hedC {
		t.Errorf("β = 0 has magnetic sources ρ_M %v, J_M %v", s.RhoM, s.JM)
	}
}

// TestHEDMonopole: α = a0 ẑ, β = b(0, x, 0) gives ∇·(A×A) = −2 a0 b k, a
// uniform magnetic charge density, whose flux through a cube equals
// 4π Q_M (eq. 12).
func TestHEDMonopole(t *testing.T) {
	a0, b := 0.7, 1.3
	p := HEDPotential{
		Alpha: func(x [3]float64, t float64) [3]float64 { return [3]float64{0, 0, a0} },
		Beta:  func(x [3]float64, t float64) [3]complex128 { return [3]complex128{0, complex(b*x[0], 0), 0} },
	}
	s := HEDSourcesAt(p, [3]float64{0.2, 0.1, -0.3}, 0, 1e-3)
	want := quat.Q{Z: -2 * a0 * b / (4 * math.Pi)}
	if s.RhoM.Sub(want).Abs() > 1e-8 {
		t.Errorf("ρ_M = %v, want %v", s.RhoM, want)
	}
	// Flux of B through a unit cube by Gauss–Legendre quadrature.
	xs, ws := gaussLegendre(8)
	var flux quat.Q
	for a := 0; a < 3; a++ {
		for side := -1.0; side <= 1; side += 2 {
			for i := range xs {
				for j := range xs {
					var x [3]float64
					x[a] = side / 2
					x[(a+1)%3], x[(a+2)%3] = xs[i]/2, xs[j]/2
					_, B := HEDFields(p, x, 0, 1e-4)
					flux = flux.Add(B[a].Scale(side * ws[i] * ws[j] / 4))
				}
			}
		}
	}
	if flux.Sub(want.Scale(4*math.Pi)).Abs() > 1e-8 {
		t.Errorf("∮B·dσ = %v, 4πQ_M = %v", flux, want.Scale(4*math.Pi))
	}
	t.Logf("HYPOTHETICAL: α = %g ẑ, β = %g(0, x, 0): ρ_M = %.6g k, cube flux %.6g k (4πQ_M %.6g)", a0, b, s.RhoM.Z, flux.Z, 4*math.Pi*want.Z)
}

// TestHEDContinuityEnergy: with a time-dependent β the magnetic continuity
// equation (17) holds and the energy theorem closes.
func TestHEDContinuityEnergy(t *testing.T) {
	w := 2 * math.Pi * 1e9
	p := HEDPotential{
		Alpha: func(x [3]float64, t float64) [3]float64 {
			return [3]float64{0.4 * x[1], math.Sin(x[2]) * math.Cos(w*t), 0.3 * x[0] * x[1]}
		},
		Beta: func(x [3]float64, t float64) [3]complex128 {
			return [3]complex128{complex(0.2*x[2], 0.1*x[1]) * complex(math.Cos(w*t), 0), complex(0.5*x[0], 0), complex(0, 0.3*x[0]*math.Sin(w*t))}
		},
		Phi: func(x [3]float64, t float64) float64 { return 0.2 * x[0] * x[2] * math.Sin(w*t) },
	}
	x, t0, h := [3]float64{0.4, -0.2, 0.6}, 0.13e-9, 2e-3
	// ∂ρ_M/∂t + ∇·J_M by differences of the computed sources.
	dt := h / hedC
	drho := HEDSourcesAt(p, x, t0+dt, h).RhoM.Sub(HEDSourcesAt(p, x, t0-dt, h).RhoM).Scale(1 / (2 * dt))
	var divJM quat.Q
	for a := 0; a < 3; a++ {
		jp, jm := HEDSourcesAt(p, shift(x, a, h), t0, h).JM, HEDSourcesAt(p, shift(x, a, -h), t0, h).JM
		divJM = divJM.Add(jp[a].Sub(jm[a]).Scale(1 / (2 * h)))
	}
	scale := drho.Abs() + divJM.Abs()
	if r := drho.Add(divJM).Abs() / scale; r > 1e-4 || scale == 0 {
		t.Errorf("continuity: ∂ρ_M/∂t %v + ∇·J_M %v (rel %.2g)", drho, divJM, r)
	}
	// ∂U/∂t + ∇·S + ⟨E,J⟩ + ⟨B,J_M⟩ = 0.
	u1, _ := HEDEnergy(p, x, t0+dt, h/2)
	u0, _ := HEDEnergy(p, x, t0-dt, h/2)
	dU := (u1 - u0) / (2 * dt)
	divS := 0.0
	for a := 0; a < 3; a++ {
		_, sp := HEDEnergy(p, shift(x, a, h), t0, h/2)
		_, sm := HEDEnergy(p, shift(x, a, -h), t0, h/2)
		divS += (sp[a] - sm[a]) / (2 * h)
	}
	E, B := HEDFields(p, x, t0, h/2)
	s := HEDSourcesAt(p, x, t0, h)
	work := QInner(E, s.J) + QInner(B, s.JM)
	if r := math.Abs(dU+divS+work) / (math.Abs(dU) + math.Abs(divS) + math.Abs(work)); r > 1e-4 {
		t.Errorf("energy theorem: ∂U/∂t %g + ∇·S %g + work %g (rel %.2g)", dU, divS, work, r)
	}
	t.Logf("HYPOTHETICAL: continuity defect %.2g, energy-theorem defect %.2g (relative, finite differences)",
		drho.Add(divJM).Abs()/scale, math.Abs(dU+divS+work)/(math.Abs(dU)+math.Abs(divS)+math.Abs(work)))
}
