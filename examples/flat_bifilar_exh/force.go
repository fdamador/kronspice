// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"

	"github.com/fdamador/kronspice/em"
)

// Vertical force on the coil. In a quasi-static field the coil can only
// push on the ground plane below it: the image currents repel it and the
// image charges attract it.

const (
	CopperDensity = 8960.0  // [kg/m³]
	Gravity       = 9.80665 // [m/s²]
	AlResistivity = 2.82e-8 // aluminium ground plate [Ω·m]
)

// Mass of the wire alone [kg].
func (c *Coil) Mass() float64 {
	if c.Tube != nil {
		return c.WireLength() * c.Tube.Area() * AlDensity
	}
	return c.WireLength() * math.Pi * WireRadius * WireRadius * CopperDensity
}

// Images holds the derivatives of the ring matrices with height, and the
// loss the coil's field makes in a thick aluminium ground plate.
type Images struct {
	c      *Coil
	dM, dP [][]float64
	plate  [][]float64 // plate[i][j]·J_i·J_j·R_s = heat [m/m], R_s the surface resistance
}

// NewImages computes them.
func NewImages(c *Coil) *Images {
	n := c.N()
	im := &Images{c: c, dM: square(n), dP: square(n), plate: square(n)}
	h := 2 * c.H
	e := 1e-4 * h
	for i, a := range c.R {
		for j, b := range c.R {
			im.dM[i][j] = -(em.MutualCircles(a, b, h+e) - em.MutualCircles(a, b, h-e)) / e
			im.dP[i][j] = -(ringPhi(a, b, h+e) - ringPhi(a, b, h-e)) / e
		}
	}
	c.plane(func(r, dr float64, v [][6]float64) {
		for i := range v {
			for j := range v {
				im.plate[i][j] += v[i][1] * v[j][1] / (em.Mu0 * em.Mu0) * 2 * math.Pi * r * dr
			}
		}
	})
	return im
}

// plane visits the ground plane from the axis to 60 m.
func (c *Coil) plane(f func(r, dr float64, v [][6]float64)) {
	step := math.Min(c.H, 0.5) / 20
	v := make([][6]float64, c.N())
	for r := step / 2; r < 60; {
		dr := step
		if r > OuterR+2 {
			dr = step * (r - OuterR - 1)
		}
		for i := range v {
			v[i] = ringG(c.R[i], r, -c.H, c.H)
		}
		f(r, dr, v)
		next := step
		if r+dr > OuterR+2 {
			next = step * math.Max(1, r+dr-OuterR-1)
		}
		r += (dr + next) / 2
	}
}

// Force is the upward force on the coil for real currents and charges:
// ½JᵀM′J from the currents, −½QᵀP′Q from the charges [N].
func (im *Images) Force(J, Q []float64) (mag, el float64) {
	return bilinear(J, im.dM, J) / 2, -bilinear(Q, im.dP, Q) / 2
}

// MeanForce is the cycle mean for an AC solution.
func (im *Images) MeanForce(p *Phasors) (mag, el float64) {
	jr, ji := parts(p.J)
	qr, qi := parts(p.Q)
	m1, e1 := im.Force(jr, qr)
	m2, e2 := im.Force(ji, qi)
	return (m1 + m2) / 2, (e1 + e2) / 2
}

// PlateLoss is the mean heat in a thick aluminium ground plate [W].
func (im *Images) PlateLoss(p *Phasors) float64 {
	rs := math.Sqrt(math.Pi * p.F * em.Mu0 * AlResistivity)
	jr, ji := parts(p.J)
	return rs * (bilinear(jr, im.plate, jr) + bilinear(ji, im.plate, ji)) / 2
}

// StressForce is the same force read from Maxwell's stress on the ground
// plane, ∫(B²/2μ0 − ε0E²/2) dA.
func (c *Coil) StressForce(J, Q []float64) (mag, el float64) {
	c.plane(func(r, dr float64, v [][6]float64) {
		b, e := 0.0, 0.0
		for i := range v {
			b += J[i] * v[i][1]
			e += Q[i] * v[i][5]
		}
		mag += b * b / (2 * em.Mu0) * 2 * math.Pi * r * dr
		el -= em.Eps0 * e * e / 2 * 2 * math.Pi * r * dr
	})
	return
}

// Radiation bounds the radiated power [W]: the coil's magnetic dipole in
// free space, η0k⁴|m|²/12π (the ground image cancels most of it), and the
// vertical electric dipole of the charge and its image over the plane.
func (c *Coil) Radiation(p *Phasors) (loop, charge float64) {
	k := 2 * math.Pi * p.F / em.SpeedOfLight
	eta := em.Mu0 * em.SpeedOfLight
	var m, q complex128
	for i, r := range c.R {
		m += p.J[i] * complex(math.Pi*r*r, 0)
		q += p.Q[i]
	}
	ab := func(z complex128) float64 { return sq(real(z)) + sq(imag(z)) }
	loop = eta * k * k * k * k * ab(m) / (12 * math.Pi)
	w := 2 * math.Pi * p.F
	charge = eta * k * k * w * w * ab(q) * sq(2*c.H) / (12 * math.Pi) / 2
	return
}

// SourceLimit is the source amplitude at which the strongest surface field
// of any turn reaches the corona inception field [V], and that turn.
func (c *Coil) SourceLimit(p *Phasors) (volts float64, turn int) {
	e := 0.0
	for i, q := range p.Q {
		if s := c.SurfaceField(i, math.Hypot(real(q), imag(q))); s > e {
			e, turn = s, i
		}
	}
	return CoronaField(c.A) / e, turn
}
