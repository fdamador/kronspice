// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package squeeze

import (
	"math"
	"math/cmplx"
)

// Column holds the ship's Tesla coil as the ship study has it (pull request
// 32, wide-floor column): 5 m tall, 0.25 m radius, 75.7 kHz quarter wave,
// 19.06 kΩ, 0.527 mT inside at 20 kW, resonance 0.38 kHz wide.
type Column struct{ Len, A, F, Z0, B, Width float64 }

// Ship is that coil.
var Ship = Column{Len: 5, A: 0.25, F: 75.7e3, Z0: 19.06e3, B: 0.527e-3, Width: 0.38e3}

// Shorted is a plasma column of radius b and conductivity sigma along the
// whole coil axis, seen from the coil.
type Shorted struct {
	Skin  float64 // skin depth in the plasma [m]
	Shift float64 // resonance shift, share of f
	Q     float64 // Q the circling plasma current alone would leave
	Raxis float64 // resistance of the plasma from foot to top [Ω]
	Short float64 // coil's wave impedance over that resistance
}

// Load solves the diffusion of a solenoid's field into the plasma column:
// mean field over applied field = 2J1(kb)/(kb·J0(kb)), k² = −jωµ0σ. The
// column fills (b/A)² of the bore, and the coil's inductance scales with the
// flux left; a quarter wave's frequency goes as 1/√L.
func (c Column) Load(b, sigma float64) Shorted {
	w := 2 * math.Pi * c.F
	k := cmplx.Sqrt(complex(0, -w*Mu0*sigma)) * complex(b, 0)
	j0, j1 := Bessel(k)
	m := 2 * j1 / (k * j0)
	l := 1 - complex(b*b/(c.A*c.A), 0)*(1-m)
	r := c.Len / (sigma * math.Pi * b * b)
	return Shorted{Skin: math.Sqrt(2 / (w * Mu0 * sigma)), Shift: 1/math.Sqrt(real(l)) - 1, Q: real(l) / math.Abs(imag(l)), Raxis: r, Short: c.Z0 / r}
}

// bessel is J0 and J1 by their power series (|z| below about 20).
func Bessel(z complex128) (j0, j1 complex128) {
	q := -z * z / 4
	t0, t1 := complex(1, 0), z/2
	for n := 1; n < 200; n++ {
		j0, j1 = j0+t0, j1+t1
		t0 *= q / complex(float64(n*n), 0)
		t1 *= q / complex(float64(n*(n+1)), 0)
	}
	return
}
