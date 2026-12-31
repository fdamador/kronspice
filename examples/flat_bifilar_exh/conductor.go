// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"
	"sync"

	"github.com/fdamador/kronspice/em"
)

const (
	AlDensity = 2700.0 // [kg/m³]
	AlTemp    = 0.0039 // rise of aluminium's resistivity [1/K]
)

// Tube is a round aluminium conductor, solid when Wall = OD/2, lying in a
// flat array of equal currents at pitch P and height H above the plate.
// There the field is strong on the side of the plate and nearly nothing
// above, which crowds the current; the 10 AWG formula knows only the
// wire's own field.
type Tube struct {
	OD, Wall, P, H float64 // [m]
	Rho            float64 // resistivity, hot [Ω·m]
	mu             sync.Mutex
	memo           map[float64]float64
}

// Area of the metal [m²].
func (t *Tube) Area() float64 { return math.Pi * t.Wall * (t.OD - t.Wall) }

// Ohms is the resistance per metre at f in the array.
func (t *Tube) Ohms(f float64) float64 {
	if f <= 0 {
		return t.Rho / t.Area()
	}
	t.mu.Lock()
	defer t.mu.Unlock()
	if r, ok := t.memo[f]; ok {
		return r
	}
	delta := math.Sqrt(t.Rho / (math.Pi * f * em.Mu0))
	nr := min(8, max(2, int(math.Ceil(2.5*t.Wall/delta))+1))
	r, _ := arrayOhms(tubeCells(t.OD/2, t.Wall, nr, 40), t.P, t.H, t.Rho, f)
	if t.memo == nil {
		t.memo = map[float64]float64{}
	}
	t.memo[f] = r
	return r
}

// cell is one filament of a conductor's cross-section.
type cell struct{ x, y, area, gmr float64 }

func tubeCells(a, wall float64, nr, nt int) (cs []cell) {
	dr := wall / float64(nr)
	for i := 0; i < nr; i++ {
		r1 := a - float64(i)*dr
		r := r1 - dr/2
		w := 2 * math.Pi * r / float64(nt)
		for k := 0; k < nt; k++ {
			th := 2 * math.Pi * (float64(k) + 0.5) / float64(nt)
			cs = append(cs, cell{r * math.Sin(th), r * math.Cos(th), w * dr, 0.2235 * (w + dr)})
		}
	}
	return
}

// arrayOhms solves the current distribution over the cells of one conductor
// of an infinite flat array, pitch p, centres h above a perfectly
// conducting plate: ρJ + jωA = E in every cell, with the vector potential
// of a row of line currents, A = −(μ0I/4π)·ln(2cosh(2πy/p) − 2cos(2πx/p)),
// and of its image. It returns the resistance [Ω/m] and the mean lift for
// 1 A of amplitude [N/m].
func arrayOhms(cs []cell, p, h, rho, f float64) (ohms, lift float64) {
	n := len(cs)
	k := 2 * math.Pi / p
	pot := func(x, y float64) float64 {
		return -em.Mu0 / (4 * math.Pi) * math.Log(2*(math.Cosh(k*y)-math.Cos(k*x)))
	}
	z := make([][]complex128, n)
	for i, a := range cs {
		z[i] = make([]complex128, n+1)
		for j, b := range cs {
			A := pot(a.x-b.x, a.y-b.y)
			if i == j {
				A = pot(b.gmr, 0)
			}
			A -= pot(a.x-b.x, a.y+b.y+2*h)
			z[i][j] = complex(0, 2*math.Pi*f*A)
		}
		z[i][i] += complex(rho/a.area, 0)
		z[i][n] = 1
	}
	i := solveC(z)
	sum := complex(0, 0)
	for _, v := range i {
		sum += v
	}
	for a := range cs {
		for b := range cs { // attraction and repulsion of the images
			y := cs[a].y + cs[b].y + 2*h
			g := em.Mu0 / (2 * p) * math.Sinh(k*y) / (math.Cosh(k*y) - math.Cos(k*(cs[a].x-cs[b].x)))
			lift += real(i[a]*cmplx.Conj(i[b])) * g / 2
		}
	}
	return real(1 / sum), lift / sq(cmplx.Abs(sum))
}

// solveC solves the augmented system in place, partial pivoting.
func solveC(z [][]complex128) []complex128 {
	n := len(z)
	for k := range z {
		m := k
		for a := k + 1; a < n; a++ {
			if cmplx.Abs(z[a][k]) > cmplx.Abs(z[m][k]) {
				m = a
			}
		}
		z[k], z[m] = z[m], z[k]
		for a := k + 1; a < n; a++ {
			g := z[a][k] / z[k][k]
			for b := k + 1; b <= n; b++ {
				z[a][b] -= g * z[k][b]
			}
		}
	}
	x := make([]complex128, n)
	for k := n - 1; k >= 0; k-- {
		s := z[k][n]
		for b := k + 1; b < n; b++ {
			s -= z[k][b] * x[b]
		}
		x[k] = s / z[k][k]
	}
	return x
}
