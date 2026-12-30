// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"

	"github.com/fdamador/kronspice/circuit"
)

// Hydrogen with a lighter electron, in Kron's radial network (Phys. Rev. 67,
// 39, 1945; the dual form of examples/light_hydrogen): −u″/2m − u/r = E·u in
// atomic units, m the electron mass in units of its real value. The box is
// the same for every mass, so nothing is scaled by hand. The nucleus is held
// fixed.
type Atom struct {
	M, H, Box float64
}

func (a Atom) n() int { return int(math.Round(a.Box/a.H)) - 1 }

func (a Atom) diag(i int) float64 {
	return 1/(a.M*a.H*a.H) - 1/(float64(i+1)*a.H)
}

// Ground returns the lowest energy [Ha] (Sturm count, bisection) and the
// mean radius [bohr] (inverse iteration).
func (a Atom) Ground() (e, r float64) {
	n, o := a.n(), -1/(2*a.M*a.H*a.H)
	below := func(x float64) bool {
		d := 1.0
		for i := 0; i < n; i++ {
			if i == 0 {
				d = a.diag(0) - x
			} else {
				d = a.diag(i) - x - o*o/d
			}
			if d < 0 {
				return true
			}
		}
		return false
	}
	lo, hi := -2.0, 2+10/(a.M*a.Box*a.Box)
	for i := 0; i < 100; i++ {
		m := (lo + hi) / 2
		if below(m) {
			hi = m
		} else {
			lo = m
		}
	}
	e = (lo + hi) / 2
	u, c, d := make([]float64, n), make([]float64, n), make([]float64, n)
	for i := range u {
		u[i] = 1
	}
	x := e - 1e-9*math.Max(math.Abs(e), 1e-3)
	for it := 0; it < 6; it++ {
		for i := 0; i < n; i++ {
			p := a.diag(i) - x
			q := u[i]
			if i > 0 {
				p -= o * c[i-1]
				q -= o * d[i-1]
			}
			c[i], d[i] = o/p, q/p
		}
		s := 0.0
		for i := n - 1; i >= 0; i-- {
			u[i] = d[i]
			if i < n-1 {
				u[i] -= c[i] * u[i+1]
			}
			s += u[i] * u[i]
		}
		s = 1 / math.Sqrt(s)
		for i := range u {
			u[i] *= s
		}
	}
	for i := range u {
		r += u[i] * u[i] * float64(i+1) * a.H
	}
	return e, r
}

// Build is the network for kronspice: each state a resonance at
// ω² = 1/(E + V0), the ground state the highest.
func (a Atom) Build() (*circuit.Circuit, string, float64, error) {
	n := a.n()
	v0 := 1/a.H + 1
	b := circuit.NewBuilder("Kron radial network, electron mass scaled")
	node := func(i int) string {
		if i < 0 || i >= n {
			return "0"
		}
		return "n" + fmt.Sprint(i)
	}
	cs := 1 / (2 * a.M * a.H * a.H)
	for i := 0; i < n; i++ {
		id := fmt.Sprint(i)
		b.Inductor("LB"+id, node(i), "0", 1)
		b.Capacitor("CV"+id, node(i), "0", v0-1/(float64(i+1)*a.H))
		b.Capacitor("CS"+id, node(i), node(i+1), cs)
	}
	b.Capacitor("CS0G", "n0", "0", cs)
	drive := node(int(1/a.H) - 1)
	b.Add(circuit.Element{Name: "IS", Kind: circuit.CurrentSource, ACMag: 1}, "0", drive)
	c, err := b.BuildTransient()
	return c, drive, v0, err
}

// Circuit returns the ground state [Ha] from the network's highest resonance.
func (a Atom) Circuit() (float64, error) {
	c, d, v0, err := a.Build()
	if err != nil {
		return 0, err
	}
	f := func(e float64) float64 { return 1 / math.Sqrt(e+v0) / (2 * math.Pi) }
	r, err := Resonances(c, d, f(0), f(-0.7*a.M), 60)
	if err != nil {
		return 0, err
	}
	if len(r) == 0 {
		return 0, fmt.Errorf("no resonance")
	}
	w := 2 * math.Pi * r[len(r)-1]
	return 1/(w*w) - v0, nil
}
