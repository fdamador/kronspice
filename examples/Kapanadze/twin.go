// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import "math"

const twinStep = 50e-9 // s

// Twin solves the pulser and the heavy wire without kronspice: the circuit's
// own differential equations by fixed-step Runge–Kutta, no matrix and no
// Newton iteration. It shares only the Design values. The cores follow the
// anhysteretic Langevin curve (no hysteresis loss), the gap is an ideal
// switch behind the arc, and there is no diode in the heavy wire. It returns
// the mean load and input power of the last cycles.
func (d Design) Twin(cycles, last int, h float64) (load, in float64) {
	const (
		iD  = iota // source current, from the gap's node back to the source
		vC1        // gap side less primary side
		iP         // through C1 into the primary
		iW         // heavy wire
		vC2
		i1 // load transformer, tank side
		i2 // load side
		eL // energies
		eS
		nx
	)
	type state [nx]float64
	r := d.NS / d.NP
	lb, rb := d.LB+d.LS(), d.RS+d.RB
	la, l2 := d.L2(), d.L2()/sq(d.Ratio)
	m := d.K * math.Sqrt(la*l2)
	det := la*l2 - m*m
	area := d.Ae * float64(d.Cores)
	w := 2 * math.Pi * mains
	// slope is dΛ/di of the primary at the magnetizing current.
	slope := func(im float64) float64 {
		x := d.NP * im / (d.Le * 60)
		g := 1.0/3 - x*x/15
		if ax := math.Abs(x); ax > 30 {
			g = 1 / (x * x)
		} else if ax > 1e-2 {
			sh := math.Sinh(x)
			g = 1/(x*x) - 1/(sh*sh)
		}
		return d.NP * d.NP * area / d.Le * (bSat*g/60 + mu0)
	}
	arc := func(i float64) float64 {
		v := 2 * d.U0 * i
		if a := math.Abs(i); a > 0.5 {
			v = math.Copysign(d.U0+(a-0.5)*10/9999.5, i)
		}
		return v + 0.02*i
	}
	diode := func(i float64) float64 { return 5*0.025852*math.Log1p(math.Max(i, 0)/1e-9) + 2*i }
	f := func(t float64, x state, shut bool) (y state) {
		vs := d.Peak() * math.Sin(w*t)
		gm := 1 / slope(x[iP]+r*x[iW])
		// The winding's voltage vm follows from im = iP + r·iW.
		heavy := -(2*d.RodR+d.RSec)*x[iW] - x[vC2]
		num, den := r*heavy/d.LW, gm+r*r/d.LW
		drive := vs - rb*x[iD] - diode(x[iD])
		var vm float64
		if shut {
			vh := arc(-(x[iP] + x[iD]))
			a := vh - x[vC1] - d.RP*x[iP]
			vm = (num + a/d.LP) / (den + 1/d.LP)
			y[iP] = (a - vm) / d.LP
			if x[iD] > 0 || vh+vs > 0 {
				y[iD] = (vh + drive) / lb
			}
		} else {
			// Source, choke, C1 and primary in series: iP = −iD.
			a := x[vC1] + d.RP*x[iP] + drive
			l := lb + d.LP
			vm = num / den
			if x[iD] > 0 || x[vC1]+vm+vs > 0 {
				vm = (num - a/l) / (den + 1/l)
				y[iD] = (a + vm) / l
				y[iP] = -y[iD]
			}
		}
		y[vC1] = x[iP] / d.C1
		y[iW] = (heavy - r*vm) / d.LW
		y[vC2] = (x[iW] - x[vC2]/d.RFe - x[i1]) / d.C2
		va, vb := x[vC2]-d.RW1*x[i1], -(d.RW2+d.RL)*x[i2]
		y[i1] = (l2*va - m*vb) / det
		y[i2] = (la*vb - m*va) / det
		y[eL] = d.RL * sq(x[i2])
		y[eS] = vs * x[iD]
		return y
	}
	add := func(x, y state, h float64) state {
		for i := range x {
			x[i] += h * y[i]
		}
		return x
	}
	perCycle := int(math.Round(1 / mains / h))
	h = 1 / mains / float64(perCycle)
	var x, from state
	was := false
	for n := 0; n < cycles*perCycle; n++ {
		if n == (cycles-last)*perCycle {
			from = x
		}
		t := float64(n) * h
		// The firing pulse falls over 0.1 ms and the gap opens half way.
		p := float64(n%perCycle) * h
		shut := p >= d.Fire && p < d.Fire+d.Burn+5e-5
		if was && !shut {
			x[iP] = -x[iD]
		}
		was = shut
		a := f(t, x, shut)
		b := f(t+h/2, add(x, a, h/2), shut)
		c := f(t+h/2, add(x, b, h/2), shut)
		e := f(t+h, add(x, c, h), shut)
		for i := range x {
			x[i] += h / 6 * (a[i] + 2*b[i] + 2*c[i] + e[i])
		}
		if x[iD] < 0 { // the source diode blocks
			x[iD] = 0
			if !shut {
				x[iP] = 0
			}
		}
	}
	T := float64(last) / mains
	return (x[eL] - from[eL]) / T, (x[eS] - from[eS]) / T
}
