// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import "math"

// The twin solves the same holder without kronspice: one magnetic loop
// equation, its own Jiles–Atherton integration (RK4), backward Euler, and a
// bulb whose filament heats up, which the circuit's fixed resistor cannot.

// Filament is a tungsten wire that loses heat by radiation only.
type Filament struct {
	V, I, THot float64 // rating
	C          float64 // heat capacity, J/K
}

// RadioBulb is the blue-bead #44, 6.3 V 0.25 A, taken to run at 2200 K. The
// wire's size follows from its resistance and its radiation at the rating
// (tungsten: 62 µΩ·cm and emissivity 0.28 at 2200 K; 19,250 kg/m³, 155 J/kg/K).
// A coiled filament shades itself, so its true heat capacity is a little higher.
func RadioBulb() Filament {
	f := Filament{V: 6.3, I: 0.25, THot: 2200}
	const rho, eps, sb = 62e-8, 0.28, 5.670374e-8
	area := f.V * f.I / (eps * sb * math.Pow(f.THot, 4)) // πdL
	lod := f.V / f.I * math.Pi / 4 / rho                 // L/d²
	d := math.Cbrt(area / math.Pi / lod)
	f.C = 19250 * 155 * math.Pi / 4 * d * d * (lod * d * d)
	return f
}

// Ohms is the resistance at T: tungsten's follows T^1.2.
func (f Filament) Ohms(T float64) float64 { return f.V / f.I * math.Pow(T/f.THot, 1.2) }

// Radiates is the radiated power: T⁴ with an emissivity rising about as T.
func (f Filament) Radiates(T float64) float64 {
	return f.V * f.I * (math.Pow(T, 5) - math.Pow(293, 5)) / math.Pow(f.THot, 5)
}

type steelState struct{ h, m, mi float64 }

func (s Steel) slope(h, m, mi, dir float64) (float64, float64) {
	x := (h + s.Alpha*m) / s.A
	l, dl := x/3, 1.0/3
	if math.Abs(x) > 1e-3 {
		l, dl = 1/math.Tanh(x)-1/x, 1/(x*x)-1/math.Pow(math.Sinh(x), 2)
	}
	irr := 0.0
	if d := s.Ms*l - mi; dir*d > 0 {
		irr = dir * d / s.K
	}
	chi := (1-s.C)*irr + s.C*s.Ms/s.A*dl
	return chi / (1 - s.Alpha*chi), irr / (1 - s.Alpha*chi)
}

func (s Steel) to(o steelState, h1 float64) steelState {
	dir := math.Copysign(1, h1-o.h)
	n := int(math.Abs(h1-o.h)/(s.A/20)) + 1
	n = min(n, 1000) // reached only by trial values far from the solution
	d := (h1 - o.h) / float64(n)
	for ; n > 0; n-- {
		a1, b1 := s.slope(o.h, o.m, o.mi, dir)
		a2, b2 := s.slope(o.h+d/2, o.m+d/2*a1, o.mi+d/2*b1, dir)
		a3, b3 := s.slope(o.h+d/2, o.m+d/2*a2, o.mi+d/2*b2, dir)
		a4, b4 := s.slope(o.h+d, o.m+d*a3, o.mi+d*b3, dir)
		o.m += d / 6 * (a1 + 2*a2 + 2*a3 + a4)
		o.mi += d / 6 * (b1 + 2*b2 + 2*b3 + b4)
		o.h += d
	}
	return o
}

// root solves the rising function f(x) = 0 from a guess, by bracketing and
// the Illinois rule.
func root(f func(float64) float64, x, step, tol float64) float64 {
	a, fa := x, f(x)
	if fa == 0 {
		return a
	}
	b, fb := a, fa
	for k := 0; k < 80 && fa*fb > 0; k++ {
		a, fa = b, fb
		b -= math.Copysign(step, fa)
		fb = f(b)
		step *= 2
	}
	for k := 0; k < 100 && math.Abs(b-a) > tol; k++ {
		c := b - fb*(b-a)/(fb-fa)
		fc := f(c)
		if fc == 0 || math.Abs(c-b) < tol { // the far end of the bracket may never move
			return c
		}
		if fc*fb < 0 {
			a, fa = b, fb
		} else {
			fa /= 2
		}
		b, fb = c, fc
	}
	return b
}

// TwinRun holds the twin's series.
type TwinRun struct {
	T, B, I, V, Temp []float64
	Bulb             float64 // energy into the bulb, J
}

// Twin runs the script with fixed bulb resistance (f nil) or a filament. dt
// is the step around the switching and the moves; it stretches to 50·dt.
func (h Holder) Twin(s Script, dt float64, f *Filament) *TwinRun {
	r, n, rc := &TwinRun{}, h.Turns(), h.Ohms()
	var su, sk steelState
	sc := h.Scale(s)
	phi, T := 0.0, 293.0
	on := func(w [][2]float64, t float64) bool {
		for _, x := range w {
			if t > x[0]+5e-5 && t <= x[1]+5e-5 {
				return true
			}
		}
		return false
	}
	var ev []float64
	for _, w := range append(append([][2]float64{}, s.Battery...), s.Bulb...) {
		ev = append(ev, w[0], w[1])
	}
	for _, m := range s.Moves {
		ev = append(ev, m.T)
	}
	for t := 0.0; t < s.Stop; {
		d := 50 * dt
		for _, e := range ev {
			if t >= e-1e-12 && t < e+(h.GOpen-h.G0)/h.Speed+0.1 {
				d = math.Min(d, math.Max(dt/50, math.Min(dt, (t-e)/20)))
			} else if t < e {
				d = math.Min(d, e-t)
			}
		}
		d = math.Max(d, 1e-9)
		t += d
		pg := mu0 * h.Au / (2 * h.G0) * pwl(sc, t)
		v, R := 0.0, 1e12
		if on(s.Battery, t) {
			v, R = h.VB, rc+h.RB
		} else if on(s.Bulb, t) {
			R = rc + h.RL
			if f != nil {
				R = rc + f.Ohms(T)
			}
		}
		var ic float64
		// Φ is the unknown's image: H in the U gives Φ, the coil and eddy
		// currents follow from dΦ/dt, and what is left of the MMF, F, drives
		// the leakage and the bar with its joints.
		solve := func(hu float64) (res, p float64, nk steelState) {
			o := h.U.to(su, hu)
			p = mu0 * (o.h + o.m) * h.Au
			dp := (p - phi) / d
			ic = (v - n*dp) / R
			F := n*ic - nRef*nRef*dp/h.REddy(h.Lu) - hu*h.Lu
			g := func(hk float64) float64 {
				q := h.Bar.to(sk, hk)
				return mu0*(q.h+q.m)*h.Ak - (F-hk*h.Lk)*pg
			}
			hk := root(g, sk.h, 1, 1e-7)
			nk = h.Bar.to(sk, hk)
			return p - F*h.PL - (F-hk*h.Lk)*pg, p, nk
		}
		hu := root(func(x float64) float64 { y, _, _ := solve(x); return y }, su.h, math.Min(5, 200*d), 1e-7)
		_, p, nk := solve(hu)
		su, sk, phi = h.U.to(su, hu), nk, p
		ib := 0.0
		if v == 0 && R < 1e11 {
			ib = ic
			pw := ib * ib * (R - rc)
			r.Bulb += pw * d
			if f != nil {
				T += d * (pw - f.Radiates(T)) / f.C
			}
		} else if f != nil {
			T -= math.Min(T-293, d*f.Radiates(T)/f.C)
		}
		r.T, r.B, r.I = append(r.T, t), append(r.B, phi/h.Au), append(r.I, ib)
		r.V, r.Temp = append(r.V, ib*(R-rc)), append(r.Temp, T)
	}
	return r
}

// Peaks returns the largest bulb current and filament temperature.
func (r *TwinRun) Peaks() (i, temp float64) {
	for k := range r.T {
		i, temp = math.Max(i, math.Abs(r.I[k])), math.Max(temp, r.Temp[k])
	}
	return
}
