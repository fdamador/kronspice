// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import "math"

// Drive says what pushes the plasma shell inward.
type Drive int

const (
	Pinch Drive = iota // the spark's current: pressure µ0I²/(8π²R²)
	Shock              // the spark's heat: hot gas between shell and wall
)

// Tube is a gas tube with a trapped axial field, squeezed by a spark.
type Tube struct {
	Gas      Gas
	Fill     float64 // cold fill pressure [Pa]
	R0, Rw   float64 // starting shell radius, return conductor radius [m]
	Len      float64 // [m]
	B0       float64 // trapped axial field [T]
	C, V0    float64 // bank [F], [V]
	Le, Re   float64 // leads [H], [Ω]
	T0       float64 // shell temperature after breakdown [K]
	Skin     float64 // share of the gas in the shell at the start
	Drive    Drive
	Gamma    float64 // of the spark-heated gas (Shock)
	Gap      float64 // starting cross-section of that gas over the tube's (Shock)
	Feed     float64 // time over which the spark heats that gas [s]; 0: at once (Shock)
	Ideal    bool    // no resistance anywhere: flux and current circuits lossless
	NoRad    bool
	EtaMul   float64 // factor on the resistivity, to test the result (0: 1)
	MaxCR    float64 // squeeze ratio R0/R at which the run stops (the shell taken to break up); 0: none
	After    float64 // follow the rebound this long [s]; 0: stop at the peak
	StepFrac float64 // time step as a share of the fastest time scale (0: 0.004)
}

// Bank is the stored energy [J].
func (t Tube) Bank() float64 { return 0.5 * t.C * t.V0 * t.V0 }

// L is the axial circuit's inductance with the shell at R.
func (t Tube) L(R float64) float64 { return t.Le + mu0*t.Len/(2*math.Pi)*math.Log(t.Rw/R) }

// GasMass is all the gas inside R0 [kg].
func (t Tube) GasMass() float64 { return t.Gas.Rho(t.Fill) * math.Pi * t.R0 * t.R0 * t.Len }

// state of the ODEs. e* are ledger integrals [J].
const (
	sV    = iota // bank voltage
	sLam         // flux linkage of the axial circuit
	sR           // shell radius
	sP           // radial momentum (negative inward)
	sPhi         // axial flux inside the shell
	sU           // shell internal energy
	sH           // energy of the spark-heated gas (Shock)
	eRe          // heat in the leads
	eOhm         // heat from the axial current in the shell
	eLeak        // heat from the circling current in the shell
	eRad         // light
	eSeed        // energy from the seed coil that holds B0 outside
	eIn          // energy the bank has fed into the hot gas (Shock with Feed)
	nState
)

// Point is one saved instant.
type Point struct {
	T, V, I, R, Vel, B, Temp, Z, Rp, Delta, Eta float64
	Phi                                         float64
}

// Result of a run.
type Result struct {
	Points   []Point
	Peak     Point   // at the largest axial field
	PeakI    float64 // largest current up to the peak field
	Trapped  float64 // flux kept at the peak, share
	Field    float64 // axial field energy inside at the peak [J]
	Seed0    float64 // the same at the start [J]
	Broke    bool    // reached MaxCR before stopping
	Residual float64 // energy books, share of the energy put in
	FWHM     float64 // time above half the peak field [s]
	End      [nState]float64
	Mass     float64
	VIdL     float64 // largest |I·dL/dt| [V]
}

type aux struct{ I, v, B, T, rho, delta, eta, Rp, M, z float64 }

func (t Tube) aux(y *[nState]float64, rmin float64) aux {
	var a aux
	R := y[sR]
	mg := t.GasMass()
	r := math.Min(rmin, R)
	a.M = mg * (t.Skin + (1-t.Skin)*(1-r*r/(t.R0*t.R0)))
	a.v = y[sP] / a.M
	a.I = y[sLam] / t.L(R)
	if t.Drive == Shock {
		a.I = 0
	}
	a.B = y[sPhi] / (math.Pi * R * R)
	// shell density from pressure balance with what squeezes it
	p := math.Max(mu0*a.I*a.I/(8*math.Pi*math.Pi*R*R), a.B*a.B/(2*mu0))
	if t.Drive == Shock {
		p = math.Max(p, t.hot(y))
	}
	r0 := t.Gas.Rho(t.Fill)
	thick := 2 * math.Pi * R * t.Len
	lo := math.Max(r0, a.M/(thick*R/2)) // never thicker than R/2
	a.rho = lo
	e := math.Max(y[sU], 0) / a.M
	for i := 0; i < 3; i++ {
		a.T = t.Gas.Temp(e, a.rho)
		z := t.Gas.Saha(a.T, a.rho)
		a.z = z
		a.rho = math.Max(lo, p*t.Gas.Mass/((1+z)*kB*a.T))
	}
	a.delta = a.M / (thick * a.rho)
	if !t.Ideal {
		a.eta = t.Gas.Eta(a.T, a.rho)
		if t.EtaMul > 0 {
			a.eta *= t.EtaMul
		}
		a.Rp = a.eta * t.Len / (2 * math.Pi * R * a.delta)
	}
	return a
}

// hot is the pressure of the spark-heated gas behind the shell.
func (t Tube) hot(y *[nState]float64) float64 {
	A := math.Pi * (t.R0*t.R0*(1+t.Gap) - y[sR]*y[sR])
	return (t.Gamma - 1) * y[sH] / (A * t.Len)
}

func (t Tube) deriv(tm float64, y *[nState]float64, rmin float64) (d [nState]float64, a aux) {
	a = t.aux(y, rmin)
	R, c := y[sR], 2*math.Pi*y[sR]
	var push float64
	if t.Drive == Pinch {
		re := t.Re
		if t.Ideal {
			re = 0
		}
		d[sV] = -a.I / t.C
		d[sLam] = y[sV] - (re+a.Rp)*a.I
		d[eRe] = re * a.I * a.I
		d[eOhm] = a.Rp * a.I * a.I
		push = mu0 * a.I * a.I / (8 * math.Pi * math.Pi * R * R)
	} else {
		push = t.hot(y)
		if t.Feed > 0 && tm < t.Feed {
			q := math.Sin(math.Pi * tm / t.Feed)
			d[eIn] = 2 * t.Bank() / t.Feed * q * q
		}
		d[sH] = d[eIn] + push*c*t.Len*a.v // less the work done on the shell (v < 0)
	}
	out := t.B0 * t.B0 / (2 * mu0)
	d[sR] = a.v
	d[sP] = c * t.Len * (a.B*a.B/(2*mu0) - out - push)
	K := (a.B - t.B0) / mu0
	leak := c * a.eta * K / a.delta // Wb/s through the shell
	d[sPhi] = -leak
	d[eLeak] = leak * K * t.Len
	d[eSeed] = -out*c*t.Len*a.v - leak*t.B0/mu0*t.Len
	if !t.NoRad {
		d[eRad] = t.Gas.Radiate(a.T, a.rho, a.M/a.rho, 2*c*t.Len)
	}
	sweep := 0.
	if R <= rmin && a.v < 0 {
		sweep = -t.GasMass() * (1 - t.Skin) * 2 * R * a.v / (t.R0 * t.R0)
	}
	d[sU] = d[eOhm] + d[eLeak] + 0.5*sweep*a.v*a.v - d[eRad]
	return d, a
}

func (t Tube) point(tm float64, y *[nState]float64, a aux) Point {
	return Point{T: tm, V: y[sV], I: a.I, R: y[sR], Vel: a.v, B: a.B, Temp: a.T, Z: a.z, Rp: a.Rp, Delta: a.delta, Eta: a.eta, Phi: y[sPhi]}
}

func (t Tube) total(y *[nState]float64, a aux) float64 {
	e := y[sU] + 0.5*a.M*a.v*a.v + y[sPhi]*y[sPhi]*t.Len/(2*mu0*math.Pi*y[sR]*y[sR]) + y[eRad] + y[eRe]
	if t.Drive == Pinch {
		return e + 0.5*t.C*y[sV]*y[sV] + 0.5*y[sLam]*a.I
	}
	return e + y[sH]
}

// Run integrates the squeeze (RK4) to the largest field, to break-up at
// MaxCR, or for After beyond the peak.
func (t Tube) Run() Result {
	var y [nState]float64
	y[sR] = t.R0
	y[sPhi] = t.B0 * math.Pi * t.R0 * t.R0
	m0 := t.GasMass() * t.Skin
	y[sU] = m0 * t.Gas.Energy(t.T0, t.Gas.Rho(t.Fill))
	if t.Drive == Pinch {
		y[sV] = t.V0
	} else if t.Feed == 0 {
		y[sH] = t.Bank()
	}
	frac := t.StepFrac
	if frac == 0 {
		frac = 0.004
	}
	rmin, tm := t.R0, 0.
	d, a := t.deriv(tm, &y, rmin)
	e0 := t.total(&y, a)
	res := Result{Seed0: t.B0 * t.B0 / (2 * mu0) * math.Pi * t.R0 * t.R0 * t.Len}
	tlc := math.Sqrt(t.L(t.R0) * t.C)
	for n := 0; n < 70000; n++ {
		p := t.point(tm, &y, a)
		res.Points = append(res.Points, p)
		res.VIdL = math.Max(res.VIdL, math.Abs(a.I*mu0*t.Len/(2*math.Pi*p.R)*a.v))
		if p.B >= res.Peak.B {
			res.Peak = p
			res.Trapped = p.Phi / (t.B0 * math.Pi * t.R0 * t.R0)
			res.Field = p.B * p.B / (2 * mu0) * math.Pi * p.R * p.R * t.Len
			res.End = y
			res.Mass = a.M
			in := e0 + y[eSeed] + y[eIn]
			res.Residual = math.Abs(t.total(&y, a)-in) / in
		}
		if t.MaxCR > 0 && t.R0/p.R >= t.MaxCR {
			res.Broke = true
			break
		}
		if a.v > 0 && n > 10 && (t.After == 0 && p.B < 0.999*res.Peak.B || tm > res.Peak.T+t.After && t.After > 0 || p.R > t.R0) {
			break
		}
		if tm > 6*tlc && t.Drive == Pinch || tm > 1e-3 || n > 60000 {
			break
		}
		h := frac * tlc
		if a.v != 0 {
			h = math.Min(h, frac*p.R/math.Abs(a.v))
		}
		if d[sP] != 0 {
			h = math.Min(h, frac*3*math.Sqrt(p.R*a.M/math.Abs(d[sP])))
		}
		if a.eta > 0 {
			h = math.Min(h, frac*25*mu0*a.delta*p.R/a.eta)
		}
		if d[sU] != 0 {
			h = math.Min(h, frac*12*math.Abs(y[sU]/d[sU]))
		}
		add := func(k *[nState]float64, s float64) (z [nState]float64) {
			for i := range z {
				z[i] = y[i] + s*k[i]
			}
			return
		}
		rm := func(z *[nState]float64) float64 { return math.Min(rmin, z[sR]) }
		k1 := d
		z := add(&k1, h/2)
		k2, _ := t.deriv(tm+h/2, &z, rm(&z))
		z = add(&k2, h/2)
		k3, _ := t.deriv(tm+h/2, &z, rm(&z))
		z = add(&k3, h)
		k4, _ := t.deriv(tm+h, &z, rm(&z))
		for i := range y {
			y[i] += h / 6 * (k1[i] + 2*k2[i] + 2*k3[i] + k4[i])
		}
		if !(y[sR] > 1e-6) || math.IsNaN(y[sU]) {
			break
		}
		rmin = math.Min(rmin, y[sR])
		tm += h
		d, a = t.deriv(tm, &y, rmin)
	}
	for _, p := range res.Points {
		if p.T <= res.Peak.T {
			res.PeakI = math.Max(res.PeakI, math.Abs(p.I))
		}
	}
	first, last := 0., 0.
	for _, p := range res.Points {
		if p.B >= res.Peak.B/2 {
			if first == 0 {
				first = p.T
			}
			last = p.T
		}
	}
	res.FWHM = last - first
	return res
}

// Balance is the field at which a lossless shell carrying I stands still:
// flux kept (B·R² = B0·R0²) and Bz = Bθ = µ0I/(2πR), so
// B = (µ0I/2π)²/(B0·R0²). Length does not enter.
func Balance(I, B0, R0 float64) (B, R float64) {
	k := mu0 * I / (2 * math.Pi)
	return k * k / (B0 * R0 * R0), B0 * R0 * R0 / k
}
