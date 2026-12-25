// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"encoding/json"
	"fmt"
	"io"
	"math"
	"math/cmplx"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
)

// A plasma ball as the load at the top of the Tesla column (user question,
// 2026-12-22): argon at 1 atm in a bulb, heated by one coil round it, the coil
// and a parallel capacitor making the load look like the column's Z0.
//
// The ball is a uniform conducting sphere at temperature T. Conductivity is
// Saha's equation with electron-atom and Spitzer collisions in series; the
// coil sees it through the sphere's magnetic polarizability (Landau & Lifshitz,
// Electrodynamics of Continuous Media §59). T follows
//
//	V·ρ·c_p·dT/dt = P_absorbed − P_wall − P_light.
//
// T moves over milliseconds and a cycle lasts 15 µs, so each temperature is an
// AC problem (kronspice). Sizes, gas gap, coil Q, the electron-atom cross
// section and the light loss are declared; the light loss is the least certain,
// so its effect is shown by a sweep.

const (
	kBoltz = 1.380649e-23
	qElec  = 1.602176634e-19
	mElec  = 9.1093837e-31
	hPl    = 6.62607015e-34
	mArgon = 6.6335e-26
	pAtm   = 101325.
	eIonAr = 15.76 * qElec // argon's ionization energy [J]
)

// argonNe returns electron and atom densities [1/m³] at 1 atm (Saha, first
// ionization, statistical weights 12:1).
func argonNe(T float64) (ne, na float64) {
	s := 12 * math.Pow(2*math.Pi*mElec*kBoltz*T/(hPl*hPl), 1.5) * math.Exp(-eIonAr/(kBoltz*T))
	n := pAtm / (kBoltz * T)
	ne = n / (1 + math.Sqrt(1+n/s))
	return ne, n - 2*ne
}

// argonSigma is the electrical conductivity [S/m].
func argonSigma(T float64) float64 {
	ne, na := argonNe(T)
	if ne < 1 {
		return 0
	}
	lD := math.Sqrt(pcEps0 * kBoltz * T / (ne * qElec * qElec))
	lam := 12 * math.Pi * ne * lD * lD * lD
	spitzer := 1.53e-2 * math.Pow(T, 1.5) / (0.5 * math.Log(1+lam*lam))
	q := 1e-20 * (0.3 + 3*kBoltz*T/qElec) // declared mean e-Ar cross section [m²]
	nu := 4. / 3 * math.Sqrt(8*kBoltz*T/(math.Pi*mElec)) * na * q
	atoms := ne * qElec * qElec / (mElec * nu)
	return 1 / (1/spitzer + 1/atoms)
}

// argonKappa is the thermal conductivity [W/(m·K)]: atoms plus electrons
// (Wiedemann-Franz with 1.5·(k/e)², declared).
func argonKappa(T float64) float64 {
	return 0.0177*math.Pow(T/300, 0.7) + 1.5*math.Pow(kBoltz/qElec, 2)*argonSigma(T)*T
}

// argonRhoCp is ρ·dh/dT [J/(m³·K)] at constant pressure, ionization included.
func argonRhoCp(T float64) float64 {
	h := func(T float64) float64 {
		ne, na := argonNe(T)
		x := ne / (ne + na)
		return (2.5*(1+x)*kBoltz*T + x*eIonAr) / mArgon
	}
	ne, na := argonNe(T)
	return (ne + na) * mArgon * (h(T*1.001) - h(T*0.999)) / (0.002 * T)
}

// PlasmaBall is the load: the ball, its coil and its capacitor.
type PlasmaBall struct {
	A     float64 // ball radius [m]
	Gap   float64 // cooler gas between ball and wall [m]
	Light float64 // light loss at 10,000 K [W/m³], scaled as ne²
	Wall  float64 // multiplier of the wall loss (gas flow)

	CoilR, CoilLen float64 // [m]
	QCoil          float64
	Turns          float64 // set by Match
	C              float64 // set by Match [F]
	T0             float64 // design temperature [K], set by Match

	F, Power float64
}

// DefaultPlasmaBall is a 20 cm ball for 20 kW.
func DefaultPlasmaBall(f float64) PlasmaBall {
	return PlasmaBall{A: 0.1, Gap: 0.02, Light: 2e8, Wall: 1, CoilR: 0.13, CoilLen: 0.2, QCoil: 300, F: f, Power: 20e3}
}

// Losses returns the wall and light losses [W].
func (p PlasmaBall) Losses(T float64) (wall, light float64) {
	s, n := 0., 200
	dT := (T - 500) / float64(n) // wall at 500 K
	for i := range n {
		s += argonKappa(500+(float64(i)+0.5)*dT) * dT
	}
	ne, _ := argonNe(T)
	ref, _ := argonNe(10000)
	return p.Wall * 4 * math.Pi * p.A * p.A * s / p.Gap, p.Light * ne * ne / (ref * ref) * p.vol()
}

func (p PlasmaBall) vol() float64 { return 4 * math.Pi / 3 * p.A * p.A * p.A }

// Reflected is the ball's impedance in series with its coil per turn² [Ω].
func (p PlasmaBall) Reflected(T float64) complex128 {
	w := 2 * math.Pi * p.F
	d := math.Sqrt(2 / (w * pcMu0 * argonSigma(T)))
	ka := complex(1, -1) * complex(p.A/d, 0) // e^{+jωt}
	var g complex128                         // 1 − 3/(ka)² + 3·cot(ka)/(ka)
	if cmplx.Abs(ka) < 0.05 {
		g = -ka * ka / 15
	} else {
		cot := cmplx.Cos(ka) / cmplx.Sin(ka)
		if imag(ka) < -20 {
			cot = 1i
		}
		g = 1 - 3/(ka*ka) + 3*cot/ka
	}
	// H at the centre per ampere-turn; mutual impedance by reciprocity
	h := 1 / math.Sqrt(p.CoilLen*p.CoilLen+4*p.CoilR*p.CoilR)
	return complex(0, w*pcMu0*h*h) * complex(-1.5*p.vol(), 0) * g
}

// branch returns the coil branch with the ball: series R of the coil, of the
// ball, and the net inductance.
func (p PlasmaBall) branch(T float64) (rc, rp, l float64) {
	w := 2 * math.Pi * p.F
	l0 := em.Nagaoka(p.CoilR, p.CoilLen, p.Turns)
	z := p.Reflected(T) * complex(p.Turns*p.Turns, 0)
	return w * l0 / p.QCoil, real(z), l0 + imag(z)/w
}

// Match finds the temperature the power holds and the turns and capacitor that
// make the load z0 there.
func (p *PlasmaBall) Match(z0 float64) {
	p.Turns = 1
	lo, hi := 3000., 14000.
	for range 80 {
		p.T0 = (lo + hi) / 2
		wl, li := p.Losses(p.T0)
		if rc, rp, _ := p.branch(p.T0); (wl+li)*(1+rc/rp) < p.Power {
			lo = p.T0
		} else {
			hi = p.T0
		}
	}
	rc, rp, l := p.branch(p.T0)
	w := 2 * math.Pi * p.F
	z2 := (rc+rp)*(rc+rp) + w*l*w*l
	p.Turns = math.Sqrt(z0 * (rc + rp) / z2) // R of the tank grows as turns²
	p.C = l / z2 / (p.Turns * p.Turns)
}

// BallPoint is the column at one ball temperature per volt of forward wave.
type BallPoint struct {
	T, Sigma   float64
	RBall      float64    // the ball's resistance seen by the coil [Ω]
	Gamma      complex128 `json:"-"`
	Refl       float64    // |Γ|, reflected over arriving wave
	Ball, In   float64    // power into the ball, and from the primary [W/V²]
	Mean, Down float64    // mean flow at mid-height (up positive), largest flow against it anywhere [W/V²]
	Lo, Hi     float64    // flow at mid-height between [W/V²]
	Zin        complex128 `json:"-"` // load on the primary [Ω]
}

// PlasmaColumn is the shielded column with the ball on top.
type PlasmaColumn struct {
	SwapColumn
	Ball   PlasmaBall
	Direct bool    // the ball wired straight to the top, no coil
	Down   bool    // primary at the top, ball at the foot
	FootT  float64 // a second ball lit beside the primary at this temperature [K]; 0: none
	VFwd   float64 // forward wave for the design power [V]
	CFloor float64 // floor capacitance [F]; 0: the 24 plates

	OffAt, OffFor float64 // primary interrupted [s], Thermal only
}

// DefaultPlasmaColumn is matched at 20 kW.
func DefaultPlasmaColumn() PlasmaColumn {
	return plasmaColumnOn(DefaultSwapColumn())
}

func plasmaColumnOn(s SwapColumn) PlasmaColumn {
	_, _, z0, _ := s.Line()
	c := PlasmaColumn{SwapColumn: s, Ball: DefaultPlasmaBall(s.Freq())}
	c.Ball.Match(z0)
	c.VFwd = math.Sqrt(2 * z0 * c.Ball.Power)
	return c
}

// At solves the column in kronspice with the ball at T, for a primary of EMF
// 2 V behind Z0 (1 V forward wave).
func (c PlasmaColumn) At(T float64) (BallPoint, error) {
	l1, c1, z0, _ := c.Line()
	l2, c2, _, _ := c.above().Line()
	dz := c.Len / float64(c.N)
	f := c.Ball.F
	nd := func(k int) string { return fmt.Sprintf("n%d", k) }
	b := circuit.NewBuilder("Tesla column with a plasma ball")
	drv, drvRef, top, ref := nd(0), "pl", nd(c.N), "0" // the ball sits between top and ref
	if c.Down {
		drv, drvRef, top, ref = top, ref, drv, drvRef
	}
	b.Add(circuit.Element{Name: "V1", Kind: circuit.VoltageSource, ACMag: 2}, "e", drvRef)
	b.Resistor("RS", "e", drv, z0)
	cf := c.CFloor
	if cf == 0 {
		cf = c.CPlates()
	}
	b.Capacitor("CB", "pl", "0", cf)
	b.Resistor("RB", "pl", "0", 1e9)
	for k := range c.N {
		l, cc := l1, c1
		if (float64(k)+0.5)*dz > c.Deck {
			l, cc = l2, c2
		}
		m := fmt.Sprintf("m%d", k)
		b.Resistor(fmt.Sprintf("R%d", k), nd(k), m, 2*math.Pi*f*l/c.Q*dz)
		b.Inductor(fmt.Sprintf("L%d", k), m, nd(k+1), l*dz)
		b.Capacitor(fmt.Sprintf("CA%d", k), nd(k), "0", cc*dz/2)
		b.Capacitor(fmt.Sprintf("CC%d", k), nd(k+1), "0", cc*dz/2)
	}
	p := BallPoint{T: T, Sigma: argonSigma(T)}
	if c.Direct {
		// electrodes across the ball: a cylinder of its radius and diameter
		p.RBall = 2 / (math.Pi * c.Ball.A * p.Sigma)
		b.Resistor("RP", top, ref, p.RBall)
	} else {
		rc, rp, l := c.Ball.branch(T)
		p.RBall = rp
		b.Capacitor("CT", top, ref, c.Ball.C)
		b.Inductor("LT", top, "t1", l)
		b.Resistor("RT", "t1", "t2", rc)
		b.Resistor("RP", "t2", ref, rp)
	}
	if c.FootT > 0 {
		rc, rp, l := c.Ball.branch(c.FootT)
		b.Capacitor("CT2", drv, drvRef, c.Ball.C)
		b.Inductor("LT2", drv, "s1", l)
		b.Resistor("RT2", "s1", drvRef, rc+rp)
	}
	ck, err := b.Build()
	if err != nil {
		return p, err
	}
	res, err := analysis.AC(ck, analysis.ACSpec{Variation: "lin", Points: 1, FStart: f, FStop: f}, analysis.Options{})
	if err != nil {
		return p, err
	}
	v := func(n string) complex128 {
		if n == "0" {
			return 0
		}
		x, _ := res.NodeVoltage(n)
		return x[0]
	}
	i := func(n string) complex128 {
		x, ok := res.ElementCurrent(n)
		if !ok {
			err = fmt.Errorf("no current in %s", n)
			return 0
		}
		return x[0]
	}
	ip := cmplx.Abs(i("RP"))
	p.Ball = ip * ip * p.RBall / 2
	p.Zin = (v(drv) - v(drvRef)) / i("RS")
	p.In = real((v(drv)-v(drvRef))*cmplx.Conj(i("RS"))) / 2
	last, sgn := fmt.Sprintf("L%d", c.N-1), 1.
	if c.Down {
		last, sgn = "L0", -1
	}
	for k := range c.N {
		vk, ik := (v(nd(k))+v(nd(k+1)))/2, i(fmt.Sprintf("L%d", k))
		mean, sw := real(vk*cmplx.Conj(ik))/2, cmplx.Abs(vk*ik)/2
		p.Down = math.Max(p.Down, sw-sgn*mean)
		if k == c.N/2 {
			p.Mean, p.Lo, p.Hi = mean, mean-sw, mean+sw
		}
	}
	zt := (v(top) - v(ref)) / i(last) * complex(sgn, 0)
	p.Gamma = (zt - complex(z0, 0)) / (zt + complex(z0, 0))
	p.Refl = cmplx.Abs(p.Gamma)
	return p, err
}

// BallTable is At over temperature, interpolated by the thermal run.
type BallTable []BallPoint

// Table solves the column from 5,000 to 12,000 K.
func (c PlasmaColumn) Table() (BallTable, error) {
	var t BallTable
	for T := 5000.; T <= 12001; T += 50 {
		p, err := c.At(T)
		if err != nil {
			return nil, err
		}
		t = append(t, p)
	}
	return t, nil
}

func (t BallTable) at(T float64) BallPoint {
	x := math.Min(math.Max((T-t[0].T)/(t[1].T-t[0].T), 0), float64(len(t)-1)-1e-9)
	i := int(x)
	u := x - float64(i)
	a, b := t[i], t[i+1]
	m := func(p, q float64) float64 { return p + u*(q-p) }
	return BallPoint{T: T, RBall: m(a.RBall, b.RBall), Refl: m(a.Refl, b.Refl), Ball: m(a.Ball, b.Ball), In: m(a.In, b.In),
		Mean: m(a.Mean, b.Mean), Down: m(a.Down, b.Down), Lo: m(a.Lo, b.Lo), Hi: m(a.Hi, b.Hi)}
}

// BallRun is a thermal run; flows are in watts.
type BallRun struct {
	Time, T, RBall, Refl     []float64
	Ball, Mean, Lo, Hi, Down []float64
	VFwd                     []float64
}

// Thermal integrates the ball's temperature from T0. wall(t) scales the wall
// loss. With control the primary's voltage is adjusted every step to hold the
// ball's resistance at its matched value (a PI loop, forward wave limited to
// 1.5 times the design's).
func (c PlasmaColumn) Thermal(tab BallTable, T0, stop float64, wall func(float64) float64, control bool) BallRun {
	const dt = 2e-5
	var r BallRun
	T, v, integ := T0, c.VFwd, 0.
	set := tab.at(c.Ball.T0).RBall
	for n := 0; float64(n)*dt <= stop; n++ {
		t := float64(n) * dt
		p := tab.at(T)
		if control {
			e := 1 - p.RBall/set
			if p.T < c.Ball.T0 {
				e = math.Abs(e)
			} else {
				e = -math.Abs(e)
			}
			u := 1 + 4*e + integ
			if u > 0.1 && u < 2.25 {
				integ += 800 * e * dt
			}
			v = c.VFwd * math.Sqrt(math.Min(math.Max(u, 0.1), 2.25))
		}
		on := v
		if t >= c.OffAt && t < c.OffAt+c.OffFor {
			on = 0
		}
		if n%25 == 0 {
			k := on * on
			r.Time = append(r.Time, t)
			r.T = append(r.T, T)
			r.RBall = append(r.RBall, p.RBall)
			r.Refl = append(r.Refl, p.Refl)
			r.Ball = append(r.Ball, k*p.Ball)
			r.Mean = append(r.Mean, k*p.Mean)
			r.Lo = append(r.Lo, k*p.Lo)
			r.Hi = append(r.Hi, k*p.Hi)
			r.Down = append(r.Down, k*p.Down)
			r.VFwd = append(r.VFwd, on)
		}
		b := c.Ball
		b.Wall *= wall(t)
		wl, li := b.Losses(T)
		T += dt * (on*on*p.Ball - wl - li) / (b.vol() * argonRhoCp(T))
		T = math.Max(T, 1000)
	}
	return r
}

// windy is the disturbance: 40 % more wall loss from 0.2 s, 40 % less from 0.4 s.
func windy(t float64) float64 {
	switch {
	case t < 0.2:
		return 1
	case t < 0.4:
		return 1.4
	}
	return 0.6
}

const (
	ballSeed = 6500. // the igniter leaves the gas at this temperature [K], declared
	ballStop = 0.6
)

// Threshold is the temperature above which the lit ball heats itself up at the
// design voltage, and below which it goes out [K].
func (c PlasmaColumn) Threshold(tab BallTable) float64 {
	lo, hi := 5000., c.Ball.T0
	for range 60 {
		T := (lo + hi) / 2
		if w, l := c.Ball.Losses(T); c.VFwd*c.VFwd*tab.at(T).Ball > w+l && T < c.Ball.T0-50 {
			hi = T
		} else {
			lo = T
		}
	}
	return lo
}

// Outage is the longest interruption of the primary [s] the ball survives.
func (c PlasmaColumn) Outage(tab BallTable) float64 {
	lo, hi := 0., 0.1
	c.OffAt = 0.01
	for range 12 {
		c.OffFor = (lo + hi) / 2
		r := c.Thermal(tab, c.Ball.T0, 0.2, func(float64) float64 { return 1 }, false)
		if r.T[len(r.T)-1] > 7000 {
			lo = c.OffFor
		} else {
			hi = c.OffFor
		}
	}
	return lo
}

// HeatUp is the energy [J] that brings the ball's volume from 300 K to T.
func (p PlasmaBall) HeatUp(T float64) (e float64) {
	const n = 2000
	for i := range n {
		e += p.vol() * argonRhoCp(300+(float64(i)+0.5)*(T-300)/n) * (T - 300) / n
	}
	return e
}

func ballLine(out io.Writer, r BallRun, i int) {
	fmt.Fprintf(out, "    %3.0f ms: %5.0f K, ball %5.1f Ω, takes %5.2f kW; reflected wave %4.1f %%; E×B flow at the deck %+.2f to %+.2f kW, mean %+.2f; worst downward anywhere %.2g kW; forward wave %.1f kV\n",
		r.Time[i]*1e3, r.T[i], r.RBall[i], r.Ball[i]/1e3, 100*r.Refl[i], r.Lo[i]/1e3, r.Hi[i]/1e3, r.Mean[i]/1e3, r.Down[i]/1e3, r.VFwd[i]/1e3)
}

func writePlasmaBall(out io.Writer) error {
	c := DefaultPlasmaColumn()
	b := c.Ball
	rc, rp, l := b.branch(b.T0)
	wl, li := b.Losses(b.T0)
	d := math.Sqrt(2 / (2 * math.Pi * b.F * pcMu0 * argonSigma(b.T0)))
	fmt.Fprintf(out, "Plasma ball as the load at the top: argon at 1 atm, %.0f cm across, %.3g kW, %.4g kHz\n", 200*b.A, b.Power/1e3, b.F/1e3)
	fmt.Fprintf(out, "  argon conductivity [S/m]:")
	for _, T := range []float64{5000, 6000, 7000, 8000, 9000, 10000, 12000, 15000} {
		fmt.Fprintf(out, " %.0f K %.3g;", T, argonSigma(T))
	}
	fmt.Fprintf(out, "\n  held at %.0f K: conductivity %.3g S/m, skin depth %.0f mm; wall takes %.3g kW, light %.3g kW; heat stored changes by %.3g J/K\n", b.T0, argonSigma(b.T0), d*1e3, wl/1e3, li/1e3, b.vol()*argonRhoCp(b.T0))
	fmt.Fprintf(out, "  matching: %.0f turns, %.0f cm radius, %.0f cm long, %.3g mH with the ball inside; ball %.3g Ω and coil %.3g Ω in series; %.3g pF across it\n", b.Turns, b.CoilR*100, b.CoilLen*100, l*1e3, rp, rc, b.C*1e12)
	fmt.Fprintf(out, "  column at %.3g kV; %.3g %% of the load power heats the coil's copper\n", c.VFwd/1e3, 100*rc/(rc+rp))
	tab, err := c.Table()
	if err != nil {
		return err
	}
	fmt.Fprintf(out, "\nload against the ball's temperature, forward wave %.3g kV\n", c.VFwd/1e3)
	for _, T := range []float64{6000, 6500, 7000, 7500, 8000, 8500, 9000, 10000} {
		p := tab.at(T)
		wl, li := b.Losses(T)
		k := c.VFwd * c.VFwd
		fmt.Fprintf(out, "  %5.0f K: ball %5.1f Ω, takes %5.2f kW, loses %5.2f kW; reflected wave %3.0f %%; flow at the deck %+.2f to %+.2f kW\n", T, p.RBall, k*p.Ball/1e3, (wl+li)/1e3, 100*p.Refl, k*p.Lo/1e3, k*p.Hi/1e3)
	}
	th := c.Threshold(tab)
	fmt.Fprintf(out, "  below %.0f K the ball goes out, above it heats itself to its working point; reaching it from 300 K takes %.0f J (losses on the way left out)\n", th, b.HeatUp(th))
	fmt.Fprintf(out, "  the lit ball survives an interruption of the primary of up to %.3g ms\n", c.Outage(tab)*1e3)
	for _, ctl := range []bool{false, true} {
		name := "primary's voltage fixed"
		if ctl {
			name = "primary's voltage controlled to hold the ball's resistance"
		}
		fmt.Fprintf(out, "\nlit at %.0f K; wall loss +40 %% from 200 ms, −40 %% from 400 ms; %s\n", ballSeed, name)
		r := c.Thermal(tab, ballSeed, ballStop, windy, ctl)
		for _, ms := range []float64{0, 10, 20, 40, 199, 205, 220, 399, 405, 420, 599} {
			ballLine(out, r, int(ms/0.5))
		}
	}
	e := c
	e.Direct = true
	p, err := e.At(b.T0)
	if err != nil {
		return err
	}
	k := c.VFwd * c.VFwd
	fmt.Fprintf(out, "\nthe same ball wired straight to the top, no coil: %.2g Ω, reflected wave %.4g %%, takes %.3g W; flow at the deck %+.2f to %+.2f kW, mean %+.2f\n", p.RBall, 100*p.Refl, k*p.Ball, k*p.Lo/1e3, k*p.Hi/1e3, k*p.Mean/1e3)
	fmt.Fprintf(out, "\nlight loss is uncertain: rematched for each value, fixed voltage, end of the same run\n")
	for _, x := range []float64{0.2, 1, 5} {
		e := c
		e.Ball = DefaultPlasmaBall(b.F)
		e.Ball.Light *= x
		_, _, z0, _ := e.Line()
		e.Ball.Match(z0)
		tb, err := e.Table()
		if err != nil {
			return err
		}
		for _, ctl := range []bool{false, true} {
			r := e.Thermal(tb, ballSeed, ballStop, windy, ctl)
			worst := 0.
			for i, t := range r.Time {
				if t > 0.1 {
					worst = math.Max(worst, r.Down[i])
				}
			}
			fmt.Fprintf(out, "  light ×%.1f, control %t: design %.0f K, %.0f turns; end %.0f K, mean flow %.2f kW; worst downward after 100 ms %.2g kW\n", x, ctl, e.Ball.T0, e.Ball.Turns, r.T[len(r.T)-1], r.Mean[len(r.T)-1]/1e3, worst/1e3)
		}
	}
	return writeBallShip(out)
}

// writeBallShip gives the whole design at 20 kW: turns, current, fields, the
// ball on the switched quartz layers, and the same column in a wider hull.
func writeBallShip(out io.Writer) error {
	if err := ballShip(out, DefaultLayeredColumn()); err != nil {
		return err
	}
	s := DefaultSwapColumn()
	_, _, z0, _ := s.Line()
	g := s.inHull(wideHull)
	fmt.Fprintf(out, "  hull %.3g m from the axis below the deck instead of %.3g m: %.0f turns there keep %.4g Ω, and the quarter wave moves to %.4g kHz\n", wideHull, s.Hull, g.Turns/s.Len*s.Deck, z0, g.Freq()/1e3)
	return nil
}

// ballShip gives the design's numbers on the floor and in the hull of q.
func ballShip(out io.Writer, q LayeredColumn) error {
	c := plasmaColumnOn(q.SwapColumn)
	_, _, z0, _ := c.Line()
	i := c.VFwd / z0
	lo, up := c.Turns/c.Len*c.Deck, c.above().Turns/c.Len*(c.Len-c.Deck)
	w := 2 * math.Pi * c.Ball.F
	fmt.Fprintf(out, "\nthe whole design at %.3g kW\n", c.Ball.Power/1e3)
	fmt.Fprintf(out, "  column: %.0f turns below the deck, %.0f above; %.0f m of wire; %.3g A peak, %.3g kV peak, %.4g Ω\n", lo, up, 2*math.Pi*c.A*(lo+up), i, c.VFwd/1e3, z0)
	fmt.Fprintf(out, "  B along the axis inside: %.3g mT below the deck, %.3g mT above; circling %.3g µT at the wire, %.3g µT at 1 m\n",
		pcMu0*lo/c.Deck*i*1e3, pcMu0*up/(c.Len-c.Deck)*i*1e3, pcMu0*i/(2*math.Pi*c.A)*1e6, pcMu0*i/(2*math.Pi)*1e6)
	fmt.Fprintf(out, "  E at the winding: %.3g kV/m below the deck, %.3g kV/m in the sleeve\n",
		c.VFwd/(c.A*math.Log(c.Hull/c.A))/1e3, c.VFwd/(c.A*math.Log(c.Sleeve/c.A))/1e3)
	k := c.VFwd * c.VFwd
	for _, s := range []LayerSetting{{Name: "all 13 switches closed"}, {Name: "S-15 alone", On: []string{"S-15"}}} {
		c.CFloor = q.CFloor(s)
		p, err := c.At(c.Ball.T0)
		if err != nil {
			return err
		}
		fmt.Fprintf(out, "  quartz layers, %s: %.4g nF, %.3g kV on them; reflected wave %.2g %%; primary puts in %.4g kW, ball takes %.4g kW; flow at the deck %+.3f to %+.2f kW, mean %+.2f\n",
			s.Name, c.CFloor*1e9, i/(w*c.CFloor)/1e3, 100*p.Refl, k*p.In/1e3, k*p.Ball/1e3, k*p.Lo/1e3, k*p.Hi/1e3, k*p.Mean/1e3)
	}
	return nil
}

// inHull is the column in a hull r from the axis below the deck, with the pitch
// there that keeps the natural impedance.
func (s SwapColumn) inHull(r float64) SwapColumn {
	_, _, z0, _ := s.Line()
	g := s
	g.Hull = r
	a, b := s.Turns/10, 10*s.Turns
	for range 80 {
		g.Turns = (a + b) / 2
		if _, _, z, _ := g.Line(); z < z0 {
			a = g.Turns
		} else {
			b = g.Turns
		}
	}
	return g
}

// wideHull is the skirt's mean radius when the cutaway drawing's proportions
// are scaled to the 5 m column [m].
const wideHull = 4.9

// writePlasmaBallJSON writes the runs for viz/plasmaball_diagram.py.
func writePlasmaBallJSON(out io.Writer) error {
	c := DefaultPlasmaColumn()
	tab, err := c.Table()
	if err != nil {
		return err
	}
	d := c
	d.Direct = true
	p, err := d.At(c.Ball.T0)
	if err != nil {
		return err
	}
	k := c.VFwd * c.VFwd
	return json.NewEncoder(out).Encode(map[string]any{
		"fixed":   c.Thermal(tab, ballSeed, ballStop, windy, false),
		"control": c.Thermal(tab, ballSeed, ballStop, windy, true),
		"direct":  []float64{k * p.Lo, k * p.Hi, k * p.Mean},
		"f":       c.Ball.F, "t0": c.Ball.T0, "table": tab, "v": c.VFwd,
	})
}
