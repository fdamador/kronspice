// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"encoding/json"
	"fmt"
	"io"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/exchange"
	"github.com/fdamador/kronspice/material"
)

// The top floor plate as the disc of Tesla's unipolar dynamo (user,
// 2026-12-23; N. Tesla, "Notes on a Unipolar Dynamo," The Electrical Engineer,
// 2 Sept. 1891, pp. 258–260, Fig. 4). A study beside the design, which keeps
// its flat, fixed plates.
//
// The plate turns at ω, cut into spiral arms of N turns between shaft and rim.
// Contacts at both let a steady current I run out through the arms and back
// through the hull skin. The arms' ring current makes an axial field; turning
// in it, the arms get the EMF ω·∫B_z·r dr = ω·K·I with K = (flux through the
// plate per ampere)/2π, and the shaft feels the torque K·I² against it. The
// circuit is the series dynamo
//
//	L·dI/dt = (ω·K − R)·I + e,   J·dω/dt = T − K·I²
//
// with e the EMF in the outside (Earth's) field. It starts itself above
// ω0 = R/K, and only if the arms lead outward, bending the way the plate turns.
// No iron: the hull is taken as nonmagnetic. Left out: skin currents of the
// hull that slow the build-up, the bending of the arms, heating of the metal.
//
// Declared: aluminium 5 mm thick, 1 µΩ a contact (liquid metal), 20 kW.

const (
	earthB      = 50e-6  // vertical field on the ground [T]
	plateHeight = 0.0843 // over the hull skin: three quartz layers [m]
	brushV      = 0.3    // drop of a metal–graphite brush, declared [V]
	alYield     = 276e6  // 6061-T6 [Pa]
	airRho      = 1.2
	airNu       = 1.5e-5
	alDens      = 2700.
	alPoiss     = 0.33
	earthRad    = 6.371e6
)

// PlateDynamo is one turning plate, or two turning opposite ways joined at the
// rims (Tesla's belt).
type PlateDynamo struct {
	Turns   float64 // of each arm; + leads outward in the positive sense of rotation
	Thick   float64 // [m]
	Contact float64 // each [Ω]
	Pair    bool    // a second plate, turned the other way with its own arms
	M       int     // radial cells
}

// DefaultPlateDynamo has the turns that start slowest.
func DefaultPlateDynamo() PlateDynamo {
	d := PlateDynamo{Thick: 5e-3, Contact: 1e-6, M: 120}
	d.Turns = d.BestTurns()
	return d
}

const plateEdge = floorRadius - rimGap

func (d PlateDynamo) rings() []ring { return strips(armStart, 0, plateEdge, 0, d.M) }

// flux is what one ampere sends up through the circle of radius r at height z,
// from one plate [Wb/A].
func (d PlateDynamo) flux(r, z float64) (f float64) {
	n := d.Turns / float64(d.M)
	for _, g := range d.rings() {
		f += n * mutual(ring{r, z, r + 1e-6, z}, g, false)
	}
	return f
}

// Unit is the plate's L and K for one turn; they go as N² and N.
func (d PlateDynamo) unit() (l, k float64) {
	d.Turns = 1
	g := d.rings()
	n := 1 / float64(d.M)
	for i := range g {
		for j := range g {
			l += n * n * mutual(g[i], g[j], i == j)
		}
	}
	// flux between shaft and rim; the last cell's edge is approached from outside
	return l, (d.flux(plateEdge+0.01, 0) - d.flux(armStart, 0)) / (2 * math.Pi)
}

func sheetR(thick float64) float64 { return material.Aluminium.Resistivity / thick }

// Plate is the arms' resistance: current at the angle atan(2πr·N/R) to the radius.
func (d PlateDynamo) Plate() float64 {
	b := plateEdge - armStart
	return sheetR(d.Thick) * (math.Log(plateEdge/armStart)/(2*math.Pi) + math.Pi*d.Turns*d.Turns*(plateEdge*plateEdge-armStart*armStart)/(b*b))
}

// Loop returns R, L and K of the whole circuit. The return is the hull skin
// for one plate and the second plate for the pair, which sees both fields.
func (d PlateDynamo) Loop() (r, l, k float64) {
	l1, k1 := d.unit()
	l1, k1 = l1*d.Turns*d.Turns, k1*d.Turns
	if d.Pair {
		return 2*d.Plate() + 3*d.Contact, 4 * l1, 4 * k1
	}
	skin := sheetR(d.Thick) * math.Log(plateEdge/armStart) / (2 * math.Pi)
	return d.Plate() + skin + 2*d.Contact, l1, k1
}

// Start is the speed above which the current grows by itself [rad/s]; +Inf if
// the arms trail.
func (d PlateDynamo) Start() float64 {
	r, _, k := d.Loop()
	if k <= 0 {
		return math.Inf(1)
	}
	return r / k
}

// BestTurns minimizes Start: R = a + b·N², K ∝ N, so N = √(a/b).
func (d PlateDynamo) BestTurns() float64 {
	at := func(n float64) float64 { d.Turns = n; r, _, _ := d.Loop(); return r }
	a := at(0)
	return math.Sqrt(a / (at(1) - a))
}

// Current holds the shaft power p at the starting speed: I²R = p.
func (d PlateDynamo) Current(p float64) float64 { r, _, _ := d.Loop(); return math.Sqrt(p / r) }

// AxialB is the field on the axis at height z over the plate, per ampere.
func (d PlateDynamo) AxialB(z float64) float64 {
	const e = 0.02
	b := d.flux(e, z) / (math.Pi * e * e)
	if d.Pair {
		b *= 2
	}
	return b
}

// Moment is the magnetic moment per ampere [m²].
func (d PlateDynamo) Moment() (m float64) {
	for _, g := range d.rings() {
		m += d.Turns / float64(d.M) * math.Pi * g.mid() * g.mid()
	}
	if d.Pair {
		m *= 2
	}
	return m
}

// Mass and Inertia of one turning plate.
func (d PlateDynamo) Mass() float64    { return alDens * d.Thick * math.Pi * plateEdge * plateEdge }
func (d PlateDynamo) Inertia() float64 { return d.Mass() * plateEdge * plateEdge / 2 }

// AirDrag is the power lost to sea-level air on both faces of one plate: smooth
// disc, turbulent, C_m = 0.146·Re^(−1/5) (von Kármán; Schlichting).
func (d PlateDynamo) AirDrag(w float64) float64 {
	re := w * plateEdge * plateEdge / airNu
	return 0.146 * math.Pow(re, -0.2) * airRho / 2 * w * w * w * math.Pow(plateEdge, 5)
}

// BurstRim is the rim speed at which an uncut aluminium disc yields: centre
// stress (3+ν)/8·ρv². Arms cut through carry less.
func BurstRim() float64 { return math.Sqrt(alYield / ((3 + alPoiss) / 8 * alDens)) }

// EarthEMF is the EMF at ω in the outside field.
func (d PlateDynamo) EarthEMF(w float64) float64 {
	return w * earthB * (plateEdge*plateEdge - armStart*armStart) / 2
}

// DynamoRun is a start from rest.
type DynamoRun struct {
	T, I, W, Motor []float64
	Resid          float64 // energy books over the run, of the motor's work
}

// governor is a motor whose torque falls to zero at 1.1·ω0 and that delivers p
// at ω0: torque (wSet − ω)/rm.
func (d PlateDynamo) governor(p float64) (wSet, rm float64) {
	r, _, k := d.Loop()
	w := r / math.Abs(k)
	return 1.1 * w, 0.1 * w * w / p
}

// plates turning; the pair is geared together at one speed.
func (d PlateDynamo) plates() float64 {
	if d.Pair {
		return 2
	}
	return 1
}

// Run spins the plate up from rest in kronspice: it is an N
// element (its own field, and a second winding of 1 A standing for Earth's),
// its inertia a capacitor.
func (d PlateDynamo) Run(p, stop float64) (*DynamoRun, error) {
	r, l, k := d.Loop()
	wSet, rm := d.governor(p)
	j := d.plates() * d.Inertia()
	s := circuit.NewMachineSpec(2)
	s.L0[0][0], s.L0[1][1] = l, 1e-9
	s.G[0][0], s.G[0][1] = -k, -d.plates()*d.EarthEMF(1)
	s.IC[1] = 1
	b := circuit.NewBuilder("floor plate as a unipolar dynamo").Domain(exchange.Mechanical, "w", "m")
	b.MachineModel("disc", s)
	b.Machine("N1", "disc", [][2]string{{"a", "0"}, {"s", "0"}}, "w", "0")
	b.Resistor("RL", "a", "0", r)
	b.CurrentSource("IS", "0", "s", 1)
	b.Resistor("RSH", "s", "0", 1)
	b.VoltageSource("VM", "m", "0", wSet)
	b.Resistor("RM", "m", "w", rm)
	b.CapacitorIC("CJ", "w", "0", j, 0)
	ck, err := b.Build()
	if err != nil {
		return nil, err
	}
	w, err := analysis.Tran(ck, analysis.TranSpec{Step: stop / 4000, Stop: stop, MaxStep: stop / 20000, UIC: true}, analysis.TranOptions{})
	if err != nil {
		return nil, err
	}
	out := &DynamoRun{T: w.Time}
	var ok1, ok2 bool
	out.W, ok1 = w.NodeVoltage("w")
	out.I, ok2 = w.ElementCurrent("RL")
	if !ok1 || !ok2 {
		return nil, fmt.Errorf("plate dynamo: missing result")
	}
	in, heat := 0., 0.
	for i, x := range out.W {
		out.Motor = append(out.Motor, x*(wSet-x)/rm)
		if i > 0 {
			h := (out.T[i] - out.T[i-1]) / 2
			in += h * (out.Motor[i] + out.Motor[i-1])
			heat += h * r * (out.I[i]*out.I[i] + out.I[i-1]*out.I[i-1])
		}
	}
	n := len(out.T) - 1
	stored := j*out.W[n]*out.W[n]/2 + l*(out.I[n]*out.I[n])/2
	out.Resid = (in - heat - stored) / in
	return out, nil
}

// ode is the same start by Runge–Kutta on the two equations.
func (d PlateDynamo) ode(p, stop float64, n int) (i, w float64) {
	r, l, k := d.Loop()
	wSet, rm := d.governor(p)
	j, e := d.plates()*d.Inertia(), d.plates()*d.EarthEMF(1)
	f := func(i, w float64) (float64, float64) {
		return ((w*k-r)*i + e*w) / l, ((wSet-w)/rm - k*i*i - e*i) / j
	}
	h := stop / float64(n)
	for range n {
		a1, b1 := f(i, w)
		a2, b2 := f(i+h/2*a1, w+h/2*b1)
		a3, b3 := f(i+h/2*a2, w+h/2*b2)
		a4, b4 := f(i+h*a3, w+h*b3)
		i += h / 6 * (a1 + 2*a2 + 2*a3 + a4)
		w += h / 6 * (b1 + 2*b2 + 2*b3 + b4)
	}
	return i, w
}

func rpm(w float64) float64 { return w * 30 / math.Pi }

const dynamoPower, dynamoStop = 20e3, 400.

func writePlateDynamo(out io.Writer) error { return plateDynamoReport(out, nil) }

func writePlateDynamoJSON(out io.Writer) error {
	doc := map[string]any{}
	if err := plateDynamoReport(io.Discard, doc); err != nil {
		return err
	}
	return json.NewEncoder(out).Encode(doc)
}

func plateDynamoReport(out io.Writer, doc map[string]any) error {
	d := DefaultPlateDynamo()
	r, l, k := d.Loop()
	w0 := d.Start()
	fmt.Fprintf(out, "The top floor plate as Tesla's unipolar disc: aluminium %.3g mm, %.3g m across, %.4g kg; contacts %.2g µΩ each\n", d.Thick*1e3, 2*plateEdge, d.Mass(), d.Contact*1e6)
	fmt.Fprintf(out, "  best spiral %.3g turns; loop %.4g µΩ, %.4g µH, %.4g µV per A and rad/s\n", d.Turns, r*1e6, l*1e6, k*1e6)
	fmt.Fprintf(out, "  arms leading outward: starts itself above %.4g rad/s = %.4g rpm, rim %.4g m/s; arms trailing (or turned the other way): never\n", w0, rpm(w0), w0*plateEdge)
	fmt.Fprintf(out, "  an uncut disc of 6061-T6 yields at a rim speed of %.3g m/s\n", BurstRim())
	fmt.Fprintf(out, "  sea-level air would take %.4g kW from a smooth plate at that speed\n", d.AirDrag(w0)/1e3)

	fmt.Fprintf(out, "\nstarting speed against the spiral\n")
	var ts, us []float64
	for _, n := range []float64{0.1, 0.2, 0.3, 0.5, 0.75, 1, 2, 3} {
		x := d
		x.Turns = n
		w := x.Start()
		fmt.Fprintf(out, "  %4.2f turns: %6.4g rpm, rim %.4g m/s\n", n, rpm(w), w*plateEdge)
	}
	for n := 0.08; n < 3.01; n *= 1.06 {
		x := d
		x.Turns = n
		ts, us = append(ts, n), append(us, x.Start()*plateEdge)
	}
	fmt.Fprintf(out, "against the metal (best spiral each time)\n")
	for _, t := range []float64{1, 2, 5, 10, 20} {
		x := d
		x.Thick = t / 1e3
		x.Turns = x.BestTurns()
		w := x.Start()
		fmt.Fprintf(out, "  %4.0f mm, %6.0f kg: %.3g turns, %6.4g rpm, rim %.4g m/s, air %.3g kW\n", t, x.Mass(), x.Turns, rpm(w), w*plateEdge, x.AirDrag(w)/1e3)
	}
	pr := d
	pr.Pair = true
	pr.Turns = pr.BestTurns()
	wp := pr.Start()
	fmt.Fprintf(out, "two plates turning opposite ways, joined at the rims: %.3g turns, %.4g rpm, rim %.4g m/s\n", pr.Turns, rpm(wp), wp*plateEdge)

	fmt.Fprintf(out, "\nsteady field at the starting speed, set by the shaft power (all of it ends as heat in the loop)\n")
	c := plasmaColumnOn(WideFloor().SwapColumn)
	_, _, z0, _ := c.Line()
	ic := c.VFwd / z0
	coilB := pcMu0 * c.Turns / c.Len * ic
	circ := pcMu0 * ic / (2 * math.Pi)
	for _, p := range []float64{1e3, 2e4, 1e5, 1e6} {
		i := d.Current(p)
		fmt.Fprintf(out, "  %6.4g kW: %.4g kA, %.3g V; axis field %.3g mT at the plate's middle (0.1 m up), %.3g mT at the coil's foot, %.3g mT at the deck; torque %.4g N·m\n",
			p/1e3, i/1e3, i*r, d.AxialB(0.1)*i*1e3, d.AxialB(footHeight-plateHeight)*i*1e3, d.AxialB(footHeight+c.Deck-plateHeight)*i*1e3, k*i*i)
	}
	i := d.Current(dynamoPower)
	fmt.Fprintf(out, "  the Tesla coil's own axial field: %.3g mT peak at %.4g kHz; the field circling it, which carries E×B up, %.3g µT at 1 m\n", coilB*1e3, c.Ball.F/1e3, circ*1e6)
	m := d.Moment() * i
	fmt.Fprintf(out, "  magnetic moment %.3g A·m²: Earth's field turns it with up to %.3g N·m and pulls it with %.2g N\n", m, m*earthB, m*3*earthB/earthRad)

	e, el := d.EarthEMF(w0), d.EarthEMF(w0*1.1)
	x := d
	x.Turns = -d.Turns
	rx, _, kx := x.Loop()
	fmt.Fprintf(out, "\nthe start needs a push: Earth's field gives %.3g mV at the starting speed; two metal–graphite brushes drop about %.2g V, so carbon brushes need a coil or a battery to start it\n", e*1e3, 2*brushV)
	fmt.Fprintf(out, "arms trailing at 1.1 × that speed: %.3g A from Earth's field, no growth\n", el/(rx-1.1*w0*kx))

	run, err := d.Run(dynamoPower, dynamoStop)
	if err != nil {
		return err
	}
	wSet, rm := d.governor(dynamoPower)
	peak, at, mm := 0., 0., 0.
	for q, v := range run.I {
		if math.Abs(v) > peak {
			peak, at = math.Abs(v), run.T[q]
		}
		mm = math.Max(mm, run.Motor[q])
	}
	n := len(run.T) - 1
	fmt.Fprintf(out, "\nfrom rest in kronspice (motor torque falls to zero at %.4g rpm; inertia %.4g kg·m², %.3g MJ at speed; motor peak %.3g kW)\n", rpm(wSet), d.Inertia(), d.Inertia()*w0*w0/2e6, wSet*wSet/4/rm/1e3)
	fmt.Fprintf(out, "  highest current %.4g kA after %.3g s; at %.0f s %.4g kA, %.4g rpm, motor %.4g kW; books %.1e\n", peak/1e3, at, run.T[n], math.Abs(run.I[n])/1e3, rpm(run.W[n]), run.Motor[n]/1e3, run.Resid)

	b, err := x.Run(dynamoPower, dynamoStop)
	if err != nil {
		return err
	}
	fmt.Fprintf(out, "  arms trailing: %.4g A at the end, %.4g rpm\n", math.Abs(b.I[len(b.I)-1]), rpm(b.W[len(b.W)-1]))

	// Upward flow is E_r × B_φ. The plate's steady current goes out along the arms
	// and back in the skin under them, so its circling field stays between the two
	// (Ampère), and the arms' own field has no circling part.
	fmt.Fprintf(out, "\nE×B: the steady field above the plate has no part circling the column, so the upward flow does not change\n")
	fmt.Fprintf(out, "  crossed with the coil's E it swings power round the column, %.3g W/m² peak at 1 m, mean zero\n", d.swirl(c, i))
	pi, _, pk := pr.Loop()
	in := pr.Current(dynamoPower)
	fmt.Fprintf(out, "\nin the ship: the two-plate form, above the top quartz layer (its loop closes through the plates, so nothing joins the hull)\n")
	fmt.Fprintf(out, "  %.4g kW: %.4g kA, %.3g V; %.3g mT at the coil's foot, %.3g mT at the deck; torque %.4g N·m a plate, opposite\n", dynamoPower/1e3, in/1e3, in*pi,
		pr.AxialB(footHeight-plateHeight)*in*1e3, pr.AxialB(footHeight+c.Deck-plateHeight)*in*1e3, pk*in*in/2)
	fmt.Fprintf(out, "  %.4g kg both; sea-level air %.3g kW both; Earth's field starts it with %.3g mV\n", 2*pr.Mass(), 2*pr.AirDrag(wp)/1e3, 2*pr.EarthEMF(wp)*1e3)
	pn, err := pr.Run(dynamoPower, dynamoStop)
	if err != nil {
		return err
	}
	np := len(pn.T) - 1
	fmt.Fprintf(out, "  from rest: after %.0f s %.4g kA, %.4g rpm, motor %.4g kW; books %.1e\n", pn.T[np], math.Abs(pn.I[np])/1e3, rpm(pn.W[np]), pn.Motor[np]/1e3, pn.Resid)
	mp, ep := pr.Moment()*in, pr.Inertia()*wp*wp
	fmt.Fprintf(out, "  moment %.3g A·m²: turned by Earth's field with up to %.3g N·m, pulled with %.2g N\n", mp, mp*earthB, mp*3*earthB/earthRad)
	fmt.Fprintf(out, "  flywheel: %.3g MJ at speed, %.3g MJ of it down to half speed = %.3g s of one 20 kW globe\n", ep/1e6, 0.75*ep/1e6, 0.75*ep/2e4)
	_, ld, _ := d.Loop()
	es := d.Inertia() * w0 * w0 / 2
	fmt.Fprintf(out, "  the single plate: %.3g MJ, %.3g s\n", es/1e6, 0.75*es/2e4)
	fmt.Fprintf(out, "  a single plate returning through the hull bridges the quartz: loop %.3g Ω at %.4g kHz against %.3g Ω of the layers\n", 2*math.Pi*c.Ball.F*ld, c.Ball.F/1e3, 1/(2*math.Pi*c.Ball.F*702e-9))
	if doc != nil {
		doc["turns"], doc["rim"], doc["best"], doc["w0"] = ts, us, d.Turns, w0
		step := func(r *DynamoRun) map[string]any {
			var t, i, w []float64
			last := -1.
			for q := range r.T {
				if r.T[q] >= last+0.2 {
					last = r.T[q]
					t, i, w = append(t, last), append(i, math.Abs(r.I[q])), append(w, rpm(r.W[q]))
				}
			}
			return map[string]any{"t": t, "i": i, "rpm": w}
		}
		doc["lead"], doc["trail"] = step(run), step(b)
		doc["bz"], doc["coil"] = d.AxialB(footHeight-plateHeight)*i, coilB
	}
	return nil
}

// swirl is the peak power flow round the column that the coil's radial E makes
// with the plate's steady axial field [W/m²] at 1 m, half way to the deck. It
// alternates with E, so its mean is zero.
func (d PlateDynamo) swirl(c PlasmaColumn, i float64) float64 {
	z := footHeight + c.Deck/2 - plateHeight
	bz := (d.flux(1.02, z) - d.flux(0.98, z)) / (math.Pi * (1.02*1.02 - 0.98*0.98)) * i
	return c.VFwd / math.Log(c.Hull/c.A) * math.Abs(bz) / pcMu0
}
