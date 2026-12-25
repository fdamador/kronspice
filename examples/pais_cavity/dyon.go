// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"io"
	"math"
	"strings"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
	"github.com/fdamador/kronspice/netlist"
	"github.com/fdamador/kronspice/output"
)

// The ship as a dyon (user request, 2026-12-22; hypotheses H18 and H2):
// a strong magnet at the centre of the disc, the hull at high voltage, and
// the whole ship treated as one particle of electric charge q and magnetic
// charge q_m in the Lorentz law of em.LorentzTensor,
//
//	(1/c)dT/dt = ⟨F·Q̂⟩₀,₁,  Q = q(1 − v/c) + I(q_m/c)(1 − v_m/c)
//	force q(E + v×B) + q_m(B − v×E/c²),  power qE·v + q_mB·v.
//
// HYPOTHETICAL: no magnetic charge has been observed. A real magnet has
// two equal and opposite poles, div B = 0, so its net q_m is 0. The model
// counts one pole only; the standard prediction, the same coil with both
// poles, is computed beside every number. The law holds for an external
// field F, whose sources are not the ship's own, so the field of the
// on-board magnet is kept apart from the fields of the Earth and of a
// second magnet on the ground.
//
// Everything here is declared; the patent gives no magnet, voltage or
// mass. The axis z points up through the disc.

// Coil is a thin solenoid on the z axis (a current sheet).
type Coil struct {
	R, L float64 // radius, length [m]
	B0   float64 // field at its centre [T]
	N    int     // filaments used where the sheet is summed
}

// Sheet is the sheet current nI [A/m]: B0 = μ0·nI·(L/2)/√(R² + L²/4).
func (c Coil) Sheet() float64 { return c.B0 / mu0 * math.Hypot(c.R, c.L/2) / (c.L / 2) }

// Pole is the pole strength nI·πR² [A·m]: outside, the solenoid's field is
// that of discs of magnetic charge ±Pole on its two ends (Jackson §5.9),
// and μ0·Pole is the flux the infinite solenoid would carry.
func (c Coil) Pole() float64 { return c.Sheet() * math.Pi * c.R * c.R }

// Moment is the dipole moment Pole·L [A·m²].
func (c Coil) Moment() float64 { return c.Pole() * c.L }

// OnAxis is B_z on the axis at height z from the centre.
func (c Coil) OnAxis(z float64) float64 {
	a, b := z+c.L/2, z-c.L/2
	return mu0 * c.Sheet() / 2 * (a/math.Hypot(c.R, a) - b/math.Hypot(c.R, b))
}

// filament k: its height from the centre and its current.
func (c Coil) filament(k int) (z, i float64) {
	return c.L * ((float64(k)+0.5)/float64(c.N) - 0.5), c.Sheet() * c.L / float64(c.N)
}

// Energy is ½LI² of the current sheet (Nagaoka) [J].
func (c Coil) Energy() float64 {
	i := c.Sheet() * c.L // one turn carrying the whole sheet
	return 0.5 * em.Nagaoka(c.R, c.L, 1) * i * i
}

// FluxThrough is the coil's flux [Wb] through a coaxial circle of radius
// rho at height z from the coil's centre (Maxwell's coaxial circles).
func (c Coil) FluxThrough(rho, z float64) float64 {
	s := 0.0
	for k := 0; k < c.N; k++ {
		zk, i := c.filament(k)
		s += i * em.MutualCircles(c.R, rho, z-zk)
	}
	return s
}

// Loops are the filaments as polygons centred at height z0, the current
// multiplied by sign (for Biot–Savart off the axis and for reactions).
func (c Coil) Loops(z0, sign float64, sides int) []em.Loop {
	ls := make([]em.Loop, c.N)
	for k := range ls {
		zk, i := c.filament(k)
		ls[k] = em.Loop{P: em.Circle([3]float64{0, 0, z0 + zk}, [3]float64{0, 0, 1}, c.R, sides), I: sign * i}
	}
	return ls
}

// OpposedForce is the repulsion [N] between two such coils on one axis,
// centres d apart, with opposite currents: F = −Σ I_iI_j ∂M/∂d.
func (c Coil) OpposedForce(d float64) float64 {
	const h = 1e-3
	s := 0.0
	for k := 0; k < c.N; k++ {
		zk, i := c.filament(k)
		s += i * (c.FluxThrough(c.R, d+zk+h) - c.FluxThrough(c.R, d+zk-h)) / (2 * h)
	}
	return -s
}

// Ship is the charged disc: an oblate spheroidal conductor (semi-axes A in
// the disc's plane, B along its axis) with the coil at its centre.
type Ship struct {
	A, B float64 // [m]
	V    float64 // hull potential [V]
	Mass float64 // [kg]
	Coil Coil
}

// DefaultShip: the patent example's 2 m radius and this example's 0.5 m
// height; 20 T in a 0.5 m bore (the scale of the 20 T high-temperature
// superconductor fusion magnets of 2021); the hull negative at 1 MV, just
// below breakdown of air at its rim; 10 t. All declared.
var DefaultShip = Ship{A: 2, B: 0.25, V: -1e6, Mass: 10e3, Coil: Coil{R: 0.25, L: 0.4, B0: 20, N: 40}}

// capLength is C/4πε0 of the spheroid, √(A² − B²)/arccos(B/A).
func (s Ship) capLength() float64 { return math.Sqrt(s.A*s.A-s.B*s.B) / math.Acos(s.B/s.A) }

// Q is the hull charge CV [C].
func (s Ship) Q() float64 { return 4 * math.Pi * eps0 * s.capLength() * s.V }

// RimField is the surface field at the hull's rim, |q|/(4πε0AB) [V/m],
// the largest on the hull.
func (s Ship) RimField() float64 { return math.Abs(s.Q()) / (4 * math.Pi * eps0 * s.A * s.B) }

// Qm is the magnetic charge given to the ship: the lower (south) pole of
// its magnet, counted alone. HYPOTHETICAL.
func (s Ship) Qm() float64 { return -s.Coil.Pole() }

// FieldMomentum is the angular momentum [J·s] held by the hull's E and
// the magnet's B, L = ∫ρ_e·r·A_φ dV = Σ dq·Φ(r, z)/2π (Feynman, Lectures
// II §17-4, §27-6): standard physics, given to the ship if the magnet is
// switched off. The charge of a conducting spheroid is spread evenly in z.
func (s Ship) FieldMomentum() float64 {
	const n = 400
	l := 0.0
	for k := 0; k < n; k++ {
		z := s.B * ((float64(k)+0.5)/n*2 - 1)
		rho := s.A * math.Sqrt(1-z*z/(s.B*s.B))
		l += s.Q() / n * s.Coil.FluxThrough(rho, z) / (2 * math.Pi)
	}
	return l
}

// Earth's fields at the test site (declared): 50 µT dipping 60° below
// north, 100 V/m fair-weather field pointing down. x east, y north, z up.
var (
	EarthB = [3]float64{0, 50e-6 * math.Cos(math.Pi/3), -50e-6 * math.Sin(math.Pi/3)}
	EarthE = [3]float64{0, 0, -100}
)

const gravity = 9.80665

// OnShip is the ship as a dyon in an external field: em.LorentzTensor on
// Q = q(1 − v/c) + I(q_m/c)(1 − v/c). It refuses q_m ≠ 0 unless the
// hypothetical mode is on.
func OnShip(h em.Hypothetical, q, qm float64, v, e, b [3]float64) ([3]float64, float64, error) {
	if qm != 0 && !h.MagneticCharge {
		return [3]float64{}, 0, em.ErrHypotheticalDisabled
	}
	f, p := em.LorentzTensor(em.FieldMV(e, b), em.SourceQ(q, qm, v, v))
	return f, p, nil
}

// OnBoard books the forces inside the ship: the magnet's own field on q_m
// at its centre, and the field of q_m on the magnet's windings (Biot–
// Savart, ∮I dl×B). They are internal, so the ledger must cancel them.
func OnBoard(s Ship) (em.MomentumLedger, [3]float64, [3]float64) {
	qm := s.Qm()
	loops := s.Coil.Loops(0, 1, 720)
	var onQm [3]float64
	pole := func(p [3]float64) [3]float64 {
		r := math.Sqrt(p[0]*p[0] + p[1]*p[1] + p[2]*p[2])
		k := mu0 * qm / (4 * math.Pi * r * r * r)
		return [3]float64{k * p[0], k * p[1], k * p[2]}
	}
	var onCoil [3]float64
	for _, l := range loops {
		b := l.B([3]float64{})
		f := l.ForceIn(pole)
		for k := range f {
			onQm[k] += qm * b[k]
			onCoil[k] += f[k]
		}
	}
	var led em.MomentumLedger
	led.AddInternal("ship q_m", "on-board magnet", onQm)
	led.AddInternal("on-board magnet", "ship q_m", onCoil)
	return led, onQm, onCoil
}

// Pad: an identical coil on the ground, its upper pole south, repels the
// ship's lower (south) pole. PadForce returns the lift at centre-to-centre
// height h of the single pole (hypothetical) and of the real magnet.
func PadForce(hy em.Hypothetical, s Ship, h float64) (dyon, magnet float64, err error) {
	f, _, err := OnShip(hy, 0, s.Qm(), [3]float64{}, [3]float64{}, [3]float64{0, 0, -s.Coil.OnAxis(h)})
	return f[2], s.Coil.OpposedForce(h), err
}

// HoverHeight solves lift(h) = weight for h in [1 m, 100 m].
func HoverHeight(weight float64, lift func(h float64) float64) float64 {
	lo, hi := 1.0, 100.0
	for i := 0; i < 80; i++ {
		m := math.Sqrt(lo * hi)
		if lift(m) > weight {
			lo = m
		} else {
			hi = m
		}
	}
	return math.Sqrt(lo * hi)
}

// PadStiffness is −∂F/∂x (sideways) and −∂F/∂z (vertical) [N/m] of the
// single pole above the pad, from the pad's Biot–Savart field. div B = 0
// and curl B = 0 make 2k_x + k_z = 0: one of them is negative (Earnshaw).
func PadStiffness(s Ship, h float64) (kx, kz float64) {
	loops := s.Coil.Loops(0, -1, 180)
	b := func(p [3]float64) (o [3]float64) {
		for _, l := range loops {
			f := l.B(p)
			for k := range f {
				o[k] += f[k]
			}
		}
		return
	}
	const d = 0.01
	kx = -s.Qm() * (b([3]float64{d, 0, h})[0] - b([3]float64{-d, 0, h})[0]) / (2 * d)
	kz = -s.Qm() * (b([3]float64{0, 0, h + d})[2] - b([3]float64{0, 0, h - d})[2]) / (2 * d)
	return
}

// Orbit integrates the item-7 power of q and q_m round one closed circular
// orbit in the Earth's field (a centred dipole of 30 µT at the equator,
// tilted 9.4°; declared) and returns the peak power, the largest swing of
// the energy gained along the way and the net gain after the full turn.
func Orbit(hy em.Hypothetical, q, qm, alt, incl float64) (speed, peak, swing, net, fMax float64, err error) {
	const re, gm = 6.371e6, 3.986004418e14
	r := re + alt
	speed = math.Sqrt(gm / r)
	period := 2 * math.Pi * r / speed
	tilt := 9.4 * math.Pi / 180
	m := [3]float64{math.Sin(tilt), 0, -math.Cos(tilt)} // the Earth's moment points south
	const n = 7200
	w, lo, hi := 0.0, 0.0, 0.0
	for k := 0; k < n; k++ {
		sn, cs := math.Sincos(2 * math.Pi * float64(k) / n)
		ci, si := math.Cos(incl), math.Sin(incl)
		u := [3]float64{cs, sn * ci, sn * si}
		v := [3]float64{-speed * sn, speed * cs * ci, speed * cs * si}
		mu := m[0]*u[0] + m[1]*u[1] + m[2]*u[2]
		k3 := 30e-6 * math.Pow(re/r, 3)
		var b [3]float64
		for j := range b {
			b[j] = k3 * (3*mu*u[j] - m[j])
		}
		f, p, e := OnShip(hy, q, qm, v, [3]float64{}, b)
		if e != nil {
			return 0, 0, 0, 0, 0, e
		}
		fMax = math.Max(fMax, math.Sqrt(f[0]*f[0]+f[1]*f[1]+f[2]*f[2]))
		peak = math.Max(peak, math.Abs(p))
		w += p * period / n // periodic integrand: spectrally accurate
		lo, hi = math.Min(lo, w), math.Max(hi, w)
	}
	return speed, peak, hi - lo, w, fMax, nil
}

// Ring is the bench test: the ship is towed at constant speed along the
// axis of a closed conducting ring (B. Cabrera, PRL 48, 1378, 1982, for a
// superconducting one). A net magnetic charge leaves the flux μ0q_m behind;
// a real magnet leaves nothing.
type Ring struct {
	R, Wire float64 // ring and wire radius [m]
	Ohm     float64 // loop resistance [Ω]
	Speed   float64 // [m/s]
	From    float64 // runs from −From to +From [m]
}

// DefaultRing lets the 2 m disc through; declared.
var DefaultRing = Ring{R: 3, Wire: 0.02, Speed: 10, From: 60}

// Inductance of the ring, μ0R(ln(8R/a) − 2), current on the surface.
func (r Ring) Inductance() float64 { return mu0 * r.R * (math.Log(8*r.R/r.Wire) - 2) }

// unitB is the ring's axial field per ampere at height z.
func (r Ring) unitB(z float64) float64 {
	return mu0 * r.R * r.R / (2 * math.Pow(r.R*r.R+z*z, 1.5))
}

// EMF is the voltage driving the ring's current (right-handed about z)
// with the ship at z. For the single pole curl E = −∂B/∂t − μ0J_m gives
// −q_m·v·B₁, whose time integral over a full passage is −μ0q_m; for the
// real magnet it is −dΦ/dt of its coil, whose integral is 0.
func (r Ring) EMF(s Ship, single bool, z float64) float64 {
	if single {
		return -s.Qm() * r.Speed * r.unitB(z)
	}
	const h = 1e-3
	return -r.Speed * (s.Coil.FluxThrough(r.R, z+h) - s.Coil.FluxThrough(r.R, z-h)) / (2 * h)
}

// Netlist is the ring as a kronspice circuit: the EMF in series with R, L.
func (r Ring) Netlist(s Ship, single bool) string {
	var b strings.Builder
	name := "both poles (standard)"
	if single {
		name = "single pole (HYPOTHETICAL)"
	}
	fmt.Fprintf(&b, "* ship towed through a ring: %s\nVEMF a 0 PWL(", name)
	const n = 2400
	stop := 2 * r.From / r.Speed
	for k := 0; k <= n; k++ {
		t := stop * float64(k) / n
		fmt.Fprintf(&b, " %.9g %.12g", t, r.EMF(s, single, r.Speed*t-r.From))
		if k%6 == 5 && k < n {
			b.WriteString("\n+")
		}
	}
	fmt.Fprintf(&b, ")\nRRING a b %.12g\nLRING b 0 %.12g\n.tran %.9g %.9g 0 %.9g uic\n.end\n",
		r.Ohm, r.Inductance(), stop/n, stop, stop/n/2)
	return b.String()
}

// RingRun is one passage.
type RingRun struct {
	Wave            *output.Waveforms
	I               []float64 // ring current in the EMF's direction [A]
	Peak, End       float64   // largest |I|, final I [A]
	Tow             float64   // work done by the tug against the ring's drag [J]
	Heat, Stored    float64   // I²R loss, ½LI² at the end [J]
	PowerErr        float64   // max |item-7 power + source power| / peak
	LedgerImbalance float64   // integration mismatch / tow work
}

// Pass runs the passage in kronspice. The drag on the ship is the
// item-7 force of the ring's field on q_m (single pole): its power must be
// minus the power the EMF feeds into the circuit at every instant.
func (r Ring) Pass(hy em.Hypothetical, s Ship, single bool) (*RingRun, error) {
	if single && !hy.MagneticCharge {
		return nil, em.ErrHypotheticalDisabled
	}
	d, err := netlist.ParseString(r.Netlist(s, single))
	if err != nil {
		return nil, err
	}
	c, err := circuit.FromDeck(d)
	if err != nil {
		return nil, err
	}
	stop := 2 * r.From / r.Speed
	w, err := analysis.Tran(c, analysis.TranSpec{Step: stop / 2400, Stop: stop, MaxStep: stop / 4800, UIC: true}, analysis.TranOptions{})
	if err != nil {
		return nil, err
	}
	i, ok := w.ElementCurrent("rring")
	va, ok2 := w.NodeVoltage("a")
	if !ok || !ok2 {
		return nil, fmt.Errorf("ring current missing")
	}
	run := &RingRun{Wave: w, I: i, End: i[len(i)-1]}
	loop := em.Loop{P: em.Circle([3]float64{}, [3]float64{0, 0, 1}, r.R, 2880), I: 1}
	worst, peak := 0.0, 0.0
	for k, t := range w.Time {
		run.Peak = math.Max(run.Peak, math.Abs(i[k]))
		src := va[k] * i[k]
		peak = math.Max(peak, math.Abs(src))
		if single && k%8 == 0 {
			z := r.Speed*t - r.From
			b := loop.B([3]float64{0, 0, z})
			bz := b[2] * i[k]
			_, p, err := OnShip(hy, 0, s.Qm(), [3]float64{0, 0, r.Speed}, [3]float64{}, [3]float64{0, 0, bz})
			if err != nil {
				return nil, err
			}
			worst = math.Max(worst, math.Abs(p+src))
		}
	}
	l := w.Ledger
	run.Tow, run.Heat, run.Stored = l.EnergyIn-l.EnergyOut, l.EnergyDissipated, l.StoredEnd
	run.PowerErr = worst / peak
	run.LedgerImbalance = math.Abs(l.IntegrationMismatch) / l.EnergyIn
	return run, nil
}

// runDyon prints the study.
func runDyon(out io.Writer) error {
	hy := em.Hypothetical{MagneticCharge: true}
	pf := func(f string, a ...any) { fmt.Fprintf(out, f, a...) }
	s := DefaultShip
	c := s.Coil
	q, qm := s.Q(), s.Qm()
	weight := s.Mass * gravity
	pf("THE SHIP AS A DYON — HYPOTHETICAL (H2, H18): no magnetic charge has been observed.\n")
	pf("Law: (1/c)dT/dt = <F Qhat>_0,1, Q = q(1 - v/c) + I(q_m/c)(1 - v/c), F the EXTERNAL field.\n\n")

	pf("1. The ship (declared)\n")
	pf("  disc %.1f m radius, %.2f m thick, %.0f t; hull at %.3g V: q = %.4g C, rim field %.3g V/m (air breaks down near 3e6)\n",
		s.A, 2*s.B, s.Mass/1e3, s.V, q, s.RimField())
	pf("  magnet at the centre: bore %.2f m, length %.2f m, %.0f T; poles ±%.4g A·m (flux μ0·pole = %.4g Wb), moment %.4g A·m²\n",
		2*c.R, c.L, c.B0, c.Pole(), mu0*c.Pole(), c.Moment())
	pf("  q_m = %.4g A·m: the lower pole alone = %.3g Dirac charges h/(eμ0). Real magnet: q_m = 0\n", qm, c.Pole()*qe*mu0/hP)
	eB := c.Energy()
	eE := 0.5 * q * s.V
	eM := mu0 * qm * qm / (8 * math.Pi * s.capLength())
	pf("  field energy: magnet %.4g J, hull charge %.4g J, field of q_m outside the hull %.4g J; together they ADD %.3g kg of mass (E/c²), a fraction %.2g of the ship\n\n",
		eB, eE, eM, (eB+eE+eM)/(c0*c0), (eB+eE+eM)/(c0*c0)/s.Mass)

	pf("2. The magnet on board, acting on the ship's own q_m (internal: not an external field)\n")
	led, onQm, onCoil := OnBoard(s)
	net := led.Net()
	pf("  on q_m %.6g N, on the windings %.6g N, net %.2g N (%.1g of either)\n", onQm[2], onCoil[2], net[2], math.Abs(net[2]/onQm[2]))
	if err := led.Check(1e-9); err != nil {
		return err
	}
	lz := s.FieldMomentum()
	pf("  standard side effect: hull E and magnet B hold angular momentum %.4g J·s; switching the magnet off turns the ship at %.2g rad/s\n\n",
		lz, lz/(0.5*s.Mass*s.A*s.A))

	pf("3. In the Earth's field (50 µT dipping 60°, 100 V/m down), weight %.4g N\n", weight)
	for _, v := range [][3]float64{{}, {300, 0, 0}} {
		fe, pe, _ := OnShip(hy, q, 0, v, EarthE, EarthB)
		fm, pm, err := OnShip(hy, 0, qm, v, EarthE, EarthB)
		if err != nil {
			return err
		}
		pf("  v = %3.0f m/s east: q gives (%.3g, %.3g, %.3g) N, %.2g W; q_m gives (%.3g, %.3g, %.4g) N, %.2g W (east, north, up)\n",
			v[0], fe[0], fe[1], fe[2], pe, fm[0], fm[1], fm[2], pm)
	}
	up := qm * EarthB[2]
	real := 3 * 50e-6 / 6.371e6 * c.Moment()
	pf("  lift from q_m %.4g N = %.2g of the weight; hovering would need q_m = %.3g A·m (%.0f times this pole)\n",
		up, up/weight, weight/math.Abs(EarthB[2]), weight/up)
	pf("  standard: the real magnet's two poles cancel to at most about m·3B/R = %.2g N, and feel a torque up to %.3g N·m like a compass\n\n",
		real, c.Moment()*50e-6)

	pf("4. Above an identical magnet on the ground (external, opposed), lift in N\n")
	pf("  %8s %18s %22s\n", "height", "single pole (hyp.)", "real magnet (standard)")
	for _, h := range []float64{1, 1.5, 2, 3, 5, 10} {
		d, m, err := PadForce(hy, s, h)
		if err != nil {
			return err
		}
		pf("  %6.1f m %18.4g %22.4g\n", h, d, m)
	}
	hd := HoverHeight(weight, func(h float64) float64 { d, _, _ := PadForce(hy, s, h); return d })
	hm := HoverHeight(weight, c.OpposedForce)
	kx, kz := PadStiffness(s, hd)
	pf("  hover height for %.0f t: single pole %.3f m, real magnet %.3f m; the ground magnet carries the full reaction\n", s.Mass/1e3, hd, hm)
	pf("  single pole at %.3f m: vertical stiffness %.4g N/m, sideways %.4g N/m (2k_x + k_z = %.1g of k_z): it slides off without control\n",
		hd, kz, kx, math.Abs((2*kx+kz)/kz))
	pf("  point-particle check: the ground field averaged over the bore is %.3f of its value on the axis there\n",
		c.FluxThrough(c.R, hd)/(math.Pi*c.R*c.R)/c.OnAxis(hd))
	pf("  image charge of the hull in the ground: %.2g N down\n\n", q*q/(4*math.Pi*eps0*4*hd*hd))

	pf("5. One closed orbit, 400 km, 51.6° (dipole Earth)\n")
	sp, peak, swing, nt, fm, err := Orbit(hy, q, qm, 400e3, 51.6*math.Pi/180)
	if err != nil {
		return err
	}
	pf("  speed %.0f m/s, force up to %.4g N, power up to %.4g W, energy swings by %.4g J, net after the full turn %.2g J (%.1g of the swing)\n\n",
		sp, fm, peak, swing, nt, math.Abs(nt/swing))

	pf("6. Bench test: tow the ship through a closed ring (R %.0f m, %.4g H) at %.0f m/s, in kronspice\n",
		DefaultRing.R, DefaultRing.Inductance(), DefaultRing.Speed)
	for _, ohm := range []float64{1e-3, 1e-9} {
		for _, single := range []bool{true, false} {
			r := DefaultRing
			r.Ohm = ohm
			run, err := r.Pass(hy, s, single)
			if err != nil {
				return err
			}
			name := "real magnet (standard)"
			if single {
				name = "single pole (hyp.)    "
			}
			pf("  R %.0e Ω, %s peak %.4g A, left at the end %.4g A; tug %.4g J = heat %.4g + stored %.4g (mismatch %.1g)",
				ohm, name, run.Peak, run.End, run.Tow, run.Heat, run.Stored, run.LedgerImbalance)
			if single {
				pf("; item-7 power = circuit power to %.1g", run.PowerErr)
			}
			pf("\n")
		}
	}
	pf("  a full passage would leave μ0q_m/L = %.4g A in a superconducting ring\n", -mu0*qm/DefaultRing.Inductance())
	writeSweep(out, s)
	return nil
}
