// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"encoding/json"
	"fmt"
	"io"
	"math"
	"math/cmplx"
	"sort"
	"time"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/evo"
)

// The whole craft: four people, the Tesla column with its plasma ball, and
// what it takes to lift them (user request, 2026-12-22). The column's fields
// stay inside the hull and push on it as much upward as downward, so lift has
// to act on something outside. Two systems are evolved together with the
// battery that feeds them:
//
//   - floating: a ring coil under the floor over an aluminium pad. The pad's
//     eddy currents repel the coil (Dodd & Deeds, J. Appl. Phys. 39, 2829,
//     1968: coil over a conducting plate, here in J1 integrals with a shield
//     plate above the coil);
//   - flying: electric ducted fans round the hull, which push air down
//     (actuator disc with an exit as large as the disc, T = √(4ρA)^(2/3)·P^(2/3)).
//
// Every mass factor below is declared, not taken from a product.

const (
	gEarth   = 9.80665
	rhoAir   = 1.225
	rhoAlHot = 3.8e-8 // coil aluminium at 110 °C [Ω·m]
	sigmaPad = 3.5e7  // pad and shield aluminium [S/m]
	padThick = 0.025  // [m]
	coilRise = 0.03   // coil's middle above the hull's underside [m]
	shieldUp = 0.30   // shield plate above the coil [m]
	seatUp   = 2.95   // cabin floor above the coil [m]
	acFactor = 1.2    // stranded coil's R_ac/R_dc
	coilOver = 1.3    // coil with insulation and cooling over bare metal

	fanEff    = 0.70 // shaft, inverter and duct losses together
	fanMargin = 1.5  // installed thrust over weight
	motorKg   = 1 / 5e3
	ductDisc  = 12.  // [kg/m² of disc]
	ductRim   = 10.  // [kg/m of outer rim]
	packWh    = 200. // battery [Wh/kg]
	packW     = 2e3  // battery [W/kg]
	packUse   = 0.8
	capJkg    = 100.  // coil's resonance capacitor [J/kg]
	coolSec   = 600.  // floating time the cooling water lasts [s]
	boil      = 2.6e6 // heat taken by a kilogram of water from 20 °C to steam [J/kg]
	hotelW    = 2e3   // cabin electronics and air [W]
	hullR     = 2.
	cgUp      = 1.5 // centre of weight above the coil [m], declared
)

// MassItem is one line of the fixed weight.
type MassItem struct {
	Name string
	Kg   float64
}

// FixedMass is everything the evolution does not size.
func FixedMass() []MassItem {
	return []MassItem{
		{"four people", 360},
		{"hull, deck and sleeve (110 m² of 3 mm aluminium)", 890},
		{"frames", 250},
		{"seats, air, avionics", 250},
		{"quartz floor layers (0.209 m³)", 459},
		{"their metal plates", 65},
		{"secondary winding and former", 75},
		{"primary, its capacitor and inverter", 60},
		{"plasma bulb, coil and capacitor", 20},
	}
}

func fixedKg() (m float64) {
	for _, i := range FixedMass() {
		m += i.Kg
	}
	return m
}

// PadCoil is the ring under the floor.
type PadCoil struct {
	R, Width float64 // mean radius and winding width [m]
	F        float64 // [Hz]
	J        float64 // current density [A/m² rms]
	Shield   float64 // shield plate thickness [m]
}

// plate returns reflection and transmission of a conducting sheet.
func plate(k, w, t float64) (r, tr complex128) {
	k1 := cmplx.Sqrt(complex(k*k, w*pcMu0*sigmaPad))
	g := (complex(k, 0) - k1) / (complex(k, 0) + k1)
	e := cmplx.Exp(-k1 * complex(t, 0))
	d := 1 - g*g*e*e
	return g * (1 - e*e) / d, (1 - g*g) * e / d
}

// PadPoint is the coil per ampere-turn rms at one height.
type PadPoint struct {
	Force       float64 // [N/A²], mean, upward
	RPad, RShld float64 // [Ω]
	X           float64 // reflected reactance [Ω]
	Cabin       float64 // greatest field at the cabin floor [T/A]
}

func (c PadCoil) source(k float64) (s float64) {
	for _, u := range []float64{-0.375, -0.125, 0.125, 0.375} {
		a := c.R + u*c.Width
		s += a * math.J1(k*a) / 4
	}
	return s
}

// At integrates the coil at height h of its middle above the pad.
func (c PadCoil) At(h float64) PadPoint {
	w := 2 * math.Pi * c.F
	var p PadPoint
	const n = 1200
	kmax := math.Max(16/h, 40)
	dk := kmax / n
	rs := []float64{0.75, 1, 1.25, 1.5, 1.75, 2}
	br, bz := make([]complex128, len(rs)), make([]complex128, len(rs))
	for i := 1; i <= n; i++ {
		k := float64(i) * dk
		q := dk * (2 + 2*float64(i%2)) / 3
		if i == n {
			q = dk / 3
		}
		rp, _ := plate(k, w, padThick)
		rs1, ts := plate(k, w, c.Shield)
		x, y := rp*complex(math.Exp(-2*k*h), 0), rs1*complex(math.Exp(-2*k*shieldUp), 0)
		d := (1 + y) / (1 - x*y)
		u := (1 + x) / (1 - x*y)
		s := c.source(k)
		g := q * math.Pi * pcMu0 * s * s
		d2, u2 := real(d*cmplx.Conj(d)), real(u*cmplx.Conj(u))
		p.Force += g * k * d2 * -real(x)
		p.RPad += g * w * d2 * -imag(x)
		p.RShld += g * w * u2 * -imag(y)
		p.X += g * w * real((x+y+2*x*y)/(1-x*y))
		if k*seatUp < 40 {
			b := complex(q*pcMu0/2*k*s*math.Exp(-k*(seatUp-c.Shield)), 0) * u * ts
			for j, r := range rs {
				br[j] += b * complex(math.J1(k*r), 0)
				bz[j] += b * complex(math.J0(k*r), 0)
			}
		}
	}
	for j := range rs {
		p.Cabin = math.Max(p.Cabin, math.Sqrt(math.Pow(cmplx.Abs(br[j]), 2)+math.Pow(cmplx.Abs(bz[j]), 2)))
	}
	return p
}

// cabinLimit is the public exposure limit (ICNIRP 2010, 25 Hz to
// 3 kHz; its slightly looser value below 25 Hz is not used) [T rms].
func cabinLimit(f float64) float64 {
	if f <= 400 {
		return 2e-4
	}
	return 8e-2 / f
}

// Craft is one design.
type Craft struct {
	Coil    PadCoil
	FanWide float64 // fan diameter with its duct wall [m]
	Battery float64 // [kg]
	Clear   float64 // hull above the pad [m]
}

// Sized is the craft with every weight closed.
type Sized struct {
	Mass                                     float64
	KgCoil, KgShield, KgCap, KgFans, KgWater float64
	Fans                                     int
	FanArea, FanPower, FanAir, Diameter      float64 // [m²], hover [W], air speed at the exit [m/s], [m]
	NI, CoilKg1, RCoil, LCoil                float64 // ampere-turns rms; bare conductor kg; one-turn R and self L
	Pad                                      PadPoint
	Bounce                                   float64 // vertical oscillation at constant current [Hz]
	Tilt                                     float64 // righting over tipping torque, each arc of the ring taken as a spring
	Turns, Volts, Amps, C, VCap              float64 // coil circuit, rms
	PadPower                                 float64 // coil circuit from kronspice [W]
	BusVolts                                 float64 // bus in hover flight [V]
	FlyMin, FloatMin                         float64
	Residual                                 float64
}

const columnW = 22.5e3 // column supply with its losses, replaced by the evolved value in reports

func ringL(a, t, w float64) float64 { return pcMu0 * a * (math.Log(8*a/(0.2235*(t+w))) - 2) }

// Size closes the weight and sizes the fans, coil and capacitor.
func (c Craft) Size() (Sized, error) {
	var s Sized
	mid := hullR + 0.05 + c.FanWide/2
	s.Fans = int(math.Pi / math.Asin(c.FanWide/2/mid))
	disc := 0.92 * c.FanWide / 2
	s.FanArea = float64(s.Fans) * math.Pi * disc * disc * 0.96 // hub
	s.Diameter = 2 * (hullR + 0.05 + c.FanWide)
	s.KgShield = 2700 * math.Pi * hullR * hullR * c.Coil.Shield
	s.Pad = c.Coil.At(c.Clear + coilRise)
	if s.Pad.Force <= 0 {
		return s, fmt.Errorf("the pad attracts the coil")
	}
	wire := 2 * math.Pi * c.Coil.R
	m := fixedKg() + c.Battery + s.KgShield
	for range 200 {
		w := m * gEarth
		s.NI = math.Sqrt(w / s.Pad.Force)
		area := s.NI / c.Coil.J
		s.CoilKg1 = 2700 * area * wire
		s.KgCoil = coilOver * s.CoilKg1
		s.RCoil = acFactor * rhoAlHot * wire / area
		thick := coilOver * area / c.Coil.Width
		s.LCoil = ringL(c.Coil.R, thick, c.Coil.Width)
		s.KgCap = (s.LCoil + s.Pad.X/(2*math.Pi*c.Coil.F)) * s.NI * s.NI / capJkg
		s.KgWater = s.NI * s.NI * (s.RCoil + s.Pad.RShld) * coolSec / boil
		s.FanPower = math.Pow(w, 1.5) / math.Sqrt(4*rhoAir*s.FanArea) / fanEff
		s.KgFans = s.FanPower*math.Pow(fanMargin, 1.5)*motorKg + ductDisc*s.FanArea + ductRim*math.Pi*s.Diameter
		next := fixedKg() + c.Battery + s.KgShield + s.KgCoil + s.KgCap + s.KgFans + s.KgWater
		if next > 5e4 || math.IsNaN(next) {
			return s, fmt.Errorf("the weight does not close")
		}
		if math.Abs(next-m) < 1e-9*m {
			m = next
			break
		}
		m = next
	}
	s.Mass = m
	s.FanAir = math.Sqrt(m * gEarth / (rhoAir * s.FanArea))
	h, dh := c.Clear+coilRise, 1e-3
	kz := s.NI * s.NI * (c.Coil.At(h-dh).Force - c.Coil.At(h+dh).Force) / (2 * dh)
	s.Bounce = math.Sqrt(math.Max(kz, 0)/m) / (2 * math.Pi)
	s.Tilt = kz * c.Coil.R * c.Coil.R / 2 / (m * gEarth * cgUp)
	// whole turns: as many as a 720 V rms inverter fundamental drives
	r1 := s.RCoil + s.Pad.RPad + s.Pad.RShld
	s.Turns = math.Max(1, math.Floor(4/math.Pi*busVolts/math.Sqrt2/(r1*s.NI)))
	s.Amps = s.NI / s.Turns
	s.Volts = s.Amps * r1 * s.Turns * s.Turns
	s.C = 1 / (math.Pow(2*math.Pi*c.Coil.F, 2)*s.LCoil + 2*math.Pi*c.Coil.F*s.Pad.X) / (s.Turns * s.Turns)
	s.VCap = s.Amps / (2 * math.Pi * c.Coil.F * s.C)
	return s, nil
}

// circuit is the coil's drive and the flight bus.
func (c Craft) circuit(s Sized) (*circuit.Circuit, error) {
	n2 := s.Turns * s.Turns
	b := circuit.NewBuilder("Pad coil and flight bus")
	b.Add(circuit.Element{Name: "VINV", Kind: circuit.VoltageSource, ACMag: s.Volts}, "a", "0")
	b.Capacitor("CS", "a", "b", s.C)
	b.Inductor("LS", "b", "c", (s.LCoil+s.Pad.X/(2*math.Pi*c.Coil.F))*n2)
	b.Resistor("RCOIL", "c", "d", s.RCoil*n2)
	b.Resistor("RPAD", "d", "e", s.Pad.RPad*n2)
	b.Resistor("RSHLD", "e", "0", s.Pad.RShld*n2)
	// pack: 5 % drop at its rated power
	pmax := c.Battery * packW
	b.Add(circuit.Element{Name: "VBAT", Kind: circuit.VoltageSource, HasDC: true, Value: busVolts}, "x", "0")
	b.Resistor("RBAT", "x", "bus", 0.05*busVolts*busVolts/pmax)
	b.Resistor("RFLY", "bus", "0", busVolts*busVolts/(s.FanPower+columnW+hotelW))
	return b.Build()
}

// Measure sizes the craft and runs its circuit in kronspice.
func (c Craft) Measure(opt analysis.Options) (Sized, error) {
	s, err := c.Size()
	if err != nil {
		return s, err
	}
	ck, err := c.circuit(s)
	if err != nil {
		return s, err
	}
	r, err := analysis.AC(ck, analysis.ACSpec{Variation: "lin", Points: 1, FStart: c.Coil.F, FStop: c.Coil.F}, opt)
	if err != nil {
		return s, err
	}
	i, _ := r.ElementCurrent("LS")
	s.PadPower = s.Volts * real(i[0])
	heat := 0.
	for _, e := range ck.Elements {
		switch e.Name {
		case "RCOIL", "RPAD", "RSHLD":
			heat += e.Value * math.Pow(cmplx.Abs(i[0]), 2)
		}
	}
	s.Residual = (s.PadPower - heat) / s.PadPower
	op, err := analysis.OP(ck, opt)
	if err != nil {
		return s, err
	}
	s.BusVolts, _ = op.Voltage("bus")
	use := c.Battery * packWh * packUse * 60 // [W·min]
	s.FlyMin = use / (s.FanPower + columnW + hotelW)
	s.FloatMin = use / (s.PadPower/0.95 + columnW + hotelW)
	return s, nil
}

const (
	craftClear = 0.10 // clearance over the pad [m], declared
	flyWanted  = 10.  // least hover flight [min], declared
)

var craftSpace = evo.Space{
	{Name: "coil_radius_m", Min: 0.8, Max: 1.9},
	{Name: "coil_width_m", Min: 0.05, Max: 0.6},
	{Name: "coil_Hz", Min: 20, Max: 3000},
	{Name: "coil_A_per_m2", Min: 0.5e6, Max: 10e6},
	{Name: "shield_m", Min: 1e-3, Max: 30e-3},
	{Name: "fan_m", Min: 0.3, Max: 2.5},
	{Name: "battery_kg", Min: 100, Max: 5000},
}

func craftFrom(x []float64) Craft {
	return Craft{Coil: PadCoil{x[0], x[1], x[2], x[3], x[4]}, FanWide: x[5], Battery: x[6], Clear: craftClear}
}

// CraftDesign is one design on the front.
type CraftDesign struct {
	Craft
	S Sized
}

// EvolveCraft runs NSGA-II for power on the pad and width; weight counts through both.
func EvolveCraft(pop, gens int, seed uint64, log func(string)) ([]CraftDesign, error) {
	ob := func(name string, con bool, f func(c Craft, s Sized) float64) evo.Objective {
		return evo.Objective{Name: name, Weight: 1, Constraint: con, Eval: func(e *evo.Eval) (float64, error) {
			r, err := e.Memo("craft", func() (any, error) { return craftFrom(e.Values).Measure(e.AnalysisOptions()) })
			if err != nil {
				return 0, err
			}
			return f(craftFrom(e.Values), r.(Sized)), nil
		}}
	}
	over := func(x float64) float64 { return math.Max(0, x) }
	prob := evo.Problem{Space: craftSpace,
		Build: func(x []float64) (*circuit.Circuit, error) {
			c := craftFrom(x)
			s, err := c.Size()
			if err != nil {
				return nil, err
			}
			return c.circuit(s)
		},
		Objectives: []evo.Objective{
			ob("pad power [100 kW]", false, func(_ Craft, s Sized) float64 { return s.PadPower / 1e5 }),
			ob("width [m]", false, func(_ Craft, s Sized) float64 { return s.Diameter }),
			ob("flight under 10 minutes", true, func(_ Craft, s Sized) float64 { return over(1 - s.FlyMin/flyWanted) }),
			ob("battery over its power", true, func(c Craft, s Sized) float64 {
				return over((s.FanPower*math.Pow(fanMargin, 1.5)+columnW+hotelW)/(c.Battery*packW) - 1)
			}),
			ob("field in the cabin over the public limit", true, func(c Craft, s Sized) float64 {
				return over(s.Pad.Cabin*s.NI/cabinLimit(c.Coil.F) - 1)
			}),
			ob("coil outside the hull or into the column", true, func(c Craft, _ Sized) float64 {
				return over(c.Coil.R+c.Coil.Width/2-1.95) + over(0.4-c.Coil.R+c.Coil.Width/2)
			}),
			ob("righting torque under twice the tipping one", true, func(_ Craft, s Sized) float64 { return over(2/math.Max(s.Tilt, 1e-9) - 1) }),
			ob("coil thicker than 5 cm", true, func(c Craft, s Sized) float64 {
				return over(coilOver*s.NI/c.Coil.J/c.Coil.Width/0.05 - 1)
			}),
		}}
	st, err := evo.Run(context.Background(), prob, evo.Options{Population: pop, Generations: gens, Seed: seed, Algorithm: evo.NSGA2, Sigma: 0.15, Timeout: 60 * time.Second}, nil,
		func(st *evo.State) error {
			if h := st.History[len(st.History)-1]; log != nil && h.Generation%60 == 0 {
				log(fmt.Sprintf("generation %d: %d designs on the front, %d failed, %d timed out", h.Generation, h.FrontSize, h.Failed, h.TimedOut))
			}
			return nil
		})
	if err != nil {
		return nil, err
	}
	var out []CraftDesign
	for _, ind := range evo.ParetoFront(st.Population) {
		c := craftFrom(ind.Values)
		s, err := c.Measure(analysis.Options{})
		if err != nil {
			return nil, err
		}
		if s.FlyMin < flyWanted*(1-1e-9) {
			continue
		}
		out = append(out, CraftDesign{c, s})
	}
	sort.Slice(out, func(i, j int) bool { return out[i].S.Diameter < out[j].S.Diameter })
	return out, nil
}

// Pick takes the design nearest the best of each objective, each scaled by its
// range on the front.
func Pick(d []CraftDesign) CraftDesign {
	val := func(x CraftDesign) [2]float64 { return [2]float64{x.S.PadPower, x.S.Diameter} }
	lo, hi := val(d[0]), val(d[0])
	for _, x := range d {
		for i, v := range val(x) {
			lo[i], hi[i] = math.Min(lo[i], v), math.Max(hi[i], v)
		}
	}
	best, bd := d[0], math.Inf(1)
	for _, x := range d {
		s := 0.
		for i, v := range val(x) {
			s += math.Pow((v-lo[i])/(hi[i]-lo[i]+1e-12), 2)
		}
		if s < bd {
			best, bd = x, s
		}
	}
	return best
}

// OwnPush is a push available from the craft's own fields [N].
type OwnPush struct {
	Name  string
	Force float64
}

// OwnPushes lists what the column and its fields can give, best cases.
func OwnPushes(p PrimaryPoint) []OwnPush {
	e := 3e6 // air breaks down [V/m]
	return []OwnPush{
		{"column's E×B inside the hull, average", 0},
		{"all 20 kW of the ball sent down as light, P/c", p.Ball / pcC},
		{"1 kA along the whole column in the Earth's field, returning inside the hull", 0},
		{"wind of ions under the whole hull at air's breakdown field (upper bound 9/8·ε0·E²·A)", 9. / 8 * pcEps0 * e * e * math.Pi * hullR * hullR},
	}
}

// CraftReport is the whole result.
type CraftReport struct {
	Primary   Primary
	Drive     PrimaryPoint
	Secondary struct{ Turns, Below, Above, A, Len, Freq, CFoot float64 }
	Ball      struct{ Turns, R, Len, C, L, T, Ohm float64 }
	Layers    []struct {
		Name        string
		Area, Thick float64
		C           float64
	}
	Fixed   []MassItem
	Pick    CraftDesign
	Front   []CraftDesign
	Heights []struct{ Clear, Power, NI, Bounce float64 }
	Own     []OwnPush
}

const (
	craftPop  = 100
	craftGens = 240
	craftSeed = 20261222
)

func buildCraft(log func(string)) (*CraftReport, error) {
	var r CraftReport
	c := DefaultCraftColumn()
	var err error
	if r.Primary, r.Drive, err = c.EvolvePrimary(40, 40, craftSeed); err != nil {
		return nil, err
	}
	s := &r.Secondary
	s.Turns, s.A, s.Len, s.Freq, s.CFoot = c.SecondaryTurns(), c.A, c.Len, c.Ball.F, c.CFoot
	s.Below, s.Above = c.density()
	_, rp, l := c.Ball.branch(c.Ball.T0)
	r.Ball.Turns, r.Ball.R, r.Ball.Len, r.Ball.C, r.Ball.L, r.Ball.T, r.Ball.Ohm = c.Ball.Turns, c.Ball.CoilR, c.Ball.CoilLen, c.Ball.C, l, c.Ball.T0, rp
	for _, q := range DefaultLayeredColumn().Layers {
		r.Layers = append(r.Layers, struct {
			Name        string
			Area, Thick float64
			C           float64
		}{q.Name, q.Area, q.Thick, q.C()})
	}
	r.Fixed = FixedMass()
	if r.Front, err = EvolveCraft(craftPop, craftGens, craftSeed, log); err != nil {
		return nil, err
	}
	if len(r.Front) == 0 {
		return nil, fmt.Errorf("no design meets every constraint")
	}
	r.Pick = Pick(r.Front)
	for _, h := range []float64{0.02, 0.05, 0.1, 0.2, 0.5, 1} {
		d := r.Pick
		p := d.Coil.At(h + coilRise)
		ni2 := d.S.Mass * gEarth / p.Force
		e := 1e-3
		kz := ni2 * (d.Coil.At(h+coilRise-e).Force - d.Coil.At(h+coilRise+e).Force) / (2 * e)
		r.Heights = append(r.Heights, struct{ Clear, Power, NI, Bounce float64 }{h, ni2 * (d.S.RCoil + p.RPad + p.RShld), math.Sqrt(ni2), math.Sqrt(kz/d.S.Mass) / (2 * math.Pi)})
	}
	r.Own = OwnPushes(r.Drive)
	return &r, nil
}

func writeCraft(out io.Writer) error {
	r, err := buildCraft(func(s string) { fmt.Fprintln(out, "  "+s) })
	if err != nil {
		return err
	}
	p, q := r.Primary, r.Drive
	fmt.Fprintf(out, "\nColumn at %.2f kHz\n", r.Secondary.Freq/1e3)
	fmt.Fprintf(out, "  secondary: %.0f turns, radius %.2f m, %.1f m tall (%.0f turns/m below the deck, %.0f above)\n", r.Secondary.Turns, r.Secondary.A, r.Secondary.Len, r.Secondary.Below, r.Secondary.Above)
	fmt.Fprintf(out, "  primary (evolved): %.0f turns of %.1f mm tube, radius %.3f m, %.2f m long, starting %.2f m above the foot\n", p.Turns, p.Tube*1e3, p.R, p.Len, p.Bottom)
	fmt.Fprintf(out, "    %.3f mH, %.3f Ω, coupling %.3f, series capacitor %.3f nF at %.1f kV peak; inverter %.0f V, %.1f A peak\n", q.Lp*1e3, q.Rp, q.KTotal, q.Cp*1e9, q.VCap/1e3, q.VSource, q.Ip)
	fmt.Fprintf(out, "    input %.2f kW: ball %.2f, primary loss %.2f; books close to %.1e\n", q.Input/1e3, q.Ball/1e3, q.LossPrimary/1e3, q.Residual)
	fmt.Fprintf(out, "    top %.1f kV, floor plates %.2f kV, column current %.2f A peak; E×B at the deck %.2f to %.1f kW, reverse above the primary %.2f %% of the mean\n", q.VTop/1e3, q.VFoot/1e3, q.ISec, q.FlowLo/1e3, q.FlowHi/1e3, 100*q.Reverse)
	for _, l := range r.Layers {
		fmt.Fprintf(out, "  %s quartz layer: %.0f m² × %.1f mm, %.2f nF\n", l.Name, l.Area, l.Thick*1e3, l.C*1e9)
	}
	fmt.Fprintf(out, "  all three in parallel: %.2f nF\n", r.Secondary.CFoot*1e9)
	fmt.Fprintf(out, "  ball coil: %.0f turns, radius %.2f m, %.2f m long, %.2f mH, %.3f nF across it; ball %.0f K, %.0f Ω\n", r.Ball.Turns, r.Ball.R, r.Ball.Len, r.Ball.L*1e3, r.Ball.C*1e9, r.Ball.T, r.Ball.Ohm)

	fmt.Fprintf(out, "\nLift from the craft's own fields\n")
	for _, o := range r.Own {
		fmt.Fprintf(out, "  %-88s %.3g N\n", o.Name, o.Force)
	}
	c, s := r.Pick.Craft, r.Pick.S
	fmt.Fprintf(out, "  needed: %.0f N\n\nEvolved craft (one of %d on the front, population %d, %d generations, seed %d)\n", s.Mass*gEarth, len(r.Front), craftPop, craftGens, craftSeed)
	fmt.Fprintf(out, "  weight %.0f kg: fixed %.0f, battery %.0f, fans %.0f, pad coil %.0f, its capacitor %.0f, shield %.0f, cooling water %.0f\n", s.Mass, fixedKg(), c.Battery, s.KgFans, s.KgCoil, s.KgCap, s.KgShield, s.KgWater)
	for _, m := range r.Fixed {
		fmt.Fprintf(out, "    %-50s %4.0f kg\n", m.Name, m.Kg)
	}
	fmt.Fprintf(out, "  floating %.0f cm over a %.0f mm aluminium pad: ring %.2f m mean radius, %.0f mm wide, %.0f turns, %.1f Hz\n", c.Clear*100, padThick*1e3, c.Coil.R, c.Coil.Width*1e3, s.Turns, c.Coil.F)
	fmt.Fprintf(out, "    %.1f kA-turns rms: %.0f A, %.0f V, series capacitor %.1f µF at %.2f kV rms; %.1f A/mm²\n", s.NI/1e3, s.Amps, s.Volts, s.C*1e6, s.VCap/1e3, c.Coil.J/1e6)
	ni2 := s.NI * s.NI
	fmt.Fprintf(out, "    power %.1f kW: coil %.1f, pad %.1f, shield %.1f; books close to %.1e; bounce %.2f Hz; righting torque %.1f times the tipping one; %.0f minutes on the battery, %.0f on the water\n    the lift pulses between 0 and twice the weight at %.0f Hz, shaking a stiff craft by ±%.2f mm\n", s.PadPower/1e3, ni2*s.RCoil/1e3, ni2*s.Pad.RPad/1e3, ni2*s.Pad.RShld/1e3, s.Residual, s.Bounce, s.Tilt, s.FloatMin, coolSec/60, 2*c.Coil.F, 1e3*gEarth/math.Pow(4*math.Pi*c.Coil.F, 2))
	fmt.Fprintf(out, "    shield %.1f mm; field at the cabin floor %.3f mT against the public limit %.3f mT\n", c.Coil.Shield*1e3, s.Pad.Cabin*s.NI*1e3, cabinLimit(c.Coil.F)*1e3)
	fmt.Fprintf(out, "  flying: %d ducted fans of %.2f m round the hull, %.2f m across in all, %.2f m² of disc; %.0f kW to hover, air leaves at %.0f m/s; %.1f minutes, bus %.0f V\n", s.Fans, c.FanWide*0.92, s.Diameter, s.FanArea, s.FanPower/1e3, s.FanAir, s.FlyMin, s.BusVolts)
	fmt.Fprintf(out, "\nSame craft at other heights over the pad\n")
	for _, h := range r.Heights {
		fmt.Fprintf(out, "  %5.0f cm: %8.0f kW, %.0f kA-turns, bounce %.2f Hz\n", h.Clear*100, h.Power/1e3, h.NI/1e3, h.Bounce)
	}
	fmt.Fprintf(out, "\nFront, narrowest to widest\n")
	for i, d := range r.Front {
		if i%max(1, len(r.Front)/12) == 0 {
			fmt.Fprintf(out, "  %.2f m across, %.0f kg, pad %.0f kW, fans %.0f kW, battery %.0f kg\n", d.S.Diameter, d.S.Mass, d.S.PadPower/1e3, d.S.FanPower/1e3, d.Battery)
		}
	}
	return nil
}

func writeCraftJSON(out io.Writer) error {
	r, err := buildCraft(nil)
	if err != nil {
		return err
	}
	return json.NewEncoder(out).Encode(r)
}
