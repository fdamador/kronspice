// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"encoding/json"
	"fmt"
	"io"
	"math"
	"math/cmplx"
	"strings"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
	"github.com/fdamador/kronspice/netlist"
)

// What the ship's Tesla coil needs to reach a megavolt and more at its top
// (user, 2026-12-23): power, primary, build-up, and what breaks down first. A
// study of the one-column design of widefloor.go, with its three-coil variant.
//
// An open quarter-wave column of natural impedance Z0 stores its wave with the
// foot resistance R = πZ0/4Q, so V_top² = 8·P·Q·Z0/π and I_foot = V/Z0. With
// a matched load at the top nothing is stored: V² = 2·P·Z0.
//
// Declared: the primary of the drawing (4 turns, 0.95 m across, 0.1 m apart, of
// 2 cm tube, tuned by a series capacitor); air breaks down at 3 MV/m times its
// relative density; the round wires double the field of a smooth winding (exact
// for half-round ridges on a plane); dry air at 10 bar holds 15 MV/m, below its
// Paschen value of about 25 for the electrodes' roughness.

const (
	mvAir   = 3e6  // [V/m]
	mvWire  = 2.   // wire ridges
	mvPress = 15e6 // 10 bar of dry air [V/m]
	mvPriR  = 0.475
	mvPriN  = 4
	mvPriZ  = 0.13 // first turn above the foot [m]
	mvPriD  = 0.1
	mvTube  = 0.01 // tube radius [m]
	mvRho   = 1.72e-8
	mvWireD = 2.4e-3 // wire [m], 0.7 of the closer pitch
)

// MVColumn is the wide-floor column with its real primary; N ladder sections.
type MVColumn struct {
	SwapColumn
	CFl float64 // floor layers [F]
	N   int
}

// NewMVColumn is the ship's column with all switches closed.
func NewMVColumn() MVColumn {
	w := WideFloor()
	return MVColumn{SwapColumn: w.SwapColumn, CFl: w.CFloor(LayerSetting{}), N: 40}
}

// Z0 is the natural impedance.
func (m MVColumn) Z0() float64 { _, _, z, _ := m.Line(); return z }

// Power is what the winding loses with v at an open top.
func (m MVColumn) Power(v float64) float64 { return v * v * math.Pi / (8 * m.Q * m.Z0()) }

// Open and Lit are the top voltages for the power p.
func (m MVColumn) Open(p float64) float64 { return math.Sqrt(8 * p * m.Q * m.Z0() / math.Pi) }

// Lit is with the matched globe.
func (m MVColumn) Lit(p float64) float64 { return math.Sqrt(2 * p * m.Z0()) }

// WireQ is the Q of the copper alone: solid round wire with skin effect, and
// neighbouring turns taken to triple it (declared; Medhurst's coils of this
// shape lie near there).
func (m MVColumn) WireQ() float64 {
	f := m.Freq()
	n1, n2 := m.Turns/m.Len, m.above().Turns/m.Len
	l1, _, _, _ := m.Line()
	l2, _, _, _ := m.above().Line()
	d := math.Sqrt(mvRho / (math.Pi * f * pcMu0))
	r := 3 * mvRho / (math.Pi * mvWireD * d) * 2 * math.Pi * m.A
	// loss and energy weighted by cos² of the electrical height
	a := m.Deck * math.Sqrt(l1) * math.Sqrt(l1) / (m.Deck*l1 + (m.Len-m.Deck)*l2) * math.Pi / 2
	w1 := (a + math.Sin(2*a)/2) / a / 2
	b := math.Pi/2 - a
	w2 := (b - math.Sin(2*a)/2) / b / 2
	loss := r * (n1*m.Deck*w1 + n2*(m.Len-m.Deck)*w2)
	return 2 * math.Pi * f * (l1*m.Deck*w1 + l2*(m.Len-m.Deck)*w2) / loss
}

// Primary returns its inductance and its mutual with each ladder section.
func (m MVColumn) Primary() (lp float64, ms []float64) {
	for i := range mvPriN {
		for j := range mvPriN {
			if i == j {
				lp += pcMu0 * mvPriR * (math.Log(8*mvPriR/mvTube) - 2)
			} else {
				lp += em.MutualCircles(mvPriR, mvPriR, math.Abs(float64(i-j))*mvPriD)
			}
		}
	}
	dz := m.Len / float64(m.N)
	up := m.above().Turns
	for k := range m.N {
		const sub = 8
		s := 0.
		for q := range sub {
			z := (float64(k) + (float64(q)+0.5)/sub) * dz
			n := m.Turns / m.Len
			if z > m.Deck {
				n = up / m.Len
			}
			for i := range mvPriN {
				s += n * dz / sub * em.MutualCircles(m.A, mvPriR, math.Abs(z-mvPriZ-float64(i)*mvPriD))
			}
		}
		ms = append(ms, s)
	}
	return lp, ms
}

// netlist writes column, floor and primary; load is at the top (0: open),
// drive the primary's source: a voltage through its capacitor, or a current
// (the converter's regulated output, when drive starts with SIN).
func (m MVColumn) netlist(load float64, drive string) string {
	var b strings.Builder
	l1, c1, _, _ := m.Line()
	l2, c2, _, _ := m.above().Line()
	f := m.Freq()
	w := 2 * math.Pi * f
	dz := m.Len / float64(m.N)
	lp, ms := m.Primary()
	src := fmt.Sprintf("V1 p0 0 %s\nCP p0 p1 %.9g\nRP p1 p2 0.01\n", drive, 1/(w*w*lp))
	if strings.HasPrefix(drive, "SIN") {
		src = "I1 0 p2 " + drive + "\n"
	}
	fmt.Fprintf(&b, "* megavolt column\n%sLP p2 0 %.9g\nCF n0 0 %.9g\nRF n0 0 1e9\n", src, lp, m.CFl)
	for k := range m.N {
		l, c := l1, c1
		if (float64(k)+0.5)*dz > m.Deck {
			l, c = l2, c2
		}
		cs := c * dz
		if k == m.N-1 {
			cs /= 2
		}
		fmt.Fprintf(&b, "R%d n%d m%d %.9g\nL%d m%d n%d %.9g\nC%d n%d 0 %.9g\n", k, k, k, w*l*dz/m.Q, k, k, k+1, l*dz, k, k+1, cs)
		if kk := ms[k] / math.Sqrt(lp*l*dz); kk > 1e-6 {
			fmt.Fprintf(&b, "K%d LP L%d %.9g\n", k, k, kk)
		}
	}
	if load > 0 {
		fmt.Fprintf(&b, "RT n%d 0 %.9g\n", m.N, load)
	}
	return b.String()
}

func mvBuild(s string) (*circuit.Circuit, error) {
	d, err := netlist.ParseString(s + ".end\n")
	if err != nil {
		return nil, err
	}
	return circuit.FromDeck(d)
}

// MVPoint is the steady state at one frequency per volt at the primary.
type MVPoint struct {
	F        float64
	Vp, Ip   float64 // primary, peak, at the wanted top voltage
	Foot, In float64 // foot current [A], power in [W]
	V, I     []float64
	Lo, Hi   float64 // flow V·I just below the deck [W]
	Turn     float64 // largest voltage between neighbouring turns [V]
}

// At tunes the drive to the peak near the quarter wave and scales to v at the
// top.
func (m MVColumn) At(v, load float64) (p MVPoint, err error) {
	c, err := mvBuild(m.netlist(load, "DC 0 AC 1"))
	if err != nil {
		return p, err
	}
	f0 := m.Freq()
	top := fmt.Sprintf("n%d", m.N)
	// the primary current's best frequency: largest top voltage per ampere
	sw, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 2001, FStart: 0.98 * f0, FStop: 1.02 * f0}, analysis.Options{})
	if err != nil {
		return p, err
	}
	vt, _ := sw.NodeVoltage(top)
	ip, _ := sw.ElementCurrent("lp")
	best := 0
	for i := range vt {
		if cmplx.Abs(vt[i]/ip[i]) > cmplx.Abs(vt[best]/ip[best]) {
			best = i
		}
	}
	if load > 0 {
		best = 1000
	}
	p.F = sw.Freq[best]
	k := complex(v/cmplx.Abs(vt[best]), 0)
	p.Vp, p.Ip = real(k), cmplx.Abs(k*ip[best])
	p.In = real(k*cmplx.Conj(k*ip[best])) / 2
	dz := m.Len / float64(m.N)
	var last complex128
	for j := 0; j <= m.N; j++ {
		x, _ := sw.NodeVoltage(fmt.Sprintf("n%d", j))
		vj := x[best] * k
		p.V = append(p.V, cmplx.Abs(vj))
		if j < m.N {
			i, _ := sw.ElementCurrent(fmt.Sprintf("l%d", j))
			ij := i[best] * k
			p.I = append(p.I, cmplx.Abs(ij))
			if j == m.N/2-1 {
				a, s := real(vj*cmplx.Conj(ij))/2, cmplx.Abs(vj*ij)/2
				p.Lo, p.Hi = a-s, a+s
			}
		}
		if j > 0 {
			n := m.Turns
			if (float64(j)-0.5)*dz > m.Deck {
				n = m.above().Turns
			}
			p.Turn = math.Max(p.Turn, cmplx.Abs(vj-last)/(n/m.Len*dz))
		}
		last = vj
	}
	p.Foot = p.I[0]
	return p, nil
}

// Rise runs the build-up from rest with the primary held at p's current, as a
// converter with a current limit does; returns the envelope.
func (m MVColumn) Rise(p MVPoint, stop float64) (t, top []float64, book float64, err error) {
	per := 1 / p.F
	// the trapezoidal rule rings slightly low; drive where it does
	f := p.F * math.Atan(math.Pi/60) / (math.Pi / 60)
	c, err := mvBuild(m.netlist(0, fmt.Sprintf("SIN(0 %.9g %.12g)", p.Ip, f)))
	if err != nil {
		return nil, nil, 0, err
	}
	w, err := analysis.Tran(c, analysis.TranSpec{Step: per / 60, Stop: stop, MaxStep: per / 60, UIC: true}, analysis.TranOptions{})
	if err != nil {
		return nil, nil, 0, err
	}
	v, ok := w.NodeVoltage(fmt.Sprintf("n%d", m.N))
	if !ok {
		return nil, nil, 0, fmt.Errorf("megavolt: no top voltage")
	}
	next, pk := per, 0.
	for i, x := range w.Time {
		if x > next {
			t, top = append(t, next-per/2), append(top, pk)
			pk, next = 0, next+per
		}
		pk = math.Max(pk, math.Abs(v[i]))
	}
	return t, top, math.Abs(w.Ledger.IntegrationMismatch) / w.Ledger.EnergyIn, nil
}

// SleeveField is the winding's surface field at the top for v there, against a
// sleeve of radius r, with the wire's ridges.
func (m MVColumn) SleeveField(v, r float64) float64 {
	return mvWire * v / (m.A * math.Log(r/m.A))
}

// widest: the smallest sleeve that holds v at a field e, with a winding of 1/e
// (2.718) of its radius.
func widest(v, e float64) float64 { return mvWire * v * math.E / e }

// spherePlane is the largest field on a sphere of radius r with its centre h
// from a plane, times r/V (image series, Maxwell).
func spherePlane(h, r float64) float64 {
	q, x, s := 1., 0., 0. // charge/(4πε0·r·V), offset from the centre
	for range 400 {
		// field at the sphere's nearest point from the charge and its image
		s += q / math.Pow(1-x/r, 2)
		d := 2*h - x
		s += q / math.Pow((d-r)/r, 2)
		q, x = q*r/d, r*r/d
	}
	return s
}

// airDensity is the standard atmosphere's, relative to sea level [h in m].
func airDensity(h float64) float64 {
	if h < 11000 {
		return math.Pow(1-h/44331, 4.2559)
	}
	return 0.2971 * math.Exp(-(h-11000)/6341.6)
}

// glowHeight is where a surface field e starts to break the air down.
func glowHeight(e float64) float64 {
	lo, hi := 0., 60e3
	for range 60 {
		h := (lo + hi) / 2
		if mvAir*airDensity(h) > e {
			lo = h
		} else {
			hi = h
		}
	}
	return lo
}

func writeMegavolt(out io.Writer) error { return megavoltReport(out, nil) }

func writeMegavoltJSON(out io.Writer) error {
	doc := map[string]any{}
	if err := megavoltReport(io.Discard, doc); err != nil {
		return err
	}
	return json.NewEncoder(out).Encode(doc)
}

func megavoltReport(out io.Writer, doc map[string]any) error {
	pf := func(f string, a ...any) { fmt.Fprintf(out, f, a...) }
	m := NewMVColumn()
	z := m.Z0()
	pf("The ship's Tesla coil at a megavolt and more\n\n")
	pf("1. The present coil at 20 kW (%.4g Ω, %.2f kHz, Q %.0f)\n", z, m.Freq()/1e3, m.Q)
	pf("  globe lit (matched): %.1f kV; globe off, top open: %.0f kV\n", m.Lit(20e3)/1e3, m.Open(20e3)/1e3)
	qw := m
	qw.Q = m.WireQ()
	pf("  the copper alone (%.1f mm wire) would allow Q %.0f and %.0f kV\n", mvWireD*1e3, qw.Q, qw.Open(20e3)/1e3)

	pf("\n2. Top voltage wanted, top open\n")
	lp, _ := m.Primary()
	pf("  primary: %d turns, %.2f m across, %.3g µH, series capacitor %.3g µF\n", mvPriN, 2*mvPriR, lp*1e6, 1e6/(math.Pow(2*math.Pi*m.Freq(), 2)*lp))
	ship := tcShip(1)
	var rows []map[string]any
	var one MVPoint
	for _, v := range []float64{0.5e6, 1e6, 1.5e6, 2e6} {
		p, err := m.At(v, 0)
		if err != nil {
			return err
		}
		if v == 1e6 {
			one = p
		}
		pf("  %.1f MV: %.4g kW (formula %.4g; at Q %.0f %.3g); foot %.3g A; primary %.3g kV, %.3g A peak at %.2f kHz; %.2g kV between turns; quartz %.3g V\n",
			v/1e6, p.In/1e3, m.Power(v)/1e3, qw.Q, qw.Power(v)/1e3, p.Foot, p.Vp/1e3, p.Ip, p.F/1e3, p.Turn/1e3, p.V[0])
		rows = append(rows, map[string]any{"v": v, "p": p.In})
	}
	pf("  the voltage goes as √power: twice the volts take four times the power\n")

	pf("\n3. The globe at 1 MV\n")
	p, err := m.At(1e6, z)
	if err != nil {
		return err
	}
	pf("  matched globe, E×B always up: %.3g MW in the globe (%.3g MW in), flow %.3g to %.3g MW\n", 1e12/(2*z)/1e6, p.In/1e6, p.Lo/1e6, p.Hi/1e6)
	p, err = m.At(1e6, 1e12/(2*20e3))
	if err != nil {
		return err
	}
	pf("  a 20 kW globe made to take only that at 1 MV (%.3g MΩ): %.3g kW in, flow %.3g to %+.3g MW: up and down again\n", 1e12/40e3/1e6, p.In/1e3, p.Lo/1e6, p.Hi/1e6)

	pf("\n4. Build-up from rest with the primary held at %.3g A (kronspice)\n", one.Ip)
	tt, vv, book, err := m.Rise(one, 6e-3)
	if err != nil {
		return err
	}
	last := vv[len(vv)-1]
	reach := func(x float64) float64 {
		for i := range vv {
			if vv[i] >= x*1e6 {
				return tt[i]
			}
		}
		return math.NaN()
	}
	pf("  63 %% after %.2f ms (Q/πf = %.2f), 95 %% after %.2f ms, %.4g MV at 6 ms; books %.1e\n", reach(1-math.Exp(-1))*1e3, m.Q/(math.Pi*m.Freq())*1e3, reach(0.95)*1e3, last/1e6, book)

	pf("\n5. What breaks down first, inside (air %.0f MV/m, wire ridges double the field)\n", mvAir/1e6)
	lim := mvAir / m.SleeveField(1, m.Sleeve)
	pf("  winding to the cabin's sleeve, %.2f m: %.3g MV/m at 1 MV; plain air gives way at %.0f kV\n", m.Sleeve, m.SleeveField(1e6, m.Sleeve)/1e6, lim/1e3)
	low := one.V[m.N/2]
	pf("  winding to the hull below the deck, %.1f m: %.3g MV/m at the deck (%.0f kV there)\n", m.Hull, m.SleeveField(low, m.Hull)/1e6, low/1e3)
	pf("  between turns: %.2g MV/m in the %.1f mm between wires\n", one.Turn/(m.Len/m.above().Turns-mvWireD)/1e6, (m.Len/m.above().Turns-mvWireD)*1e3)
	pf("  plain air at half its strength would need a sleeve of %.2f m radius round a coil of %.2f m; the cabin's floor is 2.95 m\n", widest(1e6, mvAir/2), widest(1e6, mvAir/2)/math.E)
	pl := mvPress / m.SleeveField(1, m.Sleeve)
	pf("  the sleeve sealed with dry air at 10 bar: holds up to %.3g MV, %.2g times 1 MV; %.0f kg of air\n", pl/1e6, pl/1e6, 12*math.Pi*(m.Sleeve*m.Sleeve-m.A*m.A)*2.6)
	et := 1e6 * 0.78 / (0.39 * 0.39)
	pf("  top cap, a 0.78 m ball in the 1.56 m dome: %.3g MV/m at 1 MV; plain air gives way at %.0f kV, 10 bar at %.3g MV\n", et/1e6, mvAir/et*1e3, mvPress/et)

	pf("  the idle top primary, %.3g m from the axis: %.3g MV/m on the winding at 1 MV if it stays grounded there, so it has to come out or float\n", mvPriR, m.SleeveField(1e6, mvPriR)/1e6)

	pf("\n6. The hull, charged through a rectifier\n")
	ch := 4 * math.Pi * pcEps0 * ship.capLength()
	w := ship.Mass * gravity
	for _, v := range []float64{1e6, 2e6} {
		s := tcShip(-v)
		q := ch * v
		pf("  %.0f MV: q %.3g mC, %.3g J, %.3g MV/m at the rim; air glows above %.1f km; fair-weather lift %.2g N of %.4g; hover needs %.3g C\n",
			v/1e6, q*1e3, q*v/2, s.RimField()/1e6, glowHeight(s.RimField())/1e3, q*100, w, w/100)
	}
	pf("  sea-level air holds %.3g MV on a smooth hull; the rectifier must block twice the voltage\n", mvAir*4*math.Pi*pcEps0*ship.A*ship.B/ch/1e6)
	tau := pcEps0 / airSigma
	pf("  air drains 1 %% in %.1f s: a burst of 10 ms at %.0f kW every %.1f s keeps it, %.2g kW on average\n", tau/100, m.Power(1e6)/1e3, tau/100, m.Power(1e6)*10e-3/(tau/100)/1e3)
	for _, c := range plasmaCases() {
		i := c.Leak(ship.capLength(), 1e6)
		pf("  %-37s 1 MV leaks %.3g A, %.3g kW\n", c.Name, i, i*1e3)
	}

	pf("\n7. Three coils\n")
	t := DefaultThreeCoils()
	top := t.Top(tcPower / tcCoils)
	st := tcStages()[:1]
	run, err := t.Run(tcShip(1), tau/ch, st, 12e-3, true)
	if err != nil {
		return err
	}
	h, _, _ := run.Window(12e-3, 20)
	pf("  tops at 1 MV: %.0f kW together; hull at 1 MV: %.0f kW (the circuit scales exactly with its drive)\n", tcPower/1e3*math.Pow(1e6/top, 2), tcPower/1e3*math.Pow(1e6/h, 2))
	for i := range run.T {
		if x, _, _ := run.Window(run.T[i], 5); run.T[i] > 1e-4 && x < 0.95*h {
			pf("  hull at 95 %% after %.1f ms\n", run.T[i]*1e3)
			break
		}
	}
	ps, pm := t.Potential()
	e := mvWire * 1e6 / (ps - pm) / (2 * math.Pi * pcEps0 * t.A)
	pf("  winding field %.3g MV/m at 1 MV\n", e/1e6)
	// the hull drawing: deck 4.07 m, dome at 2.5 m from the axis
	const deck = 4.07
	sn := math.Sqrt(1-math.Pow(2.5/2.95, 2)) / math.Sqrt(1-math.Pow(0.78/2.95, 2))
	pf("  the drawn hull is %.2f m high at 2.5 m from the axis and the cabin deck %.2f m: 5 m coils do not fit under the cabin\n", 4.22+2.55*sn, deck)
	const cap, foot = 0.6, 0.3
	hc := deck - (foot + 2.2 + cap*0.8)
	g := spherePlane(hc, cap) / cap
	pf("  2.2 m coils with 1.2 m balls on top, %.2f m from the deck to the ball's centre: %.3g MV/m at 1 MV; plain air gives way at %.0f kV\n", hc, g, mvAir/g/1e3)

	if doc != nil {
		doc["t"], doc["top"], doc["rows"] = tt, vv, rows
		doc["v"], doc["i"] = one.V, one.I
		doc["lit"], doc["open"] = m.Lit(20e3), m.Open(20e3)
		doc["hull"] = mvAir * 4 * math.Pi * pcEps0 * ship.A * ship.B / ch
		doc["limits"] = map[string]float64{"sleeve": lim, "press": pl, "cap": mvAir / et * 1e6, "cappress": mvPress / et * 1e6}
	}
	return nil
}
