// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"io"
	"math"
	"math/cmplx"
	"strings"
	"sync"

	"github.com/fdamador/kronspice/examples/flux_squeeze_ship/squeeze"
)

// What if the squeeze tube stood inside the Tesla coil, on its axis, from the
// ship's top to its floor, filled with helium (user question, 2026-12-24)?

const fullHeight = 5. // the coil's length [m]

// Inner is a conducting column on the coil's axis held at the foot's
// potential: the tube's return rods and its plasma.
type Inner struct {
	C   float64 // winding to column [F]
	L   float64 // share of the coil's inductance left
	Res float64 // series resistance it adds, over the coil's inductance [1/s]
}

// NewInner takes the column's outer conductor of radius b for the electric
// field and a plasma of radius bp and conductivity sigma for the magnetic one
// (rods along the axis do not circle the flux).
func NewInner(b, bp, sigma float64) *Inner {
	p := &Inner{C: 2 * math.Pi * squeeze.Eps0 * squeeze.Ship.Len / math.Log(squeeze.Ship.A/b), L: 1}
	if sigma > 0 {
		w := 2 * math.Pi * squeeze.Ship.F
		k := cmplx.Sqrt(complex(0, -w*squeeze.Mu0*sigma)) * complex(bp, 0)
		j0, j1 := squeeze.Bessel(k)
		l := 1 - complex(bp*bp/(squeeze.Ship.A*squeeze.Ship.A), 0)*(1-2*j1/(k*j0))
		p.L, p.Res = real(l), w*math.Abs(imag(l))
	}
	return p
}

// Freq is the loaded coil's quarter-wave frequency over the bare one's.
func (p *Inner) Freq() float64 {
	c := 1 / (4 * squeeze.Ship.F * squeeze.Ship.Z0)
	return 1 / math.Sqrt(p.L*(1+p.C/c))
}

// Match is the globe resistance that takes the loaded coil's whole wave [Ω].
func (p *Inner) Match() float64 {
	return squeeze.Ship.Z0 * math.Sqrt(p.L/(1+p.C*4*squeeze.Ship.F*squeeze.Ship.Z0))
}

// tall decodes a tube for gas g with at most kV in its bank, driven by marx
// generators in parallel.
func tall(g squeeze.Gas, length, kV, marx float64) func([]float64) squeeze.Tube {
	return func(x []float64) squeeze.Tube {
		t := decode(x)
		a, tc := t.Core.R, t.Core.C*t.CoreL(t.Core.R)
		e := t.Bank()
		t.Gas, t.Len = g, length
		t.V0 = 5e3 * math.Pow(kV/5, x[4])
		// a Marx generator above 40 kV: stages in series, each with its own leads
		n := math.Ceil(t.V0/40e3 - 1e-9)
		t.Le, t.Re = t.Le*n/marx, t.Re*n/marx
		if length > 1 { // 1 to 100 kJ, pickup time 0.1 to 30 µs
			e = 1e3 * math.Pow(100, x[5])
			tc = math.Pow(1e-7*math.Pow(300, x[7]), 2)
		}
		t.C = 2 * e / (t.V0 * t.V0)
		t.Core = squeeze.Core{R: a, C: tc / t.CoreL(a), Res: squeeze.RhoCu * 2 * math.Pi * a / (length * 3e-4)}
		return t
	}
}

func runColumn(out io.Writer) error {
	pf := func(f string, a ...any) { fmt.Fprintf(out, f, a...) }
	line := func(n string, t squeeze.Tube, r squeeze.Result) {
		end := r.Points[len(r.Points)-1].T
		pf("  %-40s %6.1f %6.2f %6.2f %6.0f %8.0f %6.0f %7.3g %6.2f %7.2f %8.1f %7.2f %7.1g\n", n, t.R0*1e3, t.Fill/squeeze.Torr, t.B0, t.V0/1e3, t.Bank(),
			r.PeakI/1e3, r.Peak.B, r.CR, end*1e6, r.Core, 100*r.Core/t.Spent(), r.Closed)
	}
	head := func() {
		pf("  %-40s %6s %6s %6s %6s %8s %6s %7s %6s %7s %8s %7s %7s\n", "", "R mm", "Torr", "seed T", "kV", "bank J", "kA", "peak T", "CR", "µs", "out J", "share %", "books")
	}
	pf("1. Helium in place of hydrogen, the short tube (25 cm) with its pickup coil inside\n")
	head()
	t := Flux()
	line("hydrogen, the design", t, t.Run())
	t.Gas = squeeze.Helium
	line("helium, same pressure", t, t.Run())
	t.Fill /= 2
	line("helium, same mass", t, t.Run())
	for _, c := range []struct {
		n   string
		eta float64
	}{{"same mass, light of its lines trapped", 1}, {"the same, twice the resistivity", 2}} {
		u := t
		u.Gas.Exc, u.EtaMul = nil, c.eta
		line(c.n, u, u.Run())
	}
	w := Flux()
	w.Gas.Exc, w.Gas.F = []float64{10.2}, []float64{.416}
	line("hydrogen, its lines not trapped", w, w.Run())

	pf("\n2. A Marx generator (40 kV stages in series, 50 nH and 3 mΩ each) for the short tube, hydrogen, 1,080 J\n")
	head()
	for _, n := range []float64{1, 2, 5} {
		u := Flux()
		u.V0, u.C, u.Le, u.Re = u.V0*n, u.C/(n*n), u.Le*n, u.Re*n
		line(fmt.Sprintf("the design's tube, %.0f stages", n), u, u.Run())
	}
	type job struct {
		n string
		t squeeze.Tube
		r squeeze.Result
	}
	evolve := func(length, want, most, marx float64, gs []squeeze.Gas, kvs []float64) {
		js := make([]job, len(gs)*len(kvs))
		var wg sync.WaitGroup
		for i := range js {
			wg.Add(1)
			go func() {
				defer wg.Done()
				g, kv := gs[i/len(kvs)], kvs[i%len(kvs)]
				t, r := search(tall(g, length, kv, marx), want, most, 2, 40)
				js[i] = job{fmt.Sprintf("%s, evolved, to %.0f kV", g.Name, kv), t, r}
			}()
		}
		wg.Wait()
		for _, j := range js {
			line(j.n, j.t, j.r)
		}
	}
	evolve(.25, 60, 1200, 1, []squeeze.Gas{squeeze.Hydrogen}, []float64{40, 80, 200})

	pf("\n3. The tube 5 m long, floor to top\n")
	head()
	x := Flux().Stretch(20)
	x.Core.C, x.Core.Res = x.Core.C*20, x.Core.Res/20
	line("hydrogen, the design ×20", x, x.Run())
	evolve(fullHeight, 60, 20e3, 1, []squeeze.Gas{squeeze.Hydrogen, squeeze.Helium}, []float64{40, 200, 800})

	pf("\n4. The column in the Tesla coil: 78 J from the primary, globe dark, primary tuned to the loaded coil\n")
	pf("  %-52s %8s %8s %8s %9s\n", "", "pF", "f kHz", "top MV", "E MV/m")
	b := Flux().Rw
	show := func(n string, p *Inner, short float64) error {
		pk, f, c, e := 0., squeeze.Ship.F, 0., 0.
		for _, tune := range []float64{.9, .95, 1, 1.05} {
			q := Ring{Energy: 77.9, Turns: 4, N: 20, Tune: tune, Inner: p, Globe: short}
			o, err := q.Run(2e-4)
			if err != nil {
				return err
			}
			pk = math.Max(pk, o.Peak)
		}
		if p != nil {
			f, c = squeeze.Ship.F*p.Freq(), p.C
			e = pk / (b * math.Log(squeeze.Ship.A/b))
		}
		pf("  %-52s %8.0f %8.1f %8.3g %9.3g\n", n, c*1e12, f/1e3, pk/1e6, e/1e6)
		return nil
	}
	for _, c := range []struct {
		n     string
		p     *Inner
		short float64
	}{
		{"no column", nil, 0},
		{"tube and rods held at the foot's voltage, gas dark", NewInner(b, 0, 0), 0},
		{"the same with spent plasma, 1 kS/m", NewInner(b, Flux().R0, 1e3), 0},
		{"the same with hot plasma, 50 kS/m", NewInner(b, Flux().R0, 5e4), 0},
		{"plasma joined to the coil's top and foot, 1 kS/m", NewInner(b, Flux().R0, 1e3), fullHeight / (1e3 * math.Pi * Flux().R0 * Flux().R0)},
	} {
		if err := show(c.n, c.p, c.short); err != nil {
			return err
		}
	}
	return marxRing(pf, line, head, evolve)
}

// The ring of upright generators round the core (user, 2026-12-24, from the
// drawing they supplied): 20 of them, each 20 stages of 40 kV in a sealed can
// of oil. Their number is the user's; stages, energies and cans are Claude's.
const (
	marxTubes  = 20
	marxStages = 20
	canR, canH = .1, 2. // can [m]
	stackR     = .04    // stack of stages inside it [m]
	oilRho     = 880.
)

func marxRing(pf func(string, ...any), line func(string, squeeze.Tube, squeeze.Result), head func(), evolve func(length, want, most, marx float64, gs []squeeze.Gas, kvs []float64)) error {
	pf("\n5. %d Marx generators round the core, all fired together into the 5 m tube (each %d stages of 40 kV)\n", marxTubes, marxStages)
	head()
	he := FullColumn(squeeze.Helium, 1)
	line("helium, one generator", he, he.Run())
	t := FullColumn(squeeze.Helium, marxTubes)
	r := t.Run()
	line("helium, 20 generators", t, r)
	one := FullColumn(squeeze.Helium, 1)
	one.C /= marxTubes // one can on its own, as when they fire one at a time
	line("helium, one of the 20 cans alone", one, one.Run())
	h := FullColumn(squeeze.Hydrogen, marxTubes)
	line("hydrogen, 20 generators", h, h.Run())
	for _, c := range []struct {
		n string
		f func(*squeeze.Tube)
	}{
		{"helium, resistivity doubled", func(u *squeeze.Tube) { u.EtaMul = 2 }},
		{"helium, plasma breaks up at 3:1", func(u *squeeze.Tube) { u.MaxCR = 3 }},
		{"helium, one of the 20 fails to fire", func(u *squeeze.Tube) { u.C *= .95; u.Le /= .95; u.Re /= .95 }},
		{"helium, half the time step", func(u *squeeze.Tube) { u.StepFrac = .002 }},
	} {
		u := t
		c.f(&u)
		line(c.n, u, u.Run())
	}
	evolve(fullHeight, 60, 22e3, marxTubes, []squeeze.Gas{squeeze.Helium, squeeze.Hydrogen}, []float64{800})

	rate := shipPower / t.Spent()
	p := NewInner(t.Rw, t.R0, 1e3)
	z := p.Match()
	lit, err := Ring{Energy: r.Core, Turns: 4, N: 20, Inner: p, Globe: z}.Run(1e-3)
	if err != nil {
		return err
	}
	dark, err := Ring{Energy: r.Core, Turns: 4, N: 20, Inner: p, Tune: .95}.Run(2e-4)
	if err != nil {
		return err
	}
	pf("  each generator: %.0f J, 800 kV, %.3g kA; %.2g shots a second on 20 kW\n", t.Bank()/marxTubes, r.PeakI/1e3/marxTubes, rate)
	if err := marxFull(pf, t, r); err != nil {
		return err
	}
	if err := chargeReport(pf, RingMarx(t), 20e3, marxTubes); err != nil {
		return err
	}
	if err := modesReport(pf, 20e3, RingMarx(t)); err != nil {
		return err
	}
	w1 := t.Bank() / marxTubes
	dt1 := (w1 + t.SeedCoil()) / 20e3 // mode 1's spacing
	pf("  one can's shot is over in about %.2g µs (field peak at %.2g µs), %.2g times shorter than mode 1's %.0f ms: shots one at a time do not add in the tube;\n",
		2*r.Peak.T*1e6, r.Peak.T*1e6, dt1/(2*r.Peak.T), dt1*1e3)
	pf("    to land inside one shot (dt ~ %.2g µs) a can would have to recharge at %.2g GW, so the 20 are charged in turn and fired together\n",
		2*r.Peak.T*1e6, w1/(2*r.Peak.T)/1e9)
	pf("  globe lit (matched, %.3g kΩ with the tube inside): %.4g J up, %.2g J down, top %.3g MV, average flow up %.3g kW\n", z/1e3, lit.Up, lit.Down, lit.Peak/1e6, rate*lit.Up/1e3)
	pf("  globe dark: the whole shot would ring the top to %.3g MV; 1 MV needs %.3g J\n", dark.Peak/1e6, r.Core*math.Pow(1e6/dark.Peak, 2))
	vol := math.Pi * canR * canR * canH
	e := 800e3 / (stackR * math.Log(canR/stackR))
	pf("  can %.0f cm across, %.0f m tall: %.0f L, at most %.0f kg of oil, %.2g t for 20; ring of 0.7 m radius has %.0f cm for each\n",
		200*canR, canH, vol*1e3, vol*oilRho, marxTubes*vol*oilRho/1e3, 100*2*math.Pi*.7/marxTubes)
	area := 2 * math.Pi * stackR * canH * 1e4 // cm²
	hold := .48 / (math.Cbrt(r.Points[len(r.Points)-1].T*1e6) * math.Pow(area, .075)) * 100
	pf("  field at the stack's top end at most %.3g MV/m; oil holds about %.3g MV/m for this pulse (J. C. Martin), plain air about 3\n", e/1e6, hold)
	return nil
}

// FullColumn is the design's tube 20 times longer at 20 times the voltage,
// driven by n generators in parallel; other gases at hydrogen's mass.
func FullColumn(g squeeze.Gas, n float64) squeeze.Tube {
	t := Flux().Stretch(marxStages)
	t.Fill *= squeeze.Hydrogen.Rho(1) / g.Rho(1)
	t.Gas = g
	t.Core.C, t.Core.Res = t.Core.C*marxStages, t.Core.Res/marxStages
	t.Le, t.Re = t.Le/n, t.Re/n
	return t
}

// marxFull reports the tube driven through the twenty generators stage by
// stage (marx.go) beside the erected equivalent used above.
func marxFull(pf func(string, ...any), t squeeze.Tube, r squeeze.Result) error {
	m := RingMarx(t)
	pf("  full Marx circuit (one generator of %d drawn stage by stage, its share of the tube as load; marx.go):\n", marxTubes)
	pf("    stage %.3g nF at %.0f kV, %.0f nH, %.0f mΩ lead; charging resistors %.0f kΩ; strays %.0f pF per node to the can\n",
		m.Cs*1e9, m.Vs/1e3, m.Ls*1e9, m.Rs*1e3, m.Rch/1e3, m.Cst*1e12)
	pf("    gaps %.0f mm, break at %.0f kV (1.1 × stage), gap 1 triggered; Cassie arc, U0 %.0f V, τ %.3g µs (Rompe–Weizel, a = 1 atm·cm²/(V²·s), air at 1 atm)\n",
		m.GapLength*1e3, m.Vbd/1e3, m.U0, m.Tau*1e6)
	pf("    erected generator: Z %.3g Ω; J. C. Martin's resistive phase τR %.3g ns at this field\n", m.Z(), m.MartinTau()*1e9)
	for _, c := range []struct {
		n string
		a float64
	}{{"a = 1", 1e-4}, {"a = 0.5 (declared low end)", 0.5e-4}} {
		mm := m
		mm.RWa = c.a
		mm.Tau = mm.RompeWeizelTau()
		s, err := mm.Shot(t, 3)
		if err != nil {
			return err
		}
		x := s.Marx
		lo, hi := math.Inf(1), 0.
		for _, f := range x.Fire[1:] { // gap 1 is triggered at t = 0
			lo, hi = math.Min(lo, f), math.Max(hi, f)
		}
		pf("    %s: erects in %.3g ns (gaps 2–%d break %.3g–%.3g ns)\n", c.n, x.Erect*1e9, m.Stages-1, lo*1e9, hi*1e9)
		order := make([]string, len(x.Fire))
		for k, f := range x.Fire {
			order[k] = fmt.Sprintf("%.1f", f*1e9)
		}
		pf("      breaking times, gaps 1–%d [ns]: %s (from both ends: the load pulls the top gaps over)\n", len(x.Fire), strings.Join(order, " "))
		pf("      per generator: bank %.0f J → load %.0f J (erected %.0f), gaps %.1f J, charging resistors %.2f J, leads %.2f J; books %.1e of the bank\n",
			x.Bank, x.LoadE, x.LoadI, x.Gaps, x.Rch, x.Leads, x.Residual)
		pf("      peak current %.3g kA (erected %.3g); largest difference %.0f %% of the peak, the erection delay removed\n",
			x.PeakI/1e3, x.PeakE/1e3, 100*x.CurrentDev)
		pf("      gap losses as a series resistance on the tube: %.3g Ω over %d passes (%.3g, %.3g, %.3g)\n", s.Re[len(s.Re)-1], len(s.Re), s.Re[0], s.Re[1], s.Re[2])
		pf("      tube again with it: peak %.4g kA (erected %.4g), core %.0f J (erected %.0f), compression %.3g (erected %.3g)\n",
			s.Result.PeakI/1e3, r.PeakI/1e3, s.Result.Core, r.Core, s.Result.CR, r.CR)
	}
	return nil
}
