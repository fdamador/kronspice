// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command plasma_flux asks whether a spark in a plasma tube can do what the
// generators of C. M. Fowler, R. S. Caird, W. B. Garn, "An Introduction to
// Explosive Magnetic Flux Compression Generators" (Los Alamos LA-5890-MS,
// 1975) do: squeeze a trapped magnetic field to a much higher one. No
// explosives: a capacitor bank fires through the tube's own gas (user
// request, 2026-12-23). It is a separate study; the ship in
// examples/pais_cavity is not changed.
//
// Model: a thin plasma shell sweeps up the gas in front of it (snowplow)
// and carries the trapped axial flux inward. It is pushed either by the
// magnetic pressure of the spark's own current (pinch) or by gas the spark
// has heated behind it (shock). The shell has a Saha ionization balance,
// Spitzer resistivity, light losses and a thickness set by pressure balance,
// so the field leaks through it at a computed rate. Every joule is booked.
//
//	go run ./examples/plasma_flux
package main

import (
	"flag"
	"fmt"
	"io"
	"log"
	"math"
	"os"
	"sync"
)

// Base is the declared short tube: sizes, bank and seed field are Claude's
// choices, not the user's. 20 kJ is one second of the ship's 20 kW.
func Base(g Gas) Tube {
	return Tube{Gas: g, Fill: 10 * torr, R0: .05, Rw: .07, Len: .1, B0: .5, C: 100e-6, V0: 20e3, Le: 50e-9, Re: 3e-3,
		T0: 12000, Skin: .1, Gamma: 5. / 3, Gap: .1, MaxCR: 10}
}

// AsShock turns the tube's drive into the spark's heat, delivered over the
// bank's first half-swing. 1.2 is declared for ionizing argon, 5/3 is the
// most any gas can give.
func (t Tube) AsShock() Tube {
	t.Drive, t.Feed = Shock, math.Pi*math.Sqrt(t.Le*t.C)
	if t.Gas.Name == "argon" {
		t.Gamma = 1.2
	}
	return t
}

// Stretch makes the tube k times longer with every voltage k times higher at
// the same current, so the squeeze is the same slice by slice.
func (t Tube) Stretch(k float64) Tube {
	t.Len, t.V0, t.C, t.Le, t.Re = t.Len*k, t.V0*k, t.C/k, t.Le*k, t.Re*k
	return t
}

// Best runs fill pressures from 0.3 to 1000 Torr and keeps the one with the
// highest field.
func Best(t Tube) (Tube, Result) {
	const n = 24
	var rs [n]Result
	var ts [n]Tube
	var w sync.WaitGroup
	for i := range rs {
		w.Add(1)
		go func() {
			defer w.Done()
			ts[i] = t
			ts[i].Fill = torr * math.Pow(10, -0.5+float64(i)*0.15)
			rs[i] = ts[i].Run()
			rs[i].Points = nil
		}()
	}
	w.Wait()
	b := 0
	for i := range rs {
		if rs[i].Peak.B > rs[b].Peak.B {
			b = i
		}
	}
	return ts[b], rs[b]
}

func row(out io.Writer, name string, t Tube, r Result) {
	p := r.Peak
	fmt.Fprintf(out, "  %-38s %6.1f %8.3g %8.3g %7.2f %6.1f %5.0f %7.1f %8.3g %7.2f %6.0f\n", name, t.Fill/torr, r.PeakI/1e3, p.B, p.T*1e6, p.R*1e3,
		100*r.Trapped, r.Field/r.Seed0, r.Field, 100*r.Field/t.Bank(), r.FWHM*1e9)
}

const head = "  %-38s %6s %8s %8s %7s %6s %5s %7s %8s %7s %6s\n"

func header(out io.Writer) {
	fmt.Fprintf(out, head, "", "Torr", "kA", "peak T", "at µs", "R mm", "kept%", "×seed", "field J", "%bank", "ns")
}

func run(out io.Writer) error {
	pf := func(f string, a ...any) { fmt.Fprintf(out, f, a...) }
	g, e := fowler.Exact()
	kg, ke, un, err := fowler.Run()
	if err != nil {
		return err
	}
	pf("1. The paper's own example (p. 4) in kronspice\n")
	pf("  current ×%.2f (paper's formula %.2f), load energy ×%.2f (%.2f); integration error %.1g of the energy delivered\n\n", kg, g, ke, e, un)

	pf("2. Short tube: 10 cm long, 10 cm across, 0.5 T trapped, 20 kJ bank at 20 kV; best fill pressure of 0.3 to 890 Torr\n")
	header(out)
	for _, gas := range []Gas{argon, hydrogen} {
		t, r := Best(Base(gas))
		row(out, gas.Name+", pinched by the current", t, r)
		s := t.AsShock()
		t, r = Best(s)
		row(out, gas.Name+", pushed by the spark's heat", t, r)
		s.Feed, s.Gamma = 0, 5./3
		t, r = Best(s)
		row(out, gas.Name+", heat all at once, no losses", t, r)
	}
	base := Base(hydrogen)
	r := base.Run()
	id := base
	id.Ideal, id.MaxCR = true, 0
	ri := id.Run()
	b, _ := Balance(ri.PeakI, id.B0, id.R0)
	pf("  hydrogen without any resistance: %.3g T at R %.2g mm (standing balance at its %.3g kA: %.3g T)\n", ri.Peak.B, ri.Peak.R*1e3, ri.PeakI/1e3, b)
	pf("  energy books of the hydrogen run close to %.1g; shell %.3g eV, %.2g mm thick; voltage from the moving shell %.3g kV\n",
		r.Residual, r.Peak.Temp*kB/qE, r.Peak.Delta*1e3, r.VIdL/1e3)
	I, B, err := base.RunTwin(r)
	if err != nil {
		return err
	}
	pf("  the same path as a two-winding circuit in kronspice: %.4g kA and %.4g T (run %.4g, %.4g)\n\n", I/1e3, B, r.Peak.I/1e3, r.Peak.B)

	pf("3. What sets the peak field (hydrogen, pinched, best fill)\n")
	header(out)
	for _, c := range []struct {
		n string
		f func(*Tube)
	}{
		{"as above", func(*Tube) {}},
		{"trapped field 0.1 T", func(t *Tube) { t.B0 = .1 }},
		{"trapped field 2 T", func(t *Tube) { t.B0 = 2 }},
		{"tube 5 cm across", func(t *Tube) { t.R0, t.Rw = .025, .035 }},
		{"tube 20 cm across", func(t *Tube) { t.R0, t.Rw = .1, .14 }},
		{"bank 80 kJ at 40 kV", func(t *Tube) { t.V0 *= 2 }},
	} {
		t := Base(hydrogen)
		c.f(&t)
		t, r := Best(t)
		row(out, c.n, t, r)
	}

	pf("\n4. How far the numbers can be trusted (hydrogen, pinched, 10 Torr)\n")
	header(out)
	for _, c := range []struct {
		n string
		f func(*Tube)
	}{
		{"shell breaks up at a 5:1 squeeze", func(t *Tube) { t.MaxCR = 5 }},
		{"shell breaks up at a 15:1 squeeze", func(t *Tube) { t.MaxCR = 15 }},
		{"resistivity halved", func(t *Tube) { t.EtaMul = .5 }},
		{"resistivity doubled", func(t *Tube) { t.EtaMul = 2 }},
		{"starts with 30 % of the gas in the shell", func(t *Tube) { t.Skin = .3 }},
		{"starts at 8,000 K", func(t *Tube) { t.T0 = 8000 }},
		{"half the time step", func(t *Tube) { t.StepFrac = .002 }},
	} {
		t := base
		c.f(&t)
		row(out, c.n, t, t.Run())
	}

	pf("\n5. Full height: the tube 5 m long\n")
	header(out)
	for _, gas := range []Gas{hydrogen, argon} {
		t := Base(gas)
		t.Len = 5
		t, r := Best(t)
		row(out, gas.Name+", same bank, 20 kJ at 20 kV", t, r)
		t.V0, t.C = 100e3, 4e-6
		t, r = Best(t)
		row(out, gas.Name+", 20 kJ at 100 kV", t, r)
		t.C = 200e-6
		t, r = Best(t)
		row(out, gas.Name+", 1 MJ at 100 kV", t, r)
		t = Base(gas).Stretch(50)
		row(out, gas.Name+", 1 MJ at 1 MV (scaled ×50)", t, t.Run())
	}

	pf("\n6. The plasma column inside the ship's Tesla coil (5 m, 0.25 m radius, 75.7 kHz), column 10 cm across\n")
	pf("  %-26s %10s %12s %8s %14s\n", "", "skin mm", "shift %", "Q left", "foot to top Ω")
	for _, s := range []struct {
		n string
		s float64
	}{{"spent plasma, 1 kS/m", 1e3}, {"ship's globe gas, 7 kS/m", 7e3}, {"during the squeeze, 50 kS/m", 5e4}} {
		l := ship.Load(.05, s.s)
		pf("  %-26s %10.3g %12.2f %8.0f %14.3g (the coil works at %.4g Ω)\n", s.n, l.Skin*1e3, 100*l.Shift, l.Q, l.Raxis, ship.Z0)
	}
	pf("  the coil's resonance is %.2g %% wide; its own field at 20 kW is %.3g mT, %.0f times below the 0.5 T seed\n", 100*ship.Width/ship.F, ship.B*1e3, .5/ship.B)

	m := Maize()
	rm := m.Run()
	pf("\n7. Against a published experiment (MAIZE, Chen et al. 2024: argon, 0.75 T, 500 kA in about 150 ns)\n")
	pf("  model at R %.2g mm: %.3g T at %.0f ns, %.0f %% of the flux kept; measured 2.6 ± 0.5 T at 225 ns, about half kept\n", rm.Peak.R*1e3, rm.Peak.B, rm.Peak.T*1e9, 100*rm.Trapped)
	return nil
}

// Maize is a gas-puff pinch with the published starting radius, field and
// current. The field is read at 3.8 mm, the measured shell radius at 225 ns
// (their Fig. 9). The gas mass and the circuit are declared (chosen to give
// 500 kA and that arrival time), so this checks the leak, not the timing.
func Maize() Tube {
	return Tube{Gas: argon, Fill: 9 * torr, R0: .01, Rw: .02, Len: .01, B0: .75, C: 1e-6, V0: 62e3, Le: 8e-9, Re: 3e-3, T0: 12000, Skin: 1, MaxCR: 10. / 3.8}
}

func main() {
	csv := flag.String("csv", "", "write the time curves of the short-tube runs to this directory")
	ship := flag.Bool("ship", false, "the ship built round the squeeze (ship.go)")
	column := flag.Bool("column", false, "the tube inside the Tesla coil, floor to top, with helium (column.go)")
	flag.Parse()
	if *column {
		if err := runColumn(os.Stdout); err != nil {
			log.Fatal(err)
		}
		return
	}
	if *ship {
		if err := runShip(os.Stdout, *csv); err != nil {
			log.Fatal(err)
		}
		return
	}
	if err := run(os.Stdout); err != nil {
		log.Fatal(err)
	}
	if *csv == "" {
		return
	}
	for _, gas := range []Gas{argon, hydrogen} {
		t := Base(gas)
		t.After = 1e-7
		for name, u := range map[string]Tube{"pinch": t, "shock": t.AsShock()} {
			f, err := os.Create(fmt.Sprintf("%s/%s_%s.csv", *csv, gas.Name, name))
			if err != nil {
				log.Fatal(err)
			}
			fmt.Fprintln(f, "t_us,I_kA,R_mm,B_T,T_eV,kept,V_kV")
			for _, p := range u.Run().Points {
				fmt.Fprintf(f, "%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n", p.T*1e6, p.I/1e3, p.R*1e3, p.B, p.Temp*kB/qE, p.Phi/(u.B0*math.Pi*u.R0*u.R0), p.V/1e3)
			}
			f.Close()
		}
	}
}
