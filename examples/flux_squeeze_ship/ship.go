// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"io"
	"math"
	"os"
	"path/filepath"

	"github.com/fdamador/kronspice/examples/flux_squeeze_ship/squeeze"
)

const (
	shipPower = 20e3 // the ship's supply [W]
	shipMass  = 10e3 // declared in the ship study [kg]
)

// Flux is the design: rounded from Search's best tubes with about 1 kJ in the
// bank.
func Flux() squeeze.Tube {
	t := squeeze.Base(squeeze.Hydrogen)
	t.R0, t.Rw, t.Len, t.Fill, t.B0 = .0325, .0525, .25, 1*squeeze.Torr, .23
	t.V0, t.C = 40e3, 1.35e-6
	t.Core = squeeze.Core{R: .0062, C: 4.5e-5, Res: squeeze.RhoCu * 2 * math.Pi * .0062 / (.25 * 3e-4)}
	t.MaxCR = maxSqueeze
	return t
}

// OuterBest tries a winding round the tube, tuned by a capacitor and fired at
// several moments, and returns the most energy it gives back beyond what made
// its seed field, over the bank's energy.
func OuterBest() (gain float64, n int) {
	gain = math.Inf(-1)
	for _, f := range []float64{3, 10, 30} {
		for _, b := range []float64{.5, 1, 2, 4} {
			for _, ph := range []float64{-1.2, -.8, -.4, 0, .4} {
				for _, per := range []float64{5e-6, 13.2e-6, 30e-6, 80e-6} {
					u := squeeze.Base(squeeze.Hydrogen)
					u.Fill, u.B0 = f*squeeze.Torr, b
					u.Tank = squeeze.Tank{R: .075, Phase: ph, Res: 8e-5}
					w := 2 * math.Pi / per
					u.Tank.C = 1 / (w * w * u.TankL())
					r := u.Run()
					if r.Broke || r.TankEnd == 0 {
						continue
					}
					n++
					gain = math.Max(gain, (r.TankEnd-r.TankIn)/u.Bank())
				}
			}
		}
	}
	return
}

// runShip prints the design study and, with dir, writes its curves there.
func runShip(out io.Writer, dir string) error {
	pf := func(f string, a ...any) { fmt.Fprintf(out, f, a...) }
	g, n := OuterBest()
	pf("1. A winding round the outside of the tube (%d cases that hold together)\n", n)
	pf("  at best it gains %.2f %% of the bank: the squeezed flux stays inside the shell\n\n", 100*g)

	pf("2. A pickup coil on the tube's axis, inside the plasma: evolved for the largest share of the shot, squeeze at most 5:1\n")
	pf("  %-28s %7s %6s %6s %6s %6s %8s %8s %8s\n", "", "R mm", "L cm", "Torr", "seed T", "kV", "bank J", "out J", "share %")
	for _, c := range []struct{ want, most float64 }{{60, 1200}, {60, 20000}} {
		for s := uint64(1); s <= 2; s++ {
			t, r := Search(c.want, c.most, s, 50)
			pf("  bank up to %5.4g kJ, seed %d   %7.1f %6.1f %6.2f %6.2f %6.1f %8.0f %8.1f %8.2f\n", c.most/1e3, s, t.R0*1e3, t.Len*100, t.Fill/squeeze.Torr, t.B0, t.V0/1e3, t.Bank(), r.Core, 100*r.Core/t.Spent())
		}
	}
	t := Flux()
	r := t.Run()
	pf("  chosen (rounded)             %7.1f %6.1f %6.2f %6.2f %6.1f %8.0f %8.1f %8.2f\n\n", t.R0*1e3, t.Len*100, t.Fill/squeeze.Torr, t.B0, t.V0/1e3, t.Bank(), r.Core, 100*r.Core/t.Spent())

	end := r.Points[len(r.Points)-1]
	tw, err := t.RunCoreTwin(r)
	if err != nil {
		return err
	}
	_, cp, _ := Ring{Energy: r.Core, Turns: 4, N: 20}.Netlist()
	nt := t.CoreTurns(cp)
	pf("3. One shot of the chosen tube\n")
	pf("  current %.3g kA; field %.2g to %.3g T, squeeze %.2g:1, shell stops %.2g mm from the axis, pickup %.2g mm; %.3g µs in all\n",
		r.PeakI/1e3, t.B0, r.Peak.B, r.CR, t.R0/r.CR*1e3, t.Core.R*1e3, end.T*1e6)
	pf("  pickup: %.1f J in its capacitor (kronspice circuit %.1f J); %.2g turns give %.3g kV on %.3g µF, %.3g kA; %.3g MW on average over the shot\n",
		r.Core, tw, nt, r.CoreV*nt/1e3, cp*1e6, r.CoreI/nt/1e3, r.Core/end.T/1e6)
	left := t.Left(r)
	pf("  bank %.0f J: left in the bank circuit %.0f, shell's heat %.0f, light %.1f, leads %.0f, pickup's copper %.1f; books %.1g\n",
		t.Bank(), left, r.Heat(), r.Light(), r.LeadHeat(), r.CoreHeat(), r.Closed)
	pf("  seed coil's field %.0f J, counted as spent each shot; share of the shot %.2f %%, or %.2f %% if all that is left in the bank is saved\n",
		t.SeedCoil(), 100*r.Core/t.Spent(), 100*r.Core/(t.Spent()-left))
	pf("  %-34s %8s %8s\n", "how far to trust it", "out J", "squeeze")
	for _, c := range []struct {
		n string
		f func(*squeeze.Tube)
	}{
		{"resistivity doubled", func(u *squeeze.Tube) { u.EtaMul = 2 }}, {"resistivity halved", func(u *squeeze.Tube) { u.EtaMul = .5 }},
		{"leads 100 nH instead of 50", func(u *squeeze.Tube) { u.Le = 100e-9 }}, {"plasma breaks up at 3:1", func(u *squeeze.Tube) { u.MaxCR = 3 }},
		{"argon, same mass of gas", func(u *squeeze.Tube) { u.Fill *= squeeze.Hydrogen.Rho(1) / squeeze.Argon.Rho(1); u.Gas = squeeze.Argon }},
		{"half the time step", func(u *squeeze.Tube) { u.StepFrac = .002 }},
	} {
		u := t
		c.f(&u)
		q := u.Run()
		pf("  %-34s %8.1f %8.2f\n", c.n, q.Core, q.CR)
	}

	pf("\n4. The shot into the ship's Tesla coil (4-turn primary, kronspice)\n")
	dark := Ring{Energy: r.Core, Turns: 4, N: 20, Tune: .95}
	d, err := dark.Run(4e-4)
	if err != nil {
		return err
	}
	dark.Quench = d.At
	q, err := dark.Run(4e-4)
	if err != nil {
		return err
	}
	pf("  globe dark: top reaches %.3g MV in %.3g µs (primary %.3g kV, %.3g kA); flow %.3g J up and %.3g J down in 0.4 ms: it sloshes; books %.1g\n",
		d.Peak/1e6, d.At*1e6, d.V0/1e3, d.PrimaryPk/1e3, d.Up, d.Down, d.Unbooked)
	pf("  the gap opened at the first peak: %.3g MV, %.3g J up, %.3g J down\n", q.Peak/1e6, q.Up, q.Down)
	lit := Ring{Energy: r.Core, Turns: 4, N: 20, Globe: squeeze.Ship.Z0}
	l, err := lit.Run(1e-3)
	if err != nil {
		return err
	}
	mx := 0.
	for _, x := range l.Flow {
		mx = math.Max(mx, x)
	}
	pf("  globe lit and matched: %.3g J up, %.2g J down, %.3g J into the globe, top %.3g kV, flow up to %.3g MW\n", l.Up, l.Down, l.Globe, l.Peak/1e3, mx/1e6)

	if dir != "" {
		f, err := os.Create(filepath.Join(dir, "flux_ship.csv"))
		if err != nil {
			return err
		}
		fmt.Fprintln(f, "run,t_us,top_kV,R_mm,B_T")
		for i, p := range r.Points {
			if i%4 == 0 {
				fmt.Fprintf(f, "tube,%.5g,,%.5g,%.5g\n", p.T*1e6, p.R*1e3, p.B)
			}
		}
		for n, o := range map[string]Rung{"dark": d, "lit": l} {
			for i, x := range o.T {
				fmt.Fprintf(f, "%s,%.6g,%.5g,,\n", n, x*1e6, o.Top[i]/1e3)
			}
		}
		if err := f.Close(); err != nil {
			return err
		}
	}

	rate := shipPower / t.Spent()
	pf("\n5. The whole ship on its 20 kW\n")
	pf("  %.3g shots a second, one every %.3g ms, each %.2g µs of squeeze\n", rate, 1e3/rate, end.T*1e6)
	pf("  average flow up with a matched globe: %.3g kW, against about 20 kW in the present design\n", rate*l.Up/1e3)
	pf("  the same 20 kW put straight into the primary's capacitor: %.3g shots a second of the same %.3g MV; the squeeze takes %.3g times the energy\n",
		shipPower/r.Core, d.Peak/1e6, t.Spent()/r.Core)
	pf("  %.3g MV held steadily needs %.3g kW (ship study's formula)\n", d.Peak/1e6, d.Peak*d.Peak*math.Pi/(8*secQ*squeeze.Ship.Z0)/1e3)
	rr := t.Rw + .01
	m := t.B0 / squeeze.Mu0 * math.Pi * rr * rr * t.Len
	const bE, rE, c0 = 50e-6, 6.371e6, 299792458.
	pf("  force: seed coil's moment %.3g A·m² in the Earth's field %.2g N; all 20 kW leaving one way as light %.2g N; weight %.4g N (10 t, declared)\n",
		m, 3*bE/rE*m, shipPower/c0, shipMass*9.80665)
	return nil
}
