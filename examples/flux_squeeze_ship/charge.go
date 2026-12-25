// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

// How fast one oil can's Marx generator can be charged, and so how close
// together the cans can fire when each is fired as soon as it is charged
// (user request, 2026-12-24).
//
// Charging circuit: the same stage-by-stage generator as Circuit (marx.go),
// every capacitor empty, the gaps open (they hold below 44 kV), no load; the
// +40 kV bus from the Tesla coil's rectified tap enters at b1 through the
// can's isolating resistor Riso. The stages charge in parallel through the
// two resistor chains (RA, RB). The 50 nH leads and 15 pF strays act on
// nanoseconds and are left out of this millisecond run. So the stack is an RC ladder: the far stage
// waits for the near ones, and its slowest time constant is about
// 2·Rch·Cs·(2N/π)² (ladder of N sections of series 2Rch, shunt Cs).
//
// Three limits are compared:
//   1. the ladder: time for the slowest stage to reach 99 % of 40 kV;
//   2. the supply: energy per shot over the 20 kW supply. Charging a
//      capacitor through a resistor from a fixed voltage costs twice what it
//      stores (half is heat), so resistive charging needs 2·W/P; resonant or
//      constant-current charging needs W/P;
//   3. gap recovery (thermal, ms in air at 1 atm; Bhoomireddy 2016).
//
// Winterberg (arXiv:0902.1145, 2009, §3) builds the same hierarchy at
// gigajoule scale: many ordinary Marx generators charge the capacitors of a
// "Super Marx" slowly, then all are switched into series and discharged in
// about 1e-7 s; Fuelling's variant puts the ordinary Marx generators inside
// the capacitors, in transformer oil. Charge slowly in sequence, fire
// together.

import (
	"fmt"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/examples/flux_squeeze_ship/squeeze"
)

// ChargeCircuit is the generator with empty capacitors, open gaps and no
// load, charged from a vbus source through riso at b1.
func (m Marx) ChargeCircuit(vbus, riso float64) (*circuit.Circuit, error) {
	b := circuit.NewBuilder(fmt.Sprintf("Marx generator, %d stages, charged from %.0f kV through %.0f Ω", m.Stages, vbus/1e3, riso))
	a := func(k int) string {
		if k == 1 {
			return "0"
		}
		return fmt.Sprintf("a%d", k)
	}
	bn := func(k int) string { return fmt.Sprintf("b%d", k) }
	b.VoltageSource("VBUS", "bus", "0", vbus).Resistor("RISO", "bus", bn(1), riso)
	for k := 1; k <= m.Stages; k++ {
		y := fmt.Sprintf("y%d", k)
		b.CapacitorIC(fmt.Sprintf("CS%d", k), y, a(k), m.Cs, 0)
		b.Resistor(fmt.Sprintf("RS%d", k), bn(k), y, m.Rs)
		if k > 1 {
			b.Resistor(fmt.Sprintf("RA%d", k), a(k-1), a(k), m.Rch)
			b.Resistor(fmt.Sprintf("RB%d", k), bn(k-1), bn(k), m.Rch)
		}
	}
	return b.BuildTransient()
}

// ChargeResult is one charging run.
type ChargeResult struct {
	Riso      float64   // isolating resistor [Ω]
	T99       float64   // time for every stage to reach 99 % of the bus [s]
	First     float64   // time for stage 1 to reach 99 % [s]
	Stored    float64   // energy in the stage capacitors at T99 [J]
	Drawn     float64   // energy from the bus up to T99 [J]
	LadderTau float64   // 2·Rch·Cs·(2N/π)², the ladder's slowest time constant [s]
	Stage     []float64 // stage voltages at T99 [V]
}

// Charge charges the generator from vbus through riso until every stage is
// at 99 % (or stop is reached).
func (m Marx) Charge(vbus, riso, stop float64) (ChargeResult, error) {
	out := ChargeResult{Riso: riso}
	n := float64(m.Stages)
	out.LadderTau = 2 * m.Rch * m.Cs * math.Pow(2*n/math.Pi, 2)
	c, err := m.ChargeCircuit(vbus, riso)
	if err != nil {
		return out, err
	}
	h := stop / 4000
	wf, err := analysis.Tran(c, analysis.TranSpec{Step: h, Stop: stop, MaxStep: h, UIC: true},
		analysis.TranOptions{Options: analysis.Options{RelTol: 1e-6}})
	if err != nil {
		return out, err
	}
	ts := wf.Time
	stage := func(k int) []float64 {
		y, _ := wf.NodeVoltage(fmt.Sprintf("y%d", k))
		if k == 1 {
			return y
		}
		a, _ := wf.NodeVoltage(fmt.Sprintf("a%d", k))
		v := make([]float64, len(y))
		for j := range y {
			v[j] = y[j] - a[j]
		}
		return v
	}
	vs := make([][]float64, m.Stages)
	for k := range vs {
		vs[k] = stage(k + 1)
	}
	at := func(k int) float64 {
		for j := range ts {
			if vs[k][j] >= 0.99*vbus {
				return ts[j]
			}
		}
		return math.NaN()
	}
	out.First = at(0)
	j99 := len(ts) - 1
	out.T99 = math.NaN()
	for j := range ts {
		ok := true
		for k := range vs {
			if vs[k][j] < 0.99*vbus {
				ok = false
				break
			}
		}
		if ok {
			out.T99, j99 = ts[j], j
			break
		}
	}
	for k := range vs {
		out.Stage = append(out.Stage, vs[k][j99])
		out.Stored += 0.5 * m.Cs * vs[k][j99] * vs[k][j99]
	}
	i, _ := wf.ElementCurrent("VBUS")
	for j := 1; j <= j99; j++ {
		out.Drawn += vbus * 0.5 * math.Abs(i[j]+i[j-1]) * (ts[j] - ts[j-1])
	}
	return out, nil
}

// chargeReport prints the charging-limited spacing between generators.
func chargeReport(pf func(string, ...any), m Marx, supply float64, cans int) error {
	w := 0.5 * float64(m.Stages) * m.Cs * m.Vs * m.Vs
	pf("  charging one can from the +40 kV bus (charge.go; gaps open, no load):\n")
	pf("    %-26s %10s %10s %10s %10s\n", "", "stage 1", "all 99 %", "stored J", "drawn J")
	for _, riso := range []float64{1e3, 10e3, 100e3} {
		r, err := m.Charge(m.Vs, riso, 2.5)
		if err != nil {
			return err
		}
		pf("    %-26s %8.2f ms %8.0f ms %10.0f %10.0f\n", fmt.Sprintf("Riso %.0f kΩ, Rch %.0f kΩ", riso/1e3, m.Rch/1e3), r.First*1e3, r.T99*1e3, r.Stored, r.Drawn)
		if riso == 1e3 {
			pf("    ladder time constant 2·Rch·Cs·(2N/π)² = %.0f ms (4.6τ = %.0f ms)\n", r.LadderTau*1e3, 4.6*r.LadderTau*1e3)
		}
	}
	for _, rch := range []float64{1e3, 500} {
		q := m
		q.Rch = rch
		r, err := q.Charge(m.Vs, 100, 0.5)
		if err != nil {
			return err
		}
		pf("    %-26s %8.2f ms %8.0f ms %10.0f %10.0f\n", fmt.Sprintf("Riso 0.1 kΩ, Rch %.1f kΩ", rch/1e3), r.First*1e3, r.T99*1e3, r.Stored, r.Drawn)
	}
	pf("  supply limit on %.0f kW: %.0f J a shot -> %.0f ms resistive (2W/P), %.0f ms resonant or constant-current (W/P)\n",
		supply/1e3, w, 2*w/supply*1e3, w/supply*1e3)
	pf("  so a can itself charges in >= %.0f ms (resonant charging, 20 kW); each shot also pays the seed field (mode 1 below)\n", w/supply*1e3)
	pf("    charging the %d in turn takes %d x %.0f = %.2f s, which the 10 kΩ chains (~1 s) just meet\n", cans, cans, w/supply*1e3, float64(cans)*w/supply)
	return nil
}

// Mode is one way of travelling with the 20 cans (user request, 2026-12-24).
type Mode struct {
	Name      string
	PerShot   float64 // energy each shot takes from the supply: bank + seed field [J]
	Cycle     float64 // time between shots on the supply [s]
	PeakI, CR float64 // tube current [A] and compression of each shot
	Core      float64 // energy to the pickup per shot [J]
	Up        float64 // energy up through the lit globe per shot [J]
}

// Rate is shots a second; Flow the average power up through the globe [W].
func (m Mode) Rate() float64 { return 1 / m.Cycle }
func (m Mode) Flow() float64 { return m.Up / m.Cycle }

// TravelModes compares mode 1 (each can fired alone as soon as it is
// charged) with mode 2 (the 20 cans charged in turn, then fired together).
// Every shot also pays for the seed field (squeeze.Tube.Spent), from the same
// supply.
func TravelModes(supply float64) ([2]Mode, error) {
	var out [2]Mode
	all := FullColumn(squeeze.Helium, marxTubes)
	one := FullColumn(squeeze.Helium, 1) // one generator's leads
	one.C /= marxTubes                   // and one can's capacitance
	p := NewInner(all.Rw, all.R0, 1e3)
	z := p.Match()
	for i, c := range []struct {
		n string
		t squeeze.Tube
	}{{"mode 1: each can alone, as soon as it is charged", one}, {"mode 2: charged in turn, all 20 fired together", all}} {
		r := c.t.Run()
		lit, err := Ring{Energy: r.Core, Turns: 4, N: 20, Inner: p, Globe: z}.Run(1e-3)
		if err != nil {
			return out, err
		}
		out[i] = Mode{Name: c.n, PerShot: c.t.Spent(), Cycle: c.t.Spent() / supply,
			PeakI: r.PeakI, CR: r.CR, Core: r.Core, Up: lit.Up}
	}
	return out, nil
}

func modesReport(pf func(string, ...any), supply float64, m Marx) error {
	ms, err := TravelModes(supply)
	if err != nil {
		return err
	}
	w := 0.5 * float64(m.Stages) * m.Cs * m.Vs * m.Vs
	pf("  two travelling modes on %.0f kW (resonant charging; every shot also pays the %.0f J seed field):\n", supply/1e3, ms[0].PerShot-w)
	pf("    %-50s %9s %9s %8s %8s %8s %9s %9s\n", "", "J/shot", "cycle s", "shots/s", "kA", "CR", "pickup J", "globe kW")
	for _, x := range ms {
		pf("    %-50s %9.0f %9.3f %8.3g %8.3g %8.3g %9.3g %9.3g\n", x.Name, x.PerShot, x.Cycle, x.Rate(), x.PeakI/1e3, x.CR, x.Core, x.Flow()/1e3)
	}
	pf("    mode 2's cycle: the 20 cans charged in turn, %.0f ms each, then the seed field, %.0f ms\n",
		w/supply*1e3, (ms[1].PerShot-float64(marxTubes)*w)/supply*1e3)
	return nil
}
