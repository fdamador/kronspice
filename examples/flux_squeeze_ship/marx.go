// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

// The Marx generators of the studied variant built stage by stage (user
// request, 2026-12-24). FullColumn takes each generator as already erected:
// one capacitor of C/n at n·40 kV with n stage leads in series. Here each
// generator is the full ladder in kronspice:
//
//	stage k: capacitor Cs (IC 40 kV) with its lead (50 nH, 3 mΩ) from the
//	low node a_k to the high node b_k; a charging chain b_k–b_{k+1} and a
//	grounding chain a_k–a_{k+1} of resistors Rch (a_1 is ground); a spark
//	gap (A element, Cassie law) from b_k to a_{k+1}; stray capacitance Cst
//	from every node to the grounded can. Gap 1 is triggered (fired at
//	t = 0); every later gap self-breaks at VBD when the gaps below it have
//	fired and the stray capacitances leave it overvolted. b_N drives the
//	tube.
//
// The load is the squeeze tube as in squeeze.Tube.Twin: the axial circuit's
// inductance L(R(t)) − Le and the shell's resistive voltage I·Rp, with the
// path R(t) from the tube run. Twenty identical generators share it, so one
// generator drives 20 × the inductance at the same voltage. The path is
// shifted by the erection time (the shell does not move before the current
// flows). The same load driven by the erected equivalent (one capacitor,
// the FullColumn model) is run beside it; the gap and resistor losses are
// then put back into the tube's own run as a series resistance.
//
// One-way coupling: the path R(t) is the ideal run's, so the comparison
// holds while the Marx current stays close to the ideal one (checked:
// MarxResult.CurrentDev).
//
// Gaps (N − 1 of them; the top stage drives the load directly): the A
// element with the Cassie law, d(g²)/dt = (2/τ)(i²/U0² − g²). While the
// channel forms (g ≪ i/U0) this is the Rompe–Weizel spark law,
// R = d/√((2a/p)∫i²dt) (R. Rompe, W. Weizel, Z. Phys. 122, 636, 1944), when
// τ = p·d²/(a·U0²); later the channel settles at the arc voltage U0. The
// Rompe–Weizel constant of air is quoted as 0.5–1 atm·cm²/(V²·s); both ends
// are run. J. C. Martin's resistive-phase time τR = 88/(Z^(1/3)·E^(4/3)) ns
// (J. C. Martin on Pulsed Power, 1996) is printed beside it as a check of
// scale. A breaking gap starts at Gon (streamer-bridged); the threshold
// breakdown has no statistical delay (no jitter).
//
// Declared, not measured: stray capacitance 15 pF per node (stage stack in
// oil inside the grounded can), charging resistors 10 kΩ, gaps 12 mm,
// breaking at 1.10 × the stage voltage, arc voltage U0 = 250 V, Gon 1 mS, air at 1 atm in the gaps.

import (
	"fmt"
	"math"
	"os"
	"path/filepath"
	"strings"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/examples/flux_squeeze_ship/squeeze"
	"github.com/fdamador/kronspice/output"
)

// Marx is one generator of the ring.
type Marx struct {
	Stages    int
	Cs, Vs    float64 // stage capacitor [F], stage voltage [V]
	Ls, Rs    float64 // stage lead [H], [Ω]
	Rch, Cst  float64 // charging/grounding resistors [Ω], stray capacitance per node [F]
	Vbd       float64 // self-break voltage of gaps 2…N [V]
	U0, Tau   float64 // Cassie arc voltage [V] and time constant [s]
	Share     float64 // generators sharing the tube
	GapLength float64 // [m]
	Gon       float64 // conductance of a gap the moment it breaks down [S]
	RWa       float64 // Rompe–Weizel constant at 1 atm [m²/(V²·s)]
	Pressure  float64 // gap gas pressure [atm]
}

// RingMarx is one of the 20 generators of FullColumn(g, 20).
func RingMarx(t squeeze.Tube) Marx {
	n := float64(marxStages)
	ce := t.C / marxTubes // one generator, erected
	m := Marx{Stages: marxStages, Cs: ce * n, Vs: t.V0 / n, Ls: t.Le * marxTubes / n, Rs: t.Re * marxTubes / n,
		Rch: 10e3, Cst: 15e-12, U0: 250, Share: marxTubes, GapLength: 0.012}
	m.Vbd = 1.10 * m.Vs
	m.RWa = 1e-4 // Rompe–Weizel constant, air: 1 atm·cm²/(V²·s) in m²/(V²·s) at 1 atm
	m.Pressure = 1
	m.Tau = m.RompeWeizelTau()
	m.Gon = 1e-3
	return m
}

// Z is the erected generator's impedance √(L/C) [Ω].
func (m Marx) Z() float64 {
	n := float64(m.Stages)
	return math.Sqrt(n * m.Ls / (m.Cs / n))
}

// RompeWeizelTau is the Cassie time constant that makes the current-driven
// Cassie law the Rompe–Weizel spark law while the channel forms: with
// g ≪ i/U0, d(g²)/dt = 2i²/(τU0²), and Rompe–Weizel's R = d/√((2a/p)∫i²dt)
// gives d(g²)/dt = 2a·i²/(p·d²), so τ = p·d²/(a·U0²).
func (m Marx) RompeWeizelTau() float64 {
	return m.Pressure * m.GapLength * m.GapLength / (m.RWa * m.U0 * m.U0)
}

// MartinTau is J. C. Martin's resistive-phase time for the stage gap.
func (m Marx) MartinTau() float64 {
	e := m.Vbd / m.GapLength / 1e6 // MV/m
	return 88 / (math.Cbrt(m.Z()) * math.Pow(e, 4./3)) * 1e-9
}

// load adds the tube's share between node top and ground, its path shifted
// by delay.
func (m Marx) load(b *circuit.Builder, t squeeze.Tube, r squeeze.Result, top string, delay float64) {
	L0 := t.L(t.R0) - t.Le
	s := []float64{0, 1}
	v := []float64{0, 0}
	last := -1.
	for _, p := range r.Points {
		if p.T <= last {
			continue
		}
		last = p.T
		s = append(s, p.T+delay, (t.L(p.R)-t.Le)/L0)
		v = append(v, p.T+delay, p.I*p.Rp)
	}
	if delay <= 0 {
		s, v = s[2:], v[2:]
	}
	w := func(a []float64) circuit.Waveform { return circuit.Waveform{Kind: circuit.WavePWL, Args: a} }
	b.VaryingInductor("LAXIAL", top, "shell", L0*m.Share, w(s)).VoltageWave("VSHELL", "shell", "0", w(v))
}

// Circuit is the generator with the tube's share as its load.
func (m Marx) Circuit(t squeeze.Tube, r squeeze.Result, delay float64) (*circuit.Circuit, error) {
	b := circuit.NewBuilder(fmt.Sprintf("Marx generator, %d stages of %.0f kV, into its share of the squeeze tube", m.Stages, m.Vs/1e3))
	a := func(k int) string {
		if k == 1 {
			return "0"
		}
		return fmt.Sprintf("a%d", k)
	}
	bn := func(k int) string { return fmt.Sprintf("b%d", k) }
	for k := 1; k <= m.Stages; k++ {
		x, y := fmt.Sprintf("x%d", k), fmt.Sprintf("y%d", k)
		b.CapacitorIC(fmt.Sprintf("CS%d", k), y, a(k), m.Cs, m.Vs)
		b.InductorIC(fmt.Sprintf("LS%d", k), bn(k), x, m.Ls, 0).Resistor(fmt.Sprintf("RS%d", k), x, y, m.Rs)
		if k > 1 {
			b.CapacitorIC(fmt.Sprintf("CA%d", k), a(k), "0", m.Cst, 0)
			b.Resistor(fmt.Sprintf("RA%d", k), a(k-1), a(k), m.Rch)
			b.Resistor(fmt.Sprintf("RB%d", k), bn(k-1), bn(k), m.Rch)
		}
		b.CapacitorIC(fmt.Sprintf("CB%d", k), bn(k), "0", m.Cst, m.Vs)
		if k < m.Stages {
			p := map[string]float64{"tau": m.Tau, "u0": m.U0, "vbd": m.Vbd, "gon": m.Gon}
			if k == 1 {
				p["g0"] = m.Gon // triggered at t = 0
			}
			b.Arc(fmt.Sprintf("AG%d", k), bn(k), a(k+1), "cassie", p)
		}
	}
	m.load(b, t, r, bn(m.Stages), delay)
	return b.BuildTransient()
}

// Erected is the FullColumn model of one generator (one capacitor, the
// stage leads in series) with the same load.
func (m Marx) Erected(t squeeze.Tube, r squeeze.Result, delay float64) (*circuit.Circuit, error) {
	n := float64(m.Stages)
	b := circuit.NewBuilder("Marx generator taken as erected, into its share of the squeeze tube")
	b.CapacitorIC("CE", "y", "0", m.Cs/n, m.Vs*n).InductorIC("LE", "top", "x", m.Ls*n, 0).Resistor("RE", "x", "y", m.Rs*n)
	m.load(b, t, r, "top", delay)
	return b.BuildTransient()
}

// MarxResult compares the stage-by-stage generator with the erected one.
type MarxResult struct {
	Erect        float64   // time the last gap fires [s]
	Fire         []float64 // firing time of each gap [s]
	PeakI, PeakE float64   // largest current into the load, Marx and erected [A]
	LoadE, LoadI float64   // energy into the load by the peak of the field, Marx and erected [J]
	Gaps, Rch    float64   // energy in the gaps and the charging resistors [J]
	Leads        float64   // in the stage leads [J]
	Bank         float64   // stored at the start [J]
	CurrentDev   float64   // largest |I_Marx(t + erect) − I_erected(t)| over the peak current
	Residual     float64   // energy books of the Marx run, share of the bank
	I2           float64   // ∫I² of the generator's load current over the run [A²·s]
	Waveform     []float64 // t, I_Marx, I_erected (every 20th point)
}

func gapI(wf *output.Waveforms, name string) []float64 {
	i, _ := wf.ElementCurrent(name)
	return i
}

// Run solves both circuits to the field's peak plus the erection time.
func (m Marx) Run(t squeeze.Tube, r squeeze.Result) (MarxResult, error) {
	var out MarxResult
	T := r.Peak.T
	spec := func(stop float64) analysis.TranSpec {
		h := 0.05e-9
		return analysis.TranSpec{Step: h, Stop: stop, MaxStep: h, UIC: true}
	}
	opt := analysis.TranOptions{Options: analysis.Options{RelTol: 1e-5, ITL4: 50}}
	// Pass 1 finds the erection time with the load at rest.
	fire := func(wf *output.Waveforms) ([]float64, float64) {
		ts := wf.Time
		var fs []float64
		last := 0.
		for k := 1; k < m.Stages; k++ {
			i := gapI(wf, fmt.Sprintf("AG%d", k))
			f := math.NaN()
			for j := range i {
				if math.Abs(i[j]) > 10 {
					f = ts[j]
					break
				}
			}
			fs = append(fs, f)
			if f > last || math.IsNaN(f) {
				last = f
			}
		}
		return fs, last
	}
	c1, err := m.Circuit(t, r, 1)
	if err != nil {
		return out, err
	}
	w1, err := analysis.Tran(c1, spec(T/2), opt)
	if err != nil {
		return out, fmt.Errorf("Marx erection run: %w", err)
	}
	_, te := fire(w1)
	if math.IsNaN(te) {
		return out, fmt.Errorf("the Marx does not erect within %.3g s", T/2)
	}
	out.Erect = te
	c, err := m.Circuit(t, r, te)
	if err != nil {
		return out, err
	}
	wf, err := analysis.Tran(c, spec(T+te), opt)
	if err != nil {
		return out, fmt.Errorf("Marx run: %w", err)
	}
	out.Fire, _ = fire(wf)
	ce, err := m.Erected(t, r, 0)
	if err != nil {
		return out, err
	}
	we, err := analysis.Tran(ce, spec(T), opt)
	if err != nil {
		return out, fmt.Errorf("erected run: %w", err)
	}
	il, _ := wf.ElementCurrent("LAXIAL")
	ie, _ := we.ElementCurrent("LAXIAL")
	vt, _ := wf.NodeVoltage(fmt.Sprintf("b%d", m.Stages))
	ve, _ := we.NodeVoltage("top")
	integ := func(ts, a, b []float64) (s float64) {
		for j := 1; j < len(ts); j++ {
			s += 0.5 * (a[j]*b[j] + a[j-1]*b[j-1]) * (ts[j] - ts[j-1])
		}
		return
	}
	out.LoadE = integ(wf.Time, il, vt)
	out.I2 = integ(wf.Time, il, il)
	out.LoadI = integ(we.Time, ie, ve)
	for j := range il {
		out.PeakI = math.Max(out.PeakI, math.Abs(il[j]))
	}
	for j := range ie {
		out.PeakE = math.Max(out.PeakE, math.Abs(ie[j]))
	}
	// Current deviation on the erected run's grid.
	for j, tj := range we.Time {
		x := interp(wf.Time, il, tj+te)
		out.CurrentDev = math.Max(out.CurrentDev, math.Abs(x-ie[j])/out.PeakE)
		if j%20 == 0 {
			out.Waveform = append(out.Waveform, tj, x, ie[j])
		}
	}
	// Losses.
	for k := 1; k < m.Stages; k++ {
		n := fmt.Sprintf("AG%d", k)
		i := gapI(wf, n)
		vp, _ := wf.NodeVoltage(fmt.Sprintf("b%d", k))
		vm, _ := wf.NodeVoltage(fmt.Sprintf("a%d", k+1))
		d := make([]float64, len(vp))
		for j := range d {
			d[j] = vp[j] - vm[j]
		}
		out.Gaps += integ(wf.Time, i, d)
	}
	sq := func(name string, r float64) float64 {
		i, _ := wf.ElementCurrent(name)
		return r * integ(wf.Time, i, i)
	}
	for k := 1; k <= m.Stages; k++ {
		out.Leads += sq(fmt.Sprintf("RS%d", k), m.Rs)
		if k > 1 {
			out.Rch += sq(fmt.Sprintf("RA%d", k), m.Rch) + sq(fmt.Sprintf("RB%d", k), m.Rch)
		}
	}
	// Books: bank (stage and stray capacitors) = load + losses + what is left.
	n := float64(m.Stages)
	out.Bank = 0.5*m.Cs*m.Vs*m.Vs*n + 0.5*m.Cst*m.Vs*m.Vs*n
	var left float64
	end := len(wf.Time) - 1
	for k := 1; k <= m.Stages; k++ {
		y, _ := wf.NodeVoltage(fmt.Sprintf("y%d", k))
		lo := 0.
		if k > 1 {
			av, _ := wf.NodeVoltage(fmt.Sprintf("a%d", k))
			lo = av[end]
			left += 0.5 * m.Cst * lo * lo
		}
		bv, _ := wf.NodeVoltage(fmt.Sprintf("b%d", k))
		left += 0.5*m.Cs*(y[end]-lo)*(y[end]-lo) + 0.5*m.Cst*bv[end]*bv[end]
		li, _ := wf.ElementCurrent(fmt.Sprintf("LS%d", k))
		left += 0.5 * m.Ls * li[end] * li[end]
	}
	out.Residual = (out.Bank - out.LoadE - out.Gaps - out.Rch - out.Leads - left) / out.Bank
	return out, nil
}

// ReEff is the series resistance that dissipates the gap and charging
// resistor losses at the run's load current: (Gaps + Rch)/∫I² for one
// generator, divided by the number in parallel for the whole drive [Ω].
func (o MarxResult) ReEff(parallel float64) float64 {
	return (o.Gaps + o.Rch) / o.I2 / parallel
}

// MarxShot is the tube driven through the full Marx circuits: the Marx run
// gives the gaps' losses as a series resistance, the tube is solved again
// with it, and the Marx is run again on the new path, iters times.
type MarxShot struct {
	Marx   MarxResult
	Tube   squeeze.Tube   // with the gap resistance added
	Result squeeze.Result // tube solved with it
	Re     []float64      // added resistance after each pass [Ω]
}

// Shot runs the loop above from the erected tube t.
func (m Marx) Shot(t squeeze.Tube, iters int) (MarxShot, error) {
	var s MarxShot
	u, r := t, t.Run()
	for k := 0; k < iters; k++ {
		mr, err := m.Run(u, r)
		if err != nil {
			return s, err
		}
		add := mr.ReEff(m.Share)
		u = t
		u.Re += add
		r = u.Run()
		s.Marx, s.Re = mr, append(s.Re, add)
	}
	s.Tube, s.Result = u, r
	return s, nil
}

// writeMarxData writes marx_current.csv (t from the trigger, the Marx
// current, the erected current shifted by the erection time) and
// marx_fire.csv (gap, breaking time) for both Rompe–Weizel constants.
func writeMarxData(dir string) error {
	if err := os.MkdirAll(dir, 0o755); err != nil {
		return err
	}
	u := FullColumn(squeeze.Helium, marxTubes)
	r := u.Run()
	var cur, fire strings.Builder
	cur.WriteString("a,t_ns,i_marx_kA,i_erected_kA\n")
	fire.WriteString("a,gap,t_ns\n")
	for _, a := range []float64{1, 0.5} {
		m := RingMarx(u)
		m.RWa = a * 1e-4
		m.Tau = m.RompeWeizelTau()
		x, err := m.Run(u, r)
		if err != nil {
			return err
		}
		for j := 0; j+2 < len(x.Waveform); j += 3 {
			fmt.Fprintf(&cur, "%g,%.4f,%.5f,%.5f\n", a, (x.Waveform[j]+x.Erect)*1e9, x.Waveform[j+1]/1e3, x.Waveform[j+2]/1e3)
		}
		for k, f := range x.Fire {
			fmt.Fprintf(&fire, "%g,%d,%.4f\n", a, k+1, f*1e9)
		}
	}
	if err := os.WriteFile(filepath.Join(dir, "marx_current.csv"), []byte(cur.String()), 0o644); err != nil {
		return err
	}
	ms, err := TravelModes(20e3)
	if err != nil {
		return err
	}
	var md strings.Builder
	md.WriteString("mode,per_shot_J,cycle_s,peak_kA,cr,pickup_J,globe_up_J,can_charge_s\n")
	for i, x := range ms {
		fmt.Fprintf(&md, "%d,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n", i+1, x.PerShot, x.Cycle, x.PeakI/1e3, x.CR, x.Core, x.Up, u.Bank()/marxTubes/20e3)
	}
	if err := os.WriteFile(filepath.Join(dir, "travel_modes.csv"), []byte(md.String()), 0o644); err != nil {
		return err
	}
	return os.WriteFile(filepath.Join(dir, "marx_fire.csv"), []byte(fire.String()), 0o644)
}

func interp(xs, ys []float64, x float64) float64 {
	if x <= xs[0] {
		return ys[0]
	}
	for j := 1; j < len(xs); j++ {
		if xs[j] >= x {
			f := (x - xs[j-1]) / (xs[j] - xs[j-1])
			return ys[j-1] + f*(ys[j]-ys[j-1])
		}
	}
	return ys[len(ys)-1]
}
