// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"errors"
	"fmt"
	"math"
	"math/cmplx"
	"math/rand/v2"
	"sync"
)

// The matched machine under feedback, run by two signals from one clock:
//
//	signal 1 → coil 1's HV drive, turned by the lead φ
//	signal 2 → both half-bridges of coil 3, the clock itself
//
// The controller sets three numbers: the amplitude u common to both, the
// lead φ and the clock's frequency. It senses the load voltage, the free
// end of coil 1, and both bridges' outputs, so a delay inside a driver is
// seen. Envelope equations as in control.go.

// qplant is the matched machine's envelope at the design frequency.
type qplant struct {
	n    *QNet
	h    float64
	e    [][]entry // sparse E, by row
	f    *lu
	x    []complex128
	q, p []complex128 // E·x now and one step ago
}

type entry struct {
	j int
	v complex128
}

func (p *qplant) set(rl float64, dr Drift) error {
	e, k := p.n.matrices(rl, dr)
	w := 2 * math.Pi * p.n.q.F
	a := make([][]complex128, len(e))
	p.e = make([][]entry, len(e))
	for i := range a {
		a[i] = make([]complex128, len(e))
		for j, m := range e[i] {
			a[i][j] = complex(k[i][j]+1.5/p.h*m, w*m)
			if m != 0 {
				p.e[i] = append(p.e[i], entry{j, complex(m, 0)})
			}
		}
	}
	f, err := factor(a)
	if err != nil {
		return err
	}
	p.f = f
	if p.x == nil {
		p.x, p.q, p.p = make([]complex128, len(e)), make([]complex128, len(e)), make([]complex128, len(e))
	}
	return nil
}

func (p *qplant) step(h, a complex128) {
	b := p.n.rhs(h, a)
	for i := range b {
		b[i] += (2*p.q[i] - 0.5*p.p[i]) / complex(p.h, 0)
	}
	p.f.solve(b, p.x)
	p.p, p.q = p.q, p.p
	for i, r := range p.e {
		s := complex(0, 0)
		for _, m := range r {
			s += m.v * p.x[m.j]
		}
		p.q[i] = s
	}
}

func (p *qplant) v(name string) complex128 { return p.x[p.n.id[name]] }

// Timing of the matched machine's controller: the first machine's, about 80
// times faster, as its envelope settles in microseconds. That is an FPGA's
// work, not a DSP's.
const (
	qStep  = 250e-9 // integration step [s]
	qCtl   = 0.5e-6 // sampling and voltage loop: every 4 cycles [s]
	qTag   = 600    // samples per period of the phase wobble (300 µs, 3.3 kHz: well inside the feed's ±16 kHz)
	qWob   = 0.1    // the wobble on signal 1, 5.7° peak [rad]
	qFit   = 0.04   // largest fit residual acted on, of the load voltage
	qSoft  = 0.2e-3 // soft start [s]
	qDfMax = 0.02   // frequency command limit, of F
	qSet   = 500.0  // load voltage setpoint [V rms]
	qPhase = 19.0   // signal 1's designed lead [deg]
)

// QGains are set by hand: the load follows the drives in about 4 µs, coil
// 1's free end turns 1 rad per 0.4 % of F. The phase and frequency loops are
// pure integrators taking about a quarter of the seen error out per wobble
// period; as each estimate looks back over two periods, 2.5 times that
// gain rings.
var QGains = Gains{VKp: 0.05, VKi: 3e4, PKi: 800, FKi: 3e7}

// QEvent changes the load at T, or ramps a drift from T over Dur to the
// given value.
type QEvent struct {
	T, Dur float64
	RL     float64 // new load (0 = unchanged) [Ω]
	Oil    float64 // new permittivity factor (0 = unchanged)
	Feed   float64 // new factor on the feed capacitor (0 = unchanged)
	Delay  float64 // new extra delay in signal 1's driver (0 = unchanged) [s]
}

// QScenario is one run.
type QScenario struct {
	Stop, Set float64
	Events    []QEvent
	VLoop     bool    // voltage loop
	Loops     bool    // phase and frequency loops
	Noise     float64 // rms noise of the voltage sensors, relative to the reading
	Step      float64 // integration step, 0 = qStep [s]
}

// QSample is one recorded instant.
type QSample struct {
	T, V, U, F, Phi, RL float64
	Delay               float64 // [s]
	Dr                  Drift
	Err, Res            float64 // true angle between the sources at the load, and of coil 1's free end from its reference [deg]
	SeenErr, SeenRes    float64 // the same as the controller estimates them [deg]
	PH, PL              float64 // watts from the HV drive and the half-bridges
	VTop                float64 // [V pk]
}

// QFull is the full test: start, load steps, a driver delay, warming oil and
// a drifting feed capacitor. Real drifts take minutes; here they are
// compressed to a millisecond or two, which is harder on the loops.
func QFull() QScenario {
	return QScenario{Stop: 36e-3, Set: qSet, VLoop: true, Loops: true, Events: []QEvent{
		{T: 4e-3, RL: 700}, {T: 7e-3, RL: 1300}, {T: 10e-3, RL: 1000},
		{T: 13e-3, Dur: 1e-3, Delay: 10e-9},
		{T: 18e-3, Dur: 1e-3, Oil: 0.98},
		{T: 23e-3, Dur: 2e-3, Feed: 0.98}}}
}

// quiet windows of QFull: name, start and end [s].
var qWindows = []struct {
	n      string
	lo, hi float64
}{{"start", 3.4e-3, 4e-3}, {"700 Ω", 6.4e-3, 7e-3}, {"1300 Ω", 9.4e-3, 10e-3}, {"1000 Ω", 12.4e-3, 13e-3},
	{"+10 ns", 17.4e-3, 18e-3}, {"oil −2 %", 22.4e-3, 23e-3}, {"feed −2 %", 35.4e-3, 36e-3}}

// qrec is one sample: both bridges' outputs, the load voltage and coil 1's
// free end, referred to the controller's clock.
type qrec struct{ a, h, vo, vt complex128 }

// qsplit fits a measured voltage over the last two tag periods by
//
//	y = l·a + g·h + g'·dh/dt + m·a·τ      (Hann-weighted least squares).
//
// l and g are the voltage per volt of signals 2 and 1, m is a slow drift.
// g' is the first-order lag of signal 1's path, fitted and not assumed: the
// wobble that tells the signals apart is also a small frequency wobble, and
// the feed's sharp resonance turns that into amplitude. It returns l, g and
// the residual [V rms].
func qsplit(ring *[2 * qTag]qrec, start int, get func(qrec) complex128) (l, g complex128, resid float64) {
	const n, m = 2 * qTag, 4
	at := func(i int) qrec { return ring[(start+i)%n] }
	row := func(i int) ([m]complex128, float64) {
		r := at(i)
		tau := float64(i)/qTag - 1
		return [m]complex128{r.a, r.h, (at(i+1).h - at(i-1).h) * qTag / 12, r.a * complex(tau, 0)}, 1 - math.Cos(2*math.Pi*float64(i)/n)
	}
	var b, s [m]complex128
	a := make([][]complex128, m)
	for p := range a {
		a[p] = make([]complex128, m)
	}
	for i := 1; i < n-1; i++ {
		x, w := row(i)
		y := get(at(i))
		for p := range x {
			c := cmplx.Conj(x[p]) * complex(w, 0)
			b[p] += c * y
			for q := range x {
				a[p][q] += c * x[q]
			}
		}
	}
	f, err := factor(a)
	if err != nil {
		return 0, 0, math.Inf(1)
	}
	f.solve(b[:], s[:])
	rr, ww := 0.0, 0.0
	for i := 1; i < n-1; i++ {
		x, w := row(i)
		e := get(at(i))
		for p := range x {
			e -= s[p] * x[p]
		}
		rr += w * real(e*cmplx.Conj(e))
		ww += w
	}
	return s[0], s[1], math.Sqrt(rr / ww)
}

// QControl runs the matched machine from switch-on.
func QControl(ctx context.Context, q *Quarter, g Gains, sc QScenario) ([]QSample, error) {
	n := q.Net()
	free := q.node(0, q.N)
	phi0 := qPhase * math.Pi / 180
	s, err := n.At(q.F, q.RL)
	if err != nil {
		return nil, err
	}
	ref := cmplx.Phase(s[0].V[free])
	open := sc.Set / n.Drive(s, cmplx.Rect(LimBus, phi0), LimBus, q.RL).Volts
	h := qStep
	if sc.Step > 0 {
		h = sc.Step
	}
	pl := &qplant{n: n, h: h}
	rl, dr, delay := q.RL, Drift{1, 1}, 0.0
	if err := pl.set(rl, dr); err != nil {
		return nil, err
	}
	fmax := qDfMax * q.F
	vpid := PID{Kp: g.VKp, Ki: g.VKi, Kd: g.VKd, Lo: 0, Hi: 1}
	ppid := PID{Kp: g.PKp, Ki: g.PKi, Lo: -4, Hi: 4}
	fpid := PID{Kp: g.FKp, Ki: g.FKi, Lo: math.Max(-fmax, MinFreq-q.F), Hi: fmax}
	var u, phi, df, theta, seenE, seenR float64
	var ring [2 * qTag]qrec
	var out []QSample
	rnd := rand.New(rand.NewPCG(1, 2))
	sense := func(v complex128) complex128 {
		if sc.Noise == 0 {
			return v
		}
		return v * complex(1+sc.Noise*rnd.NormFloat64(), sc.Noise*rnd.NormFloat64())
	}
	sub := int(math.Round(qCtl / h))
	for k := 0; float64(k)*qCtl < sc.Stop; k++ {
		if k%256 == 0 && ctx.Err() != nil {
			return nil, ctx.Err()
		}
		t := float64(k) * qCtl
		if k%20 == 0 { // disturbances, in steps of 10 µs
			nrl, nd, ndl := q.RL, Drift{1, 1}, 0.0
			for _, e := range sc.Events {
				if t < e.T-qCtl/2 {
					continue
				}
				x := 1.0
				if e.Dur > 0 {
					x = math.Min(1, (t-e.T)/e.Dur)
				}
				if e.RL > 0 {
					nrl = e.RL
				}
				if e.Oil > 0 {
					nd.Oil += (e.Oil - nd.Oil) * x
				}
				if e.Feed > 0 {
					nd.Feed += (e.Feed - nd.Feed) * x
				}
				if e.Delay != 0 {
					ndl += (e.Delay - ndl) * x
				}
			}
			delay = ndl
			if nrl != rl || nd != dr {
				rl, dr = nrl, nd
				if err := pl.set(rl, dr); err != nil {
					return nil, err
				}
			}
		}
		tag := 0.0
		if sc.Loops {
			tag = qWob * math.Sin(2*math.Pi*float64(k%qTag)/qTag)
		}
		late := 2 * math.Pi * (q.F + df) * delay // what the driver's delay does to signal 1
		bh, ba := cmplx.Rect(u*LimBus, phi0+phi+tag-late), complex(u*LimBus, 0)
		var clk complex128
		for i := 0; i < sub; i++ {
			theta += 2 * math.Pi * df * h
			clk = cmplx.Rect(1, theta)
			pl.step(bh*clk, ba*clk)
		}
		theta = math.Mod(theta, 2*math.Pi)
		back := cmplx.Conj(clk)
		vo, vt := pl.v("out")*back, pl.v(free)*back
		mo, mt := sense(vo), sense(vt)
		volts, meas, used := cmplx.Abs(vo)/rt2, cmplx.Abs(mo)/rt2, u
		set := math.Min(1, t/qSoft)
		if sc.VLoop {
			u = vpid.step(set-meas/sc.Set, meas/sc.Set, qCtl)
		} else {
			u = open * set
		}
		ring[k%(2*qTag)] = qrec{ba, bh, mo, mt}
		if sc.Loops && k%qTag == qTag-1 && t > qSoft+2*qTag*qCtl {
			lv, hv, r1 := qsplit(&ring, k+1, func(r qrec) complex128 { return r.vo })
			_, top, _ := qsplit(&ring, k+1, func(r qrec) complex128 { return r.vt })
			// Act only on a clean fit: a load step in the window is not a
			// phase error. The limit is a share of the load voltage: as a
			// share of signal 1's part it locks the loops out once the feed
			// has drifted and that part has shrunk into the noise.
			if r1 < qFit*cmplx.Abs(vo) {
				dt := qTag * qCtl
				seenE, seenR = cmplx.Phase(lv*ba/(hv*bh*cmplx.Rect(1, -tag))), cmplx.Phase(top*cmplx.Rect(1, -ref))
				phi, df = ppid.step(seenE, 0, dt), fpid.step(seenR, 0, dt)
			}
		}
		if k%5 == 0 {
			z := QSample{T: t, V: volts, U: used, F: q.F + df, Phi: qPhase + phi*180/math.Pi, RL: rl, Delay: delay, Dr: dr, VTop: cmplx.Abs(vt), SeenErr: seenE * 180 / math.Pi, SeenRes: seenR * 180 / math.Pi}
			hd, ad := bh*clk, ba*clk
			p := len(n.names) + len(n.l)
			z.PH = power(hd, pl.x[p])
			z.PL = power(ad, (2*ad-pl.v("ina")-pl.v("inb"))/RsrcL)
			if k%100 == 0 || len(out) == 0 {
				s, err := n.AtDrift(q.F+df, rl, dr)
				if err != nil {
					return nil, err
				}
				z.Res = cmplx.Phase(s[0].V[free]*cmplx.Rect(1, -ref)) * 180 / math.Pi
				z.Err = cmplx.Phase(s[1].V["out"]/s[0].V["out"]*cmplx.Rect(1, late-phi0-phi)) * 180 / math.Pi
			} else {
				z.Err, z.Res = out[len(out)-1].Err, out[len(out)-1].Res
			}
			out = append(out, z)
		}
	}
	return out, nil
}

// qStat sums up one window of a run: mean volts and drive, largest departure
// from the setpoint [%], angle error, frequency, input power.
func qStat(s []QSample, set, lo, hi float64) (v, dev, u, err, f, in float64) {
	n := 0.0
	for _, x := range s {
		if x.T < lo || x.T > hi-qCtl/2 { // an event at hi is not in the window
			continue
		}
		v, u, f, in = v+x.V, u+x.U, f+x.F, in+x.PH+x.PL
		dev = math.Max(dev, 100*math.Abs(x.V/set-1))
		err = math.Max(err, math.Abs(x.Err))
		n++
	}
	return v / n, dev, u / n, err, f / n, in / n
}

func controlMatched(dir string) error {
	q, err := Matched()
	if err != nil {
		return err
	}
	fmt.Printf("== Two signals on the matched machine: %.2f MHz, %.0f V set, gains %+v ==\n", q.F/1e6, qSet, QGains)
	fmt.Println("  Signal 1 drives coil 1 with a lead; signal 2 is the clock and drives both half-bridges.")
	modes := []struct {
		n        string
		v, loops bool
		noise    float64
	}{{"closed", true, true, 0}, {"closed_noise", true, true, 0.01}, {"voltage_only", true, false, 0}, {"open", false, false, 0}}
	runs, errs := make([][]QSample, len(modes)), make([]error, len(modes))
	var wg sync.WaitGroup
	for i, m := range modes {
		wg.Add(1)
		go func() {
			defer wg.Done()
			sc := QFull()
			sc.VLoop, sc.Loops, sc.Noise = m.v, m.loops, m.noise
			runs[i], errs[i] = QControl(context.Background(), q, QGains, sc)
		}()
	}
	wg.Wait()
	if err := errors.Join(errs...); err != nil {
		return err
	}
	for i, m := range modes {
		fmt.Printf("  %s\n    %-10s %8s %8s %6s %8s %9s %8s %6s\n", m.n, "settled", "volts", "worst %", "drive", "angle °", "f MHz", "watts in", "η")
		for _, w := range qWindows {
			v, dev, u, e, f, in := qStat(runs[i], qSet, w.lo, w.hi)
			rl := q.RL
			for _, x := range runs[i] {
				if x.T < w.hi-qCtl/2 {
					rl = x.RL
				}
			}
			fmt.Printf("    %-10s %8.1f %8.2f %6.3f %8.1f %9.4f %8.0f %6.2f\n", w.n, v, dev, u, e, f/1e6, in, v*v/rl/in)
		}
		var rows [][]float64
		var top, ph, pl, vm float64
		for _, s := range runs[i] {
			rows = append(rows, []float64{s.T, s.V, s.U, s.F, s.Phi, s.RL, s.Delay, s.Dr.Oil, s.Dr.Feed, s.Err, s.Res, s.PH, s.PL, s.VTop})
			top, ph, pl, vm = math.Max(top, s.VTop), math.Max(ph, s.PH), math.Max(pl, s.PL), math.Max(vm, s.V)
		}
		fmt.Printf("    peaks: load %.0f V rms, coil 1's free end %.0f V pk, HV drive %.0f W, half-bridges %.0f W\n", vm, top, ph, pl)
		if err := save(dir, "control_matched_"+m.n, []string{"t", "V", "u", "f", "phi", "RL", "delay", "oil", "feed", "err", "res", "PH", "PL", "Vtop"}, rows); err != nil {
			return err
		}
	}
	return nil
}
