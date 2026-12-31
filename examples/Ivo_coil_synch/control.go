// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"math"
	"math/cmplx"
	"time"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/evo"
)

// The feedback simulation. The network is linear, so its phasors relative
// to a clock at the design frequency ω0 obey, exactly,
//
//	E·dx/dt + (K + jω0E)·x = b(t),
//
// with b(t) the drives' complex amplitudes. A frequency command f0 + Δf is
// the drive angle θ = ∫2πΔf dt, so the matrices change only when the load
// or the gap does. Integrated with BDF2 on q = E·x (the charges and flux
// linkages, which stay continuous when the gap moves). The switching ripple
// of the bridges is left out; bridge.go checks the fundamentals.
type plant struct {
	n    *Net
	rl   float64
	h    float64
	e    [][]float64
	f    *lu
	x    []complex128
	q, p []complex128 // E·x now and one step ago
	rhs  []complex128
}

func (p *plant) set(n *Net, rl float64) error {
	e, k := n.matrices(rl, n.D.CS)
	w := 2 * math.Pi * n.D.F
	a := make([][]complex128, len(e))
	for i := range a {
		a[i] = make([]complex128, len(e))
		for j := range a[i] {
			a[i][j] = complex(k[i][j]+1.5/p.h*e[i][j], w*e[i][j])
		}
	}
	f, err := factor(a)
	if err != nil {
		return err
	}
	p.n, p.rl, p.e, p.f = n, rl, e, f
	if p.x == nil {
		p.x, p.q, p.p, p.rhs = make([]complex128, len(e)), make([]complex128, len(e)), make([]complex128, len(e)), make([]complex128, len(e))
	}
	return nil
}

func (p *plant) step(v drives) {
	b := p.n.rhs(v)
	for i := range b {
		b[i] += (2*p.q[i] - 0.5*p.p[i]) / complex(p.h, 0)
	}
	p.f.solve(b, p.x)
	p.p, p.q = p.q, p.p
	for i, r := range p.e {
		s := complex(0, 0)
		for j, m := range r {
			if m != 0 {
				s += complex(m, 0) * p.x[j]
			}
		}
		p.q[i] = s
	}
}

func (p *plant) v(name string) complex128 { return p.x[p.n.at[name]] }

// PID is a discrete controller with the derivative on the measurement and
// clamped output (integration stops while the output is at a limit and the
// error pushes it further).
type PID struct {
	Kp, Ki, Kd float64
	Lo, Hi     float64
	i, last    float64
	started    bool
}

func (c *PID) step(err, meas, dt float64) float64 {
	d := 0.0
	if c.started {
		d = -(meas - c.last) / dt
	}
	c.last, c.started = meas, true
	i := c.i + c.Ki*err*dt
	u := c.Kp*err + i + c.Kd*d
	if (u > c.Hi && err > 0) || (u < c.Lo && err < 0) {
		i = c.i
	}
	c.i = i
	return math.Max(c.Lo, math.Min(c.Hi, c.Kp*err+i+c.Kd*d))
}

// Gains of the three loops. Load voltage in units of the setpoint; angles
// in radians; frequency command in hertz.
type Gains struct {
	VKp, VKi, VKd float64 // load voltage → common amplitude u of both drives
	PKp, PKi      float64 // phase between the two contributions → HV drive phase
	FKp, FKi      float64 // HV resonance angle → frequency [Hz/rad, Hz/(rad·s)]
}

// Controller timing (declared): what a small DSP does easily.
const (
	hStep  = 4e-6   // integration step [s]
	tCtl   = 40e-6  // sampling and voltage loop [s]
	nTag   = 100    // samples per period of the tag (4 ms, 250 Hz)
	tagAmp = 0.12   // tag: HV phase wobble, 7° peak [rad]
	tFelt  = 0.4e-3 // the drives are compared after a lag like the network's own [s]
	uMax   = 1.4    // drive amplitude limit, relative to the design's
	dfMax  = 8000.0 // frequency command limit [Hz]
)

const maxResid = 0.35 // largest fit residual the sync loops act on, relative to the tag itself (about 0.16 when quiet)

// record is one sample: both drives (lagged like the network) and the two
// measured voltages, all referred to the controller's clock.
type record struct{ a, h, vo, vt complex128 }

// split fits a measured voltage over the last two tag periods by
//
//	y = l·a + h·hdrive + m·a·τ      (Hann-weighted least squares),
//
// l and h being the output per volt of the half-bridges and of the HV drive
// and m a slow drift. The phase tag (and any correction of the phase) keeps
// the two drives distinguishable. It returns l, h, m and the relative
// residual.
func split(ring *[2 * nTag]record, start int, get func(record) complex128) (l, h, m complex128, resid float64) {
	var a [3][3]complex128
	var b [3]complex128
	yy := 0.0
	const n = 2 * nTag
	row := func(i int) ([3]complex128, complex128, float64) {
		q := ring[(start+i)%n]
		tau := (float64(i)+0.5)/nTag - 1
		return [3]complex128{q.a, q.h, q.a * complex(tau, 0)}, get(q), 1 - math.Cos(2*math.Pi*(float64(i)+0.5)/n)
	}
	for i := 0; i < n; i++ {
		x, y, w := row(i)
		for p := range x {
			c := cmplx.Conj(x[p]) * complex(w, 0)
			b[p] += c * y
			for q := range x {
				a[p][q] += c * x[q]
			}
		}
		yy += w * real(y*cmplx.Conj(y))
	}
	rows := [][]complex128{a[0][:], a[1][:], a[2][:]}
	f, err := factor(rows)
	if err != nil || yy == 0 {
		return 0, 0, 0, 1
	}
	var s [3]complex128
	f.solve(b[:], s[:])
	rr := 0.0
	for i := 0; i < n; i++ {
		x, y, w := row(i)
		e := y - s[0]*x[0] - s[1]*x[1] - s[2]*x[2]
		rr += w * real(e*cmplx.Conj(e))
	}
	return s[0], s[1], s[2], math.Sqrt(rr / yy)
}

// Event changes the load or moves the HV coil.
type Event struct {
	T, Dur float64 // start, and duration of a gap move [s]
	RL     float64 // new load (0 = unchanged) [Ω]
	Gap    float64 // new gap (0 = unchanged) [m]
}

// Sample is one recorded instant.
type Sample struct {
	T, V, W, U, F, Phi, RL, Gap float64
	Err                         float64 // true angle between the contributions at the present settings [deg]
	Seen                        float64 // the same as the controller estimates it [deg]
	Res                         float64 // true angle of the HV resonance from its reference [deg]
	VTop, IA                    float64
}

// Scenario is one run.
type Scenario struct {
	Stop, Set float64 // end time [s], load voltage setpoint [V rms]
	Events    []Event
	Loops     bool // sync loops (phase and frequency) on
	VLoop     bool // voltage loop on (else the design's fixed drive, scaled to Set)
	True      bool // record the true phase error (costs a solve per sample)
}

// Control runs the machine under feedback from switch-on.
func Control(ctx context.Context, d Design, g Gains, sc Scenario) ([]Sample, error) {
	st := NewStack(d)
	net, err := d.Net(st)
	if err != nil {
		return nil, err
	}
	pair, err := net.units(d)
	if err != nil {
		return nil, err
	}
	ref := cmplx.Phase(pair.H.V["top"]) // angle of V_top per HV volt at resonance
	open := sc.Set / pair.At(d).Volts() // open-loop amplitude that gives the setpoint
	pl := &plant{h: hStep}
	if err := pl.set(net, d.RL); err != nil {
		return nil, err
	}
	vpid := PID{Kp: g.VKp, Ki: g.VKi, Kd: g.VKd, Lo: 0, Hi: uMax}
	phi0 := d.Phase * math.Pi / 180
	ppid := PID{Kp: g.PKp, Ki: g.PKi, Lo: -4, Hi: 4}
	fpid := PID{Kp: g.FKp, Ki: g.FKi, Lo: math.Max(-dfMax, MinFreq-d.F), Hi: dfMax}
	u, phi, df, theta := 0.0, 0.0, 0.0, 0.0
	rl, gap, gap0 := d.RL, d.Gap, d.Gap
	seen := 0.0
	var ring [2 * nTag]record
	var fa, fh complex128 // drives as the network has felt them
	var out []Sample
	sub := int(math.Round(tCtl / hStep))
	const moveEvery = 50 // rebuild the geometry every 2 ms while the gap moves
	for k := 0; float64(k)*tCtl < sc.Stop; k++ {
		if k%256 == 0 && ctx.Err() != nil {
			return nil, ctx.Err()
		}
		t := float64(k) * tCtl
		// Disturbances.
		nrl, ngap := rl, gap
		for _, e := range sc.Events {
			if e.RL > 0 && t >= e.T {
				nrl = e.RL
			}
			if e.Gap > 0 && t >= e.T && t < e.T+e.Dur+2*tCtl*moveEvery {
				if t < e.T+tCtl/2 {
					gap0 = gap
				}
				ngap = gap0 + (e.Gap-gap0)*math.Min(1, (t-e.T)/e.Dur)
			}
		}
		if ngap != gap && k%moveEvery == 0 {
			gap = ngap
			x := d
			x.Gap = gap
			if net, err = x.Net(NewStack(x)); err != nil {
				return nil, err
			}
			rl = nrl
			if err := pl.set(net, rl); err != nil {
				return nil, err
			}
		} else if nrl != rl {
			rl = nrl
			if err := pl.set(net, rl); err != nil {
				return nil, err
			}
		}
		drive := u
		// Drives for this sampling period, with the tag on the HV phase.
		tag := tagAmp * math.Sin(2*math.Pi*float64(k%nTag)/nTag)
		if !sc.Loops {
			tag = 0
		}
		for i := 0; i < sub; i++ {
			theta += 2 * math.Pi * df * hStep
			a := cmplx.Rect(u*d.VB, theta)
			pl.step(drives{h: cmplx.Rect(u*d.VH, theta+phi0+phi+tag), a: a, b: a * d.antiSign()})
		}
		theta = math.Mod(theta, 2*math.Pi)
		// Measurements, referred to the controller's own clock.
		clk := cmplx.Rect(1, -theta)
		vo, vt := pl.v("out")*clk, pl.v("top")*clk
		volts := cmplx.Abs(vo) / rt2
		// Voltage loop: one amplitude for both drives, soft start in 10 ms.
		set := math.Min(1, t/10e-3)
		if sc.VLoop {
			u = vpid.step(set-volts/sc.Set, volts/sc.Set, tCtl)
		} else {
			u = open * set
		}
		lag := complex(tCtl/tFelt, 0)
		fa += (complex(drive*d.VB, 0) - fa) * lag
		fh += (cmplx.Rect(drive*d.VH, phi0+phi+tag) - fh) * lag
		ring[k%(2*nTag)] = record{fa, fh, vo, vt}
		// Sync loops, once per tag period.
		if sc.Loops && k%nTag == nTag-1 && t > 12e-3 {
			lv, hv, _, r1 := split(&ring, k+1, func(q record) complex128 { return q.vo })
			_, top, _, _ := split(&ring, k+1, func(q record) complex128 { return q.vt })
			// Act only on a clean fit: a load step inside the window is not
			// a phase error.
			if r1*cmplx.Abs(vo) < maxResid*tagAmp*cmplx.Abs(hv*fh) {
				seen = cmplx.Phase(lv * fa / (hv * cmplx.Rect(cmplx.Abs(fh), phi0+phi)))
				dt := nTag * tCtl
				phi = ppid.step(seen, 0, dt)
				// Above the resonance V_top lags further: a negative angle
				// error calls for a lower frequency.
				df = fpid.step(cmplx.Phase(top*cmplx.Rect(1, -ref)), 0, dt)
			}
		}
		if k%nTag == nTag/2 || (sc.True && k%5 == 0) {
			s := Sample{T: t, V: volts, W: volts * volts / rl, U: u, F: d.F + df, Phi: math.Mod(d.Phase+phi*180/math.Pi+720, 360),
				RL: rl, Gap: gap, Seen: seen * 180 / math.Pi, VTop: cmplx.Abs(vt), IA: cmplx.Abs(pl.v("sa")-cmplx.Rect(u*d.VB, theta)) / RsrcL / rt2}
			if k%nTag == nTag/2 || len(out) == 0 {
				x := d
				x.F, x.RL = d.F+df, rl
				p, err := net.units(x)
				if err != nil {
					return nil, err
				}
				s.Res = cmplx.Phase(p.H.V["top"]*cmplx.Rect(1, -ref)) * 180 / math.Pi
				s.Err = cmplx.Phase(p.L.V["out"]/p.H.V["out"]*cmplx.Rect(1, -phi0-phi)) * 180 / math.Pi
			} else {
				s.Err, s.Res = out[len(out)-1].Err, out[len(out)-1].Res
			}
			out = append(out, s)
		}
	}
	return out, nil
}

// quality scores a run: time-averaged voltage error and cosine loss of the
// synchronization and of the HV resonance after the soft start, plus
// overshoot beyond 10 %.
func quality(s []Sample, set float64) float64 {
	e, n := 0.0, 0.0
	for _, x := range s {
		if x.T < 15e-3 {
			continue
		}
		dv := math.Abs(x.V/set - 1)
		e += dv + (1 - math.Cos(x.Err*math.Pi/180)) + (1 - math.Cos(x.Res*math.Pi/180)) + 5*math.Max(0, x.V/set-1.1)
		n++
	}
	if n == 0 || math.IsNaN(e) {
		return 10
	}
	return e / n
}

// HandGains are first guesses from the plant: the envelope settles in about
// 0.4 ms; the resonance angle turns about 1 rad per 1.1 kHz.
var HandGains = Gains{VKp: 0.3, VKi: 400, VKd: 0, PKp: 0.2, PKi: 20, FKp: 200, FKi: 2e4}

// Tuned are the gains found by TuneGains on the KVA design (set 800 V,
// population 32, 16 generations, seed 1), rounded.
var Tuned = Gains{VKp: 0.09, VKi: 3200, VKd: 3.1e-6, PKp: 0.094, PKi: 1, FKp: 69, FKi: 7.4e4}

// TuneScenario is the disturbance the gains are tuned on: load steps both
// ways and the HV coil moved 3 mm.
func TuneScenario(d Design, set float64) Scenario {
	return Scenario{Stop: 0.16, Set: set, Loops: true, VLoop: true, Events: []Event{
		{T: 0.03, RL: 0.7 * d.RL}, {T: 0.05, RL: 1.3 * d.RL}, {T: 0.07, Dur: 0.03, Gap: d.Gap - 3e-3}}}
}

// TuneGains evolves the seven gains.
func TuneGains(ctx context.Context, d Design, set float64, pop, gens int, seed uint64) (Gains, *evo.State, error) {
	h := HandGains
	gene := func(n string, v float64) evo.Gene { return evo.Gene{Name: n, Min: v / 20, Max: v * 20} }
	space := evo.Space{gene("VKp", h.VKp), gene("VKi", h.VKi), {Name: "VKd", Min: 1e-7, Max: 1e-3},
		gene("PKp", h.PKp), gene("PKi", h.PKi), gene("FKp", h.FKp), gene("FKi", h.FKi)}
	dec := func(v []float64) Gains { return Gains{v[0], v[1], v[2], v[3], v[4], v[5], v[6]} }
	sc := TuneScenario(d, set)
	r, err := evo.Run(ctx, evo.Problem{Space: space,
		Build: func([]float64) (*circuit.Circuit, error) { return placeholder() },
		Objectives: []evo.Objective{{Name: "regulation and synchronization", Weight: 1, Eval: func(e *evo.Eval) (float64, error) {
			s, err := Control(e.Ctx, d, dec(e.Values), sc)
			if err != nil {
				return 0, err
			}
			return quality(s, set), nil
		}}}}, evo.Options{Population: pop, Generations: gens, Seed: seed, Elite: 2, Sigma: 0.25, Timeout: 5 * time.Minute}, nil, nil)
	if err != nil {
		return Gains{}, nil, err
	}
	return dec(r.Best.Values), r, nil
}
