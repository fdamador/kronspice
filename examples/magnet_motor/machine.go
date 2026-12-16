// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"errors"
	"fmt"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/exchange"
	"github.com/fdamador/kronspice/output"
)

// The machine as one Kron system (doc/magnet-motor-kron.md): three N
// elements on one shaft node w, each a frame-I machine whose inductance
// matrix carries the motion. Each stage's shaft port goes through a 0 V
// source (VTM, VTA, VTB) whose current is that stage's torque on the shaft.

// MotorSpec is the drive motor, Hoffmann eq. 42 with an auxiliary winding
// at 90°: windings main, aux, cage d, cage q.
func (d Design) MotorSpec() *circuit.MachineSpec {
	s := circuit.NewMachineSpec(4)
	s.L0[0][0], s.L0[1][1], s.L0[2][2], s.L0[3][3] = d.Ls, d.A*d.A*d.Ls, d.Lr, d.Lr
	h := s.Harmonic(1)
	h.Cos[0][2], h.Cos[2][0] = d.M, d.M
	h.Sin[0][3], h.Sin[3][0] = -d.M, -d.M
	h.Sin[1][2], h.Sin[2][1] = d.A*d.M, d.A*d.M
	h.Cos[1][3], h.Cos[3][1] = d.A*d.M, d.A*d.M
	return s
}

// GenSpec is generator A: winding 1 the magnet ring (held at Im), windings
// 2…13 the tooth coils.
func (d Design) GenSpec() *circuit.MachineSpec {
	s := circuit.NewMachineSpec(1 + Poles)
	s.L0[0][0] = Lm0
	s.IC[0] = Im
	h6 := s.Harmonic(PP)
	h12 := s.Harmonic(2 * PP)
	h12.Cos[0][0] = 2 * d.Wcog() / (Im * Im)
	for k := 1; k <= Poles; k++ {
		s.L0[k][k] = d.Lc0()
		h6.Cos[0][k], h6.Cos[k][0] = d.PsiA()/Im, d.PsiA()/Im
		h12.Cos[k][k] = d.Lc12()
	}
	return s
}

// BSpec is stage B: rotor ring and stator ring, both held at Im, their
// mutual −U_B(θ)/Im² with U_B the interaction energy (like poles facing
// at θ = PhiB). Without a cam that is one harmonic; with a cam U_B(θ) is
// expanded in harmonics of 6θ (Fourier series by quadrature).
func (d Design) BSpec() *circuit.MachineSpec {
	s := circuit.NewMachineSpec(2)
	s.L0[0][0], s.L0[1][1] = Lm0, Lm0
	s.IC[0], s.IC[1] = Im, Im
	const n, nq = 8, 720
	for h := 0; h <= n; h++ {
		var c, sn float64
		for q := 0; q < nq; q++ {
			th := 2 * math.Pi / PP * (float64(q) + 0.5) / nq
			u := -d.UB(th) / (Im * Im)
			c += u * math.Cos(float64(h*PP)*th)
			sn += u * math.Sin(float64(h*PP)*th)
		}
		c, sn = c/nq, sn/nq
		if h > 0 {
			c, sn = 2*c, 2*sn
		}
		if math.Abs(c) < 1e-12*d.WB()/(Im*Im) && math.Abs(sn) < 1e-12*d.WB()/(Im*Im) {
			continue
		}
		if h == 0 {
			s.L0[0][1], s.L0[1][0] = c, c
			continue
		}
		hm := s.Harmonic(h * PP)
		hm.Cos[0][1], hm.Cos[1][0] = c, c
		hm.Sin[0][1], hm.Sin[1][0] = sn, sn
	}
	return s
}

// Sync is the motor's synchronous speed [rad/s] (two poles).
func (d Design) Sync() float64 { return 2 * math.Pi * d.F }

// Circuit builds the whole axle, starting at shaft speed omega0.
func (d Design) Circuit(omega0 float64) (*circuit.Circuit, error) { return d.circuitJ(omega0, d.J()) }

func (d Design) circuitJ(omega0, j float64) (*circuit.Circuit, error) {
	b := circuit.NewBuilder("Magnet motor experiment (FDA design)").
		Domain(exchange.Mechanical, "w", "wm", "wa").
		MachineModel("mmot", d.MotorSpec()).MachineModel("mgen", d.GenSpec()).
		VoltageWave("VS", "s", "0", circuit.Waveform{Kind: circuit.WaveSin, Args: []float64{0, d.Vrms * math.Sqrt2, d.F}}).
		Resistor("RS", "s", "m1", d.Rs).
		Capacitor("CRUN", "s", "x", d.Crun).Resistor("RA", "x", "m2", d.Ra).
		Resistor("RR3", "r3", "0", d.Rr).Resistor("RR4", "r4", "0", d.Rr).
		Machine("NMOT", "mmot", [][2]string{{"m1", "0"}, {"m2", "0"}, {"r3", "0"}, {"r4", "0"}}, "wm", "0").
		VoltageSource("VTM", "wm", "w", 0)

	// Generator A: magnet ring held by IMA; coils in series, then their
	// copper (RC) and the load (RL).
	b.CurrentSource("IMA", "0", "ma", Im).Resistor("RPA", "ma", "0", Rp)
	wa := [][2]string{{"ma", "0"}}
	prev := "0"
	for k := 1; k <= Poles; k++ {
		n := fmt.Sprintf("c%d", k)
		wa = append(wa, [2]string{n, prev})
		if k < Poles {
			// insulation leak to the frame, so each joint between coils
			// has a DC path (two inductors in series alone have none)
			b.Resistor(fmt.Sprintf("RJ%d", k), n, "0", Rp)
		}
		prev = n
	}
	b.Resistor("RC", prev, "out", Poles*d.Rc()).Resistor("RL", "out", "0", d.RL).
		Machine("NGEN", "mgen", wa, "wa", "0").VoltageSource("VTA", "wa", "w", 0)

	if d.BOn {
		b.Domain(exchange.Mechanical, "wb").MachineModel("mb", d.BSpec()).
			CurrentSource("IMR", "0", "br", Im).CurrentSource("IMS", "0", "bs", Im).
			Resistor("RPR", "br", "0", Rp).Resistor("RPS", "bs", "0", Rp).
			Machine("NB", "mb", [][2]string{{"br", "0"}, {"bs", "0"}}, "wb", "0").
			VoltageSource("VTB", "wb", "w", 0)
	}
	b.CapacitorIC("CJ", "w", "0", j, omega0).Resistor("RF", "w", "0", 1/d.Bf)
	return b.BuildTransient()
}

// Meters are the readings of the diagram's meters over the measuring
// window (whole supply cycles after the shaft has settled).
type Meters struct {
	// Meter 1: motor input from the mains.
	Vin, Iin, Pin, KVA, PF float64
	// Meter 2: shaft.
	Omega, RPM, Ripple float64 // mean speed, rpm, peak-to-peak speed / mean
	TMotor             float64 // mean motor torque [N·m] (supply-cycle window)
	TA, TB             float64 // mean torques of A and B over whole turns [N·m]
	PShaftA, PShaftB   float64 // ⟨ω·T_A⟩, ⟨ω·T_B⟩ over whole turns [W]: negative = drag
	TBPeak             float64 // stage B's peak torque [N·m]
	// Meter 3: coil output.
	Vout, Iout, Pout float64
	// Books [W].
	PMagnets            float64 // net power from all magnet windings' sources (supply-cycle window)
	PMagTurns           float64 // the same over whole turns of the shaft
	Turns               int     // whole turns in the window
	PMotorCu, PCoilCu   float64
	PFriction, PStorage float64
	Residual            float64 // Pin + PMagnets − losses − Pout − PStorage
	Drift               float64 // d(½Jω̄²)/dt of the mean speed [W]: not yet settled if large
	Stalled             bool
	Ledger              float64 // kronspice ledger mismatch ÷ input energy, whole run
	Eff                 float64 // Pout / Pin
}

// ErrStalled marks a design whose shaft did not reach running speed.
var ErrStalled = errors.New("magnet_motor: shaft stalled")

// RunSpec is the time stepping of one run.
type RunSpec struct {
	Settle, Measure float64 // [s]
	PerCycle        int     // time points per supply cycle
}

// DefaultRun settles 0.6 s (from the running speed) and measures 30
// supply cycles, 400 points per cycle (the report's runs).
func DefaultRun() RunSpec { return RunSpec{Settle: 0.6, Measure: 0.5, PerCycle: 400} }

// GARun is the evolution's cheaper stepping; the front is re-run with
// DefaultRun.
func GARun() RunSpec { return RunSpec{Settle: 0.5, Measure: 0.25, PerCycle: 200} }

// SlipStiffness is the drive motor's torque per rad/s of slip near its
// running speed [N·m·s] (measured: 0.035 from examples/hoffmann_motor's
// values), used only to size the settling time.
const SlipStiffness = 0.035

// Adapt lengthens the settling time to six mechanical time constants
// J/SlipStiffness (a big stage B adds inertia) and refines the time step
// when stage B's torque swing is large, so integration error stays below
// the books' tolerance (checked by Residual on every run).
func (d Design) Adapt(rs RunSpec) RunSpec {
	rs.Settle = math.Ceil(math.Max(rs.Settle, 6*d.J()/SlipStiffness)*d.F) / d.F
	pc := rs.PerCycle
	switch wb := d.WB(); {
	case wb > 20:
		pc *= 4
	case wb > 5:
		pc *= 2
	}
	rs.PerCycle = pc
	return rs
}

// Result is one run: the meters and the waveforms of the measuring window.
type Result struct {
	Meters
	T, W, TBw, Vs, Is, VL []float64 // window waveforms
	TAw, TMw              []float64 // A's and the motor's torque on the shaft [N·m], + = forward
	Theta                 []float64 // shaft angle from t = 0 (the N elements' θ) [rad]
}

// RunningSpeed finds the steady shaft speed quickly: stage B, whose
// average torque is zero, is left off and the shaft inertia is the motor's
// and A's only, so the speed settles in a fraction of a second.
func (d Design) RunningSpeed(ctx context.Context, rs RunSpec) (float64, error) {
	d.BOn = false
	c, err := d.circuitJ(0.97*d.Sync(), d.J())
	if err != nil {
		return 0, err
	}
	step := 1 / (d.F * float64(rs.PerCycle))
	stop := 0.6
	wf, err := analysis.Tran(c, analysis.TranSpec{Step: step, Stop: stop, MaxStep: step, UIC: true},
		analysis.TranOptions{Options: analysis.Options{RelTol: 1e-5, Context: ctx}, MaxSteps: 2_000_000})
	if err != nil {
		return 0, err
	}
	w, _ := wf.NodeVoltage("w")
	var s, n float64
	for k, t := range wf.Time {
		if t >= stop-5/d.F {
			s += w[k]
			n++
		}
	}
	return s / n, nil
}

// Run simulates the design from its running speed and reads the meters.
func (d Design) Run(ctx context.Context, rs RunSpec) (Result, error) {
	w0, err := d.RunningSpeed(ctx, rs)
	if err != nil {
		return Result{}, err
	}
	if w0 < 0.5*d.Sync() {
		return Result{}, ErrStalled
	}
	c, err := d.Circuit(w0)
	if err != nil {
		return Result{}, err
	}
	rs = d.Adapt(rs)
	step := 1 / (d.F * float64(rs.PerCycle))
	// half a step past the window: a final step of ~1e-8 s (float rounding
	// of n·step against Stop) makes the machine element's Newton fail
	stop := (float64(int(math.Round((rs.Settle+rs.Measure)*d.F*float64(rs.PerCycle)))) + 0.5) * step
	wf, err := analysis.Tran(c, analysis.TranSpec{Step: step, Stop: stop, MaxStep: step, UIC: true},
		analysis.TranOptions{Options: analysis.Options{RelTol: 1e-5, Context: ctx}, MaxSteps: 2_000_000})
	if err != nil {
		return Result{}, err
	}
	get := func(name string) []float64 {
		for i, n := range wf.ElementNames {
			if equalFold(n, name) {
				return wf.P[i]
			}
		}
		return nil
	}
	cur := func(name string) []float64 { v, _ := wf.ElementCurrent(name); return v }
	node := func(name string) []float64 { v, _ := wf.NodeVoltage(name); return v }

	t := wf.Time
	t0 := rs.Settle
	w := node("w")
	vs, is := node("s"), cur("VS")
	vout, iout := node("out"), cur("RL")
	tm, ta := cur("VTM"), cur("VTA")
	tb := make([]float64, len(t))
	if d.BOn {
		tb = cur("VTB")
	}
	// over [ta, tb] with linear interpolation at the ends
	meanOver := func(f func(k int) float64, ta, tb float64) float64 {
		var s float64
		for k := 1; k < len(t); k++ {
			a, b := math.Max(t[k-1], ta), math.Min(t[k], tb)
			if b <= a {
				continue
			}
			dt := t[k] - t[k-1]
			fa := f(k-1) + (f(k)-f(k-1))*(a-t[k-1])/dt
			fb := f(k-1) + (f(k)-f(k-1))*(b-t[k-1])/dt
			s += 0.5 * (fa + fb) * (b - a)
		}
		return s / (tb - ta)
	}
	mean := func(f func(k int) float64) float64 { return meanOver(f, t0, t0+rs.Measure) }
	rms := func(x []float64) float64 { return math.Sqrt(mean(func(k int) float64 { return x[k] * x[k] })) }
	sumP := func(names ...string) func(k int) float64 {
		var ps [][]float64
		for _, n := range names {
			if p := get(n); p != nil {
				ps = append(ps, p)
			}
		}
		return func(k int) float64 {
			s := 0.0
			for _, p := range ps {
				s += p[k]
			}
			return s
		}
	}

	var m Meters
	m.Vin, m.Iin = rms(vs), rms(is)
	m.Pin = -mean(sumP("VS"))
	m.KVA = m.Vin * m.Iin / 1000
	m.PF = m.Pin / (m.Vin * m.Iin)
	m.Omega = mean(func(k int) float64 { return w[k] })
	m.RPM = m.Omega * 60 / (2 * math.Pi)
	lo, hi := math.Inf(1), math.Inf(-1)
	var tbpk float64
	for k := range t {
		if t[k] < t0 {
			continue
		}
		lo, hi = math.Min(lo, w[k]), math.Max(hi, w[k])
		tbpk = math.Max(tbpk, math.Abs(tb[k]))
	}
	m.Ripple = (hi - lo) / m.Omega
	m.TBPeak = tbpk
	m.TMotor = mean(func(k int) float64 { return tm[k] })
	// whole turns of the shaft from t0: θ by the trapezoidal rule
	th, t1, turns := 0.0, t0, 0
	for k := 1; k < len(t); k++ {
		if t[k-1] < t0 {
			continue
		}
		d := 0.5 * (w[k] + w[k-1]) * (t[k] - t[k-1])
		for n := turns + 1; th+d >= 2*math.Pi*float64(n); n++ {
			t1 = t[k-1] + (t[k]-t[k-1])*(2*math.Pi*float64(n)-th)/d
			turns = n
		}
		th += d
	}
	m.Turns = turns
	if turns > 0 {
		m.TA = meanOver(func(k int) float64 { return ta[k] }, t0, t1)
		m.TB = meanOver(func(k int) float64 { return tb[k] }, t0, t1)
		m.PShaftA = meanOver(func(k int) float64 { return w[k] * ta[k] }, t0, t1)
		m.PShaftB = meanOver(func(k int) float64 { return w[k] * tb[k] }, t0, t1)
		m.PMagTurns = -meanOver(sumP("IMA", "IMR", "IMS"), t0, t1)
	}
	m.Vout, m.Iout = rms(vout), rms(iout)
	m.Pout = mean(sumP("RL"))
	m.PMagnets = -mean(sumP("IMA", "IMR", "IMS"))
	m.PMotorCu = mean(sumP("RS", "RA", "RR3", "RR4"))
	m.PCoilCu = mean(sumP("RC"))
	m.PFriction = mean(sumP("RF", "RPA", "RPR", "RPS"))
	// storage: shaft kinetic energy and every winding's ½iᵀLi, from the
	// kronspice ledger's stored-energy series over the window
	se := wf.Ledger.StoredEnergy
	at := func(y []float64, tq float64) float64 { return output.Interp(t, y, tq) }
	m.PStorage = (at(se, t0+rs.Measure) - at(se, t0)) / rs.Measure
	k0 := 0
	for k0 < len(t) && t[k0] < t0 {
		k0++
	}
	// shaft drift: mean speed over the first and the last two whole
	// turns of the window (whole turns, so stage B's ripple cancels)
	var ths, tts []float64
	thc := 0.0
	for k := 1; k < len(t); k++ {
		if t[k-1] < t0 {
			continue
		}
		if len(ths) == 0 {
			ths, tts = append(ths, 0), append(tts, t[k-1])
		}
		thc += 0.5 * (w[k] + w[k-1]) * (t[k] - t[k-1])
		ths, tts = append(ths, thc), append(tts, t[k])
	}
	tAt := func(th float64) float64 { return output.Interp(ths, tts, th) }
	if thc > 8*math.Pi {
		ta, tz := tAt(4*math.Pi), tAt(thc-4*math.Pi)
		wA, wZ := 4*math.Pi/(ta-tts[0]), 4*math.Pi/(tts[len(tts)-1]-tz)
		m.Drift = d.J() * 0.5 * (wZ*wZ - wA*wA) / (0.5*(tz+tts[len(tts)-1]) - 0.5*(tts[0]+ta))
	}
	m.Residual = m.Pin + m.PMagnets - m.PMotorCu - m.PCoilCu - m.PFriction - m.Pout - m.PStorage
	l := wf.Ledger
	if l.EnergyIn > 0 {
		m.Ledger = l.IntegrationMismatch / l.EnergyIn
	}
	if m.Pin > 0 {
		m.Eff = m.Pout / m.Pin
	}
	m.Stalled = m.Omega < 0.5*d.Sync()

	r := Result{Meters: m}
	thAbs := 0.0
	for k := 1; k < k0 && k < len(t); k++ {
		thAbs += 0.5 * (w[k] + w[k-1]) * (t[k] - t[k-1])
	}
	for k := k0; k < len(t); k++ {
		if k > 0 {
			thAbs += 0.5 * (w[k] + w[k-1]) * (t[k] - t[k-1])
		}
		r.Theta = append(r.Theta, thAbs)
		r.TAw = append(r.TAw, ta[k])
		r.TMw = append(r.TMw, tm[k])
		r.T = append(r.T, t[k])
		r.W = append(r.W, w[k])
		r.TBw = append(r.TBw, tb[k])
		r.Vs = append(r.Vs, vs[k])
		r.Is = append(r.Is, is[k])
		r.VL = append(r.VL, vout[k])
	}
	if m.Stalled {
		return r, ErrStalled
	}
	return r, nil
}

func equalFold(a, b string) bool {
	if len(a) != len(b) {
		return false
	}
	for i := 0; i < len(a); i++ {
		x, y := a[i], b[i]
		if 'A' <= x && x <= 'Z' {
			x += 'a' - 'A'
		}
		if 'A' <= y && y <= 'Z' {
			y += 'a' - 'A'
		}
		if x != y {
			return false
		}
	}
	return true
}
