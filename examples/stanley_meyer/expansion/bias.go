// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"math/cmplx"
	"path/filepath"
	"sort"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/device"
	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
	"github.com/fdamador/kronspice/output"
)

// E2c. The varactor at its strongest bias, pumped at 2f (user,
// 2026-11-29: "The varactor at the nonlinear bias gave anything
// favorable?").
//
// E2b compared each varactor's swing with the threshold 2/Q from formulas.
// Here the Al-oxide cell is biased, pumped and measured in kronspice:
//
//  1. Bias sweep. C(V) and dC/dV of the oxide film (al_cell_pump's law,
//     q = C0·(v + κ·v·|v|/(2·V_form)), κ = 2 %) and of the bare cell's
//     Gouy–Chapman–Stern double layer, with the loss each bias brings (the
//     film's leakage; the Faradaic conductance, exponential past 1.229 V).
//  2. Degenerate parametric amplifier. A DC bias plus a pump at 2f0 drive
//     the cell through Meyer's chokes L1 + L2; a small signal at f0 is
//     added at eight phases. The tank current at f0 with the pump on,
//     over that with it off, is the gain. Theory for a series tank with
//     C(t) = C̄(1 + m·cos 2ω0t): at the best phase G = 1/(1 − mQ/2), at the
//     worst 1/(1 + mQ/2); mQ/2 = 1 is the threshold m = 2/Q, past which
//     the tank grows on its own at σ = ω0·(m/4 − 1/(2Q)) (Mathieu; Kouřil &
//     Vrba §10.2).
//  3. Books. The full ledger of every run, and the varactor's power at
//     f0, 2f0, 3f0, 4f0: lossless, so it sums to zero (Manley–Rowe for the
//     degenerate case, K&V §4.4): what it gives at f0 it takes at 2f0.
//  4. Simulator checks: the same runs at half the time step, with
//     backward Euler, and with the charge curve sampled 10× finer; and a
//     control tank whose Q is raised by low-loss chokes, which must show
//     the gains and the growth rate the formulas give. If the control
//     agrees, the null in Meyer's tank is the physics, not the engine.

// OxideCurve is the Al oxide film's charge curve q(v) [V, C pairs] for a
// film of small-signal capacitance c0 formed at vform: al_cell_pump's
// q = c0·(v + κ·v·|v|/(2·vform)), so C(v) = c0·(1 + κ·|v|/vform). n points
// per side, out to 1.2·vform (past vform the film sparks; runs stay below).
func OxideCurve(c0, vform, kappa float64, n int) []float64 {
	var out []float64
	vmax := 1.2 * vform
	for j := -n; j <= n; j++ {
		v := vmax * float64(j) / float64(n)
		out = append(out, v, c0*(v+kappa*v*math.Abs(v)/(2*vform)))
	}
	return out
}

// BiasPoint is one bias of the sweep.
type BiasPoint struct {
	V        float64 // bias across the varactor [V]
	C, DCdV  float64 // differential capacitance [F] and its slope [F/V]
	Rel      float64 // (1/C)·dC/dV [1/V]
	Loss     float64 // parallel conductance at that bias [S]
	F0, Qloc float64 // tank resonance with Meyer's chokes and its Q at that bias
}

// slope is the PWL curve's dq/dv at v.
func slope(cur []float64, v float64) float64 {
	for i := 2; i < len(cur); i += 2 {
		if cur[i] >= v {
			return (cur[i+1] - cur[i-1]) / (cur[i] - cur[i-2])
		}
	}
	return math.NaN()
}

// tankQ is the series tank's Q with series resistance rs and a parallel
// conductance gp across capacitance c at f0: 1/Q = ω0·rs·c + gp/(ω0·c).
func tankQ(l, c, rs, gp float64) (f0, q float64) {
	w := 1 / math.Sqrt(l*c)
	return w / (2 * math.Pi), 1 / (w*rs*c + gp/(w*c))
}

// oxideCell is the Al-oxide Meyer cell of E2a formed at vform in water w.
func oxideCell(vform float64, w common.Water) (common.Cell, common.FuelCell) {
	coat := common.AnodicOxide(vform)
	cell := common.Cell{Geom: common.MeyerExampleI(), Water: w, Iface: common.StainlessDefault(), Coat: &coat}
	return cell, common.MeyerFig1(cell)
}

// OxideBiasSweep sweeps the bias across the film (0 to vform).
func OxideBiasSweep(vform, kappa float64, w common.Water) []BiasPoint {
	cell, fc := oxideCell(vform, w)
	c0 := cell.CoatC()
	rs := cell.WaterR() + fc.R1 + fc.R2 + 1
	var out []BiasPoint
	for _, x := range []float64{0, 0.1, 0.25, 0.5, 0.75, 0.9, 1} {
		// C(v) = c0·(1 + κ·v/vform) on v ≥ 0: the slope is the same at
		// every bias; the film's relative slope is largest at 0.
		v := x * vform
		c := c0 * (1 + kappa*v/vform)
		d := c0 * kappa / vform
		p := BiasPoint{V: v, C: c, DCdV: d, Rel: d / c, Loss: 1 / cell.CoatR()}
		p.F0, p.Qloc = tankQ(fc.L1+fc.L2, c, rs, p.Loss)
		out = append(out, p)
	}
	return out
}

// DoubleLayerBiasSweep sweeps the bias across a bare cell's two double
// layers (GCS) from 0 to 1.4 V; past 1.229 V the Faradaic path conducts
// G = dI/dη, which enters the tank's Q.
func DoubleLayerBiasSweep(w common.Water) []BiasPoint {
	cell := common.Cell{Geom: common.MeyerExampleI(), Water: w, Iface: common.StainlessDefault(), Varactor: true}
	fc := common.MeyerFig1(cell)
	cur := cell.DoubleLayerCurve()
	rs := cell.WaterR() + fc.R1 + fc.R2 + 1
	var out []BiasPoint
	for _, v := range []float64{0, 0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.0, 1.229, 1.3, 1.4} {
		const h = 0.02
		c := (curveQ(cur, v+h) - curveQ(cur, v-h)) / (2 * h)
		d := (curveQ(cur, v+h) - 2*curveQ(cur, v) + curveQ(cur, v-h)) / (h * h)
		eta := v - common.ReversibleVoltage()
		gf := (cell.FaradaicCurrent(eta+1e-4) - cell.FaradaicCurrent(eta-1e-4)) / 2e-4
		p := BiasPoint{V: v, C: c, DCdV: d, Rel: d / c, Loss: gf}
		p.F0, p.Qloc = tankQ(fc.L1+fc.L2, c, rs, gf)
		out = append(out, p)
	}
	return out
}

// PumpSetup is one parametric run.
type PumpSetup struct {
	Name         string
	Water        common.Water
	Vform, Kappa float64
	// Rchoke overrides each choke's resistance and the source resistance
	// (the control tank); 0 keeps Meyer's chokes (0.67 Ω each) and 1 Ω.
	Rchoke float64
	// Qtarget, when set, picks Rchoke so the tank's Q at the bias is
	// Qtarget (control tanks).
	Qtarget float64
	// Ramp is the pump's switch-on time in f0 periods (default 20).
	Ramp int
	// Phases are the signal phases tried [deg]; nil: 0, 22.5, … 157.5.
	Phases   []float64
	PerCycle int // time steps per f0 period
	Method   device.Method
	CurveN   int // charge-curve points per side
	// PWL runs the film on straight segments between the curve points (the
	// first E2c runs); the default is the smooth law (monotone cubic
	// Hermite, circuit.Element.Smooth), whose capacitance is continuous.
	PWL    bool
	Cycles int // f0 periods run
	// Vsig is the signal amplitude at f0, as a fraction of vform.
	Vsig float64
	// Swing is the pump's peak swing across the film, as a fraction of
	// vform (bias vform/2: the film runs 0 … vform at Swing 0.5).
	Swing float64
}

// PumpResult is what one setup gives.
type PumpResult struct {
	F0, Q            float64 // kronspice AC at the bias (peak of the tank current, −3 dB width)
	M                float64 // κ·Va/(V_form + κ·Vb): the film's swing at the measured Va
	Va               float64 // film voltage amplitude at 2f0 [V]
	Vpump            float64 // pump source amplitude [V]
	X                float64 // m·Q/2 (1 = threshold)
	GainMax, GainMin float64 // |I(f0)| pumped / unpumped, best and worst phase
	TheoryMax        float64 // 1/(1 − X)
	TheoryMin        float64 // 1/(1 + X)
	PhaseMax         float64 // signal phase of the best gain [deg]
	Growth           float64 // ln|I(f0)| slope per f0 period with the pump alone, switched on abruptly (only above threshold, X ≥ 1)
	GrowthTheory     float64 // Mathieu: 2π·(m/4 − 1/(2Q)) per period (negative below threshold)
	Grown            float64 // |I(f0)| at the end of the growth run [A]
	SignalF0, PumpF0 float64 // |I(f0)| of the signal alone and of the pump alone (noise floor) [A]
	// Books of the best-phase run [J over the run].
	EIn, EHeat, EStoredGain, Mismatch float64
	PumpW, SignalW, HeatW             float64 // mean powers over the last 10 periods [W]
	VarW                              [4]float64
	VarSum                            float64 // Σ VarW, should be ≈ 0
	VarVA                             float64 // the film's reactive power at 2f0 (scale for VarSum)
	StepsPerPeriod                    int     // accepted time steps per f0 period in the pump-alone run
	VarMean                           float64 // the film's mean power over [t0, t1] from its ledger row, less its stored-energy change (0 for a lossless law)
}

// lockIn is the complex amplitude of x at frequency f over [t0, t1]:
// (2/T)·∫x·e^(−iωt)dt, integrated exactly for x linear between the
// solver's time points. (A trapezoid rule on x·e^(−iωt) leaks a strong
// pump at 2f into the f bin by O((ωh)²): with the 3.7 kV pump of the
// distilled cell that error alone was ±5 % of a 0.14 V signal.)
func lockIn(t, x []float64, f, t0, t1 float64) complex128 {
	var s complex128
	w := 2 * math.Pi * f
	for i := 1; i < len(t); i++ {
		if t[i] <= t0 || t[i-1] >= t1 {
			continue
		}
		a, b := math.Max(t[i-1], t0), math.Min(t[i], t1)
		beta := (x[i] - x[i-1]) / (t[i] - t[i-1])
		ga := x[i-1] + beta*(a-t[i-1])
		gb := x[i-1] + beta*(b-t[i-1])
		if w == 0 {
			s += complex((b-a)*(ga+gb)/2, 0)
			continue
		}
		ea, eb := cmplx.Exp(complex(0, -w*a)), cmplx.Exp(complex(0, -w*b))
		// ∫ g·e^(−iωt) dt = [i·g·e/ω + β·e/ω²]_a^b
		s += complex(0, 1/w)*(complex(gb, 0)*eb-complex(ga, 0)*ea) + complex(beta/(w*w), 0)*(eb-ea)
	}
	return s * complex(2/(t1-t0), 0)
}

// curveQ is the PWL charge curve's q at v.
func curveQ(cur []float64, v float64) float64 {
	n := len(cur) / 2
	if v <= cur[0] {
		return cur[1] + (v-cur[0])*(cur[3]-cur[1])/(cur[2]-cur[0])
	}
	for i := 1; i < n; i++ {
		if cur[2*i] >= v {
			return cur[2*i-1] + (v-cur[2*i-2])*(cur[2*i+1]-cur[2*i-1])/(cur[2*i]-cur[2*i-2])
		}
	}
	k := 2 * (n - 1)
	return cur[k+1] + (v-cur[k])*(cur[k+1]-cur[k-1])/(cur[k]-cur[k-2])
}

// pumpCircuit is the series tank: VB (bias + pump) and VS (signal) in
// series, source resistance, L1, the film (COX ∥ ROX), the water (CW ∥ RW),
// L2 to ground.
// The pump is switched on over ramp seconds (raised cosine) by VR, a PWL
// source in series that cancels VB's sine while the ramp lasts and is 0
// after it: an abrupt pump would ring the tank at f0 and seed it far above
// the signal. VR's corners (breakpoints) all lie in the ramp, before any
// measurement window. ramp 0: no VR.
func pumpCircuit(s PumpSetup, f0, vpump, vsig, phase float64, acSig bool, ramp float64) (*circuit.Circuit, error) {
	cell, fc := oxideCell(s.Vform, s.Water)
	r1, r2, rsrc := fc.R1, fc.R2, 1.0
	if s.Rchoke > 0 {
		r1, r2, rsrc = s.Rchoke, s.Rchoke, s.Rchoke
	}
	vb := s.Vform / 2
	b := circuit.NewBuilder("expansion E2c: Al-oxide Meyer cell pumped at 2f0 through Meyer's chokes")
	b.Add(circuit.Element{Name: "VB", Kind: circuit.VoltageSource, Value: vb, HasDC: true,
		Wave: circuit.Waveform{Kind: circuit.WaveSin, Args: []float64{vb, vpump, 2 * f0, 0, 0, 0}}}, "b", "0")
	e := circuit.Element{Name: "VS", Kind: circuit.VoltageSource, HasDC: true,
		Wave: circuit.Waveform{Kind: circuit.WaveSin, Args: []float64{0, vsig, f0, 0, 0, phase}}}
	if acSig {
		e.ACMag = 1
	}
	b.Add(e, "s", "b")
	top := "s"
	if ramp > 0 && vpump != 0 {
		var a []float64
		n := int(math.Ceil(ramp * 2 * f0 * 40))
		for j := 0; j <= n; j++ {
			t := ramp * float64(j) / float64(n)
			env := 0.5 * (1 - math.Cos(math.Pi*t/ramp))
			a = append(a, t, -vpump*(1-env)*math.Sin(2*math.Pi*2*f0*t))
		}
		b.Add(circuit.Element{Name: "VR", Kind: circuit.VoltageSource, HasDC: true,
			Wave: circuit.Waveform{Kind: circuit.WavePWL, Args: a}}, "r", "s")
		top = "r"
	}
	b.Resistor("RSRC", top, "p", rsrc)
	b.Resistor("R1", "p", "p1", r1)
	b.Inductor("L1", "p1", "a", fc.L1)
	if s.PWL {
		b.NonlinearCapacitor("COX", "a", "m", OxideCurve(cell.CoatC(), s.Vform, s.Kappa, s.CurveN), circuit.Waveform{})
	} else {
		b.SmoothCapacitor("COX", "a", "m", OxideCurve(cell.CoatC(), s.Vform, s.Kappa, s.CurveN), circuit.Waveform{})
	}
	b.Resistor("ROX", "a", "m", cell.CoatR())
	b.Capacitor("CW", "m", "k", cell.WaterC())
	b.Resistor("RW", "m", "k", cell.WaterR())
	b.Inductor("L2", "k", "k1", fc.L2)
	b.Resistor("R2", "k1", "0", r2)
	return b.Build()
}

// PumpTest runs one setup: the AC tank at the bias, then the pumped and
// unpumped transients.
func PumpTest(s PumpSetup) (PumpResult, error) {
	var r PumpResult
	if s.PerCycle == 0 {
		s.PerCycle = 200
	}
	if s.Method == 0 {
		s.Method = device.Trapezoidal
	}
	if s.CurveN == 0 {
		// Smooth law: 200 points per side. Straight segments: 2000. Every
		// joint of a PWL charge curve the film crosses costs the step
		// control short steps (200 points take ~1,700 steps per period,
		// 2000 ~8,600), and a coarse PWL curve adds numerical loss and
		// noise at f0; the smooth law has no joints to land on.
		s.CurveN = 200
		if s.PWL {
			s.CurveN = 2000
		}
	}
	if s.Cycles == 0 {
		s.Cycles = 80
	}
	if s.Ramp == 0 {
		s.Ramp = 20
	}
	// AC: the tank linearized at the bias (the film at C(V_form/2)).
	cell, fc := oxideCell(s.Vform, s.Water)
	cvb := cell.CoatC() * (1 + s.Kappa/2)
	fg := 1 / (2 * math.Pi * math.Sqrt((fc.L1+fc.L2)*cvb))
	if s.Qtarget > 0 {
		xc := 1 / (2 * math.Pi * fg * cvb)
		s.Rchoke = (xc/s.Qtarget - cell.WaterR()) / 3
		if s.Rchoke <= 0 {
			return r, fmt.Errorf("Q %g needs less than the water's %g Ω", s.Qtarget, cell.WaterR())
		}
	}
	ckt, err := pumpCircuit(s, fg, 0, 0, 0, true, 0)
	if err != nil {
		return r, err
	}
	ac, err := analysis.AC(ckt, analysis.ACSpec{Variation: "dec", Points: 4000, FStart: fg / 20, FStop: fg * 20}, analysis.Options{})
	if err != nil {
		return r, err
	}
	il, _ := ac.ElementCurrent("L1")
	k := 0
	for i := range il {
		if cmplx.Abs(il[i]) > cmplx.Abs(il[k]) {
			k = i
		}
	}
	r.F0 = ac.Freq[k]
	top := cmplx.Abs(il[k]) / math.Sqrt2
	i1, i2 := k, k
	for i1 > 0 && cmplx.Abs(il[i1]) > top {
		i1--
	}
	for i2 < len(il)-1 && cmplx.Abs(il[i2]) > top {
		i2++
	}
	if i1 > 0 && i2 < len(il)-1 {
		// Refine on a linear grid 50 points per half-width.
		lo, hi := ac.Freq[i1-1], ac.Freq[i2+1]
		acf, err := analysis.AC(ckt, analysis.ACSpec{Variation: "lin", Points: int(50 * 2 * (hi - lo) / (ac.Freq[i2] - ac.Freq[i1])), FStart: lo, FStop: hi}, analysis.Options{})
		if err != nil {
			return r, err
		}
		il, _ = acf.ElementCurrent("L1")
		k = 0
		for i := range il {
			if cmplx.Abs(il[i]) > cmplx.Abs(il[k]) {
				k = i
			}
		}
		top = cmplx.Abs(il[k]) / math.Sqrt2
		cross := func(i, j int) float64 { // linear interpolation of the −3 dB crossing
			a, b := cmplx.Abs(il[i]), cmplx.Abs(il[j])
			return acf.Freq[i] + (top-a)*(acf.Freq[j]-acf.Freq[i])/(b-a)
		}
		j1, j2 := k, k
		for j1 > 0 && cmplx.Abs(il[j1]) > top {
			j1--
		}
		for j2 < len(il)-1 && cmplx.Abs(il[j2]) > top {
			j2++
		}
		r.F0 = acf.Freq[k]
		r.Q = r.F0 / (cross(j2-1, j2) - cross(j1, j1+1))
	} else {
		// No resonance peak (distilled water: the water's resistance in
		// series makes the tank overdamped): pump at the film's own
		// 2f0 and take Q from the series resistance.
		r.F0 = fg
		_, r.Q = tankQ(fc.L1+fc.L2, cvb, cell.WaterR()+fc.R1+fc.R2+1, 1/cell.CoatR())
	}
	// Film voltage per volt of source at 2f0 (AC at that frequency).
	ac2, err := analysis.AC(ckt, analysis.ACSpec{Variation: "lin", Points: 1, FStart: 2 * r.F0, FStop: 2 * r.F0}, analysis.Options{})
	if err != nil {
		return r, err
	}
	va2, _ := ac2.NodeVoltage("a")
	vm2, _ := ac2.NodeVoltage("m")
	h2 := cmplx.Abs(va2[0] - vm2[0])
	r.Vpump = s.Swing * s.Vform / h2
	vsig := s.Vsig * s.Vform

	per := 1 / r.F0
	run := func(vp, vs, ph float64, cycles int, ramp bool) (*output.Waveforms, error) {
		rt := float64(s.Ramp) * per
		if !ramp {
			rt = 0
		}
		c, err := pumpCircuit(s, r.F0, vp, vs, ph, false, rt)
		if err != nil {
			return nil, err
		}
		dt := per / float64(s.PerCycle)
		return analysis.Tran(c, analysis.TranSpec{Step: dt, Stop: float64(cycles) * per, MaxStep: dt},
			analysis.TranOptions{Method: s.Method, MaxSteps: 50_000_000})
	}
	t1 := float64(s.Cycles) * per
	t0 := t1 - 10*per
	// The pump alone: the film's swing, m and X, and the pump's own f0
	// content (PumpF0: zero in exact arithmetic; what the step grid leaks,
	// the noise floor of the gain).
	po, err := run(r.Vpump, 0, 0, s.Cycles, true)
	if err != nil {
		return r, fmt.Errorf("pump alone: %w", err)
	}
	filmV := func(wf *output.Waveforms) []float64 {
		va, _ := wf.NodeVoltage("a")
		vm, _ := wf.NodeVoltage("m")
		vf := make([]float64, len(va))
		for i := range va {
			vf[i] = va[i] - vm[i]
		}
		return vf
	}
	r.Va = cmplx.Abs(lockIn(po.Time, filmV(po), 2*r.F0, t0, t1))
	vb := s.Vform / 2
	r.M = s.Kappa * r.Va / (s.Vform + s.Kappa*vb)
	r.X = r.M * r.Q / 2
	r.TheoryMax, r.TheoryMin = 1/(1-r.X), 1/(1+r.X)
	amp := func(wf *output.Waveforms) float64 {
		i, _ := wf.ElementCurrent("L1")
		return cmplx.Abs(lockIn(wf.Time, i, r.F0, t0, t1))
	}
	best := po
	r.PumpF0 = amp(po)
	r.StepsPerPeriod = po.Stats.Accepted / s.Cycles
	if r.X < 1 {
		off, err := run(0, vsig, 0, s.Cycles, true)
		if err != nil {
			return r, fmt.Errorf("unpumped: %w", err)
		}
		a0 := amp(off)
		r.GainMin = math.Inf(1)
		r.SignalF0 = a0
		phases := s.Phases
		if phases == nil {
			for j := 0; j < 8; j++ {
				phases = append(phases, 22.5*float64(j))
			}
		}
		for _, ph := range phases {
			wf, err := run(r.Vpump, vsig, ph, s.Cycles, true)
			if err != nil {
				return r, fmt.Errorf("pumped, phase %g: %w", ph, err)
			}
			g := amp(wf) / a0
			if g > r.GainMax {
				r.GainMax, r.PhaseMax, best = g, ph, wf
			}
			r.GainMin = math.Min(r.GainMin, g)
		}
	} else {
		// Above threshold there is no steady gain: the tank grows on its
		// own. Switch the pump on abruptly (its transient is the seed) and
		// fit ln|I(f0)| over the second half of the run against Mathieu's
		// σ·T = 2π·(m/4 − 1/(2Q)) per period.
		r.TheoryMax, r.GainMax, r.GainMin = math.Inf(1), math.NaN(), math.NaN()
		wg, err := run(r.Vpump, 0, 0, s.Cycles, false)
		if err != nil {
			return r, fmt.Errorf("growth run: %w", err)
		}
		i, _ := wg.ElementCurrent("L1")
		n1, n2 := s.Cycles/2, s.Cycles-2
		a1 := cmplx.Abs(lockIn(wg.Time, i, r.F0, float64(n1)*per, float64(n1+2)*per))
		a2 := cmplx.Abs(lockIn(wg.Time, i, r.F0, float64(n2)*per, float64(n2+2)*per))
		r.Growth = math.Log(a2/a1) / float64(n2-n1)
		r.GrowthTheory = 2 * math.Pi * (r.M/4 - 1/(2*r.Q))
		r.Grown = a2
		best = wg
	}
	vf := filmV(best)

	// Books of the best run.
	l := best.Ledger
	r.EIn, r.EHeat = l.EnergyIn, l.EnergyDissipated
	r.EStoredGain = l.StoredEnd - l.StoredStart
	r.Mismatch = math.Abs(l.IntegrationMismatch) / math.Max(l.EnergyIn, 1e-300)
	mean := func(name string) float64 {
		for e, n := range best.ElementNames {
			if n == name {
				var en, sp float64
				t := best.Time
				for i := 1; i < len(t); i++ {
					if t[i] > t0 {
						h := t[i] - t[i-1]
						en += h * 0.5 * (best.P[e][i] + best.P[e][i-1])
						sp += h
					}
				}
				return en / sp
			}
		}
		return math.NaN()
	}
	r.PumpW, r.SignalW = -mean("VB"), -mean("VS")
	for _, n := range []string{"RSRC", "R1", "R2", "ROX", "RW"} {
		r.HeatW += mean(n)
	}
	// The varactor's power at each harmonic from its charge q(v(t)) (the
	// curve, not the solver's companion current): P_h = ½·Re(V_h·(jhω0·Q_h)*).
	cur := OxideCurve(cell.CoatC(), s.Vform, s.Kappa, s.CurveN)
	law := func(v float64) float64 { return curveQ(cur, v) }
	if !s.PWL {
		xs, ys := make([]float64, len(cur)/2), make([]float64, len(cur)/2)
		for i := range xs {
			xs[i], ys[i] = cur[2*i], cur[2*i+1]
		}
		ds := circuit.HermiteSlopes(xs, ys)
		law = func(v float64) float64 { y, _ := circuit.HermiteAt(xs, ys, ds, v); return y }
	}
	qf := make([]float64, len(vf))
	for i := range vf {
		qf[i] = law(vf[i])
	}
	for h := 1; h <= 4; h++ {
		v := lockIn(best.Time, vf, float64(h)*r.F0, t0, t1)
		q := lockIn(best.Time, qf, float64(h)*r.F0, t0, t1)
		r.VarW[h-1] = 0.5 * real(v*cmplx.Conj(complex(0, 2*math.Pi*float64(h)*r.F0)*q))
		r.VarSum += r.VarW[h-1]
	}
	vq := lockIn(best.Time, vf, 2*r.F0, t0, t1)
	r.VarVA = 0.5 * cmplx.Abs(vq) * cmplx.Abs(vq) * 2 * math.Pi * 2 * r.F0 * cvb
	r.VarMean = filmMean(best, vf, t0, t1, cell.CoatC(), s.Vform, s.Kappa)
	return r, nil
}

// filmMean is the film's net mean power over exactly [t0, t1]: ∫ v·i dt
// from its ledger row (trapezoidal, the partial steps at the ends cut by
// linear interpolation) less the change of its stored energy
// W = c0·(v²/2 + κ|v|³/(3·vform)) = ∫ v dq. A lossless capacitor gives 0;
// anything else is the integrator's. (The first E2c runs averaged the row
// from the first step past t0 with no energy term, so a window edge that
// was off by part of a step showed up as up to ~0.15 W of the 300 VA.)
func filmMean(wf *output.Waveforms, vf []float64, t0, t1, c0, vform, kappa float64) float64 {
	e := -1
	for k, n := range wf.ElementNames {
		if n == "COX" {
			e = k
		}
	}
	if e < 0 {
		return math.NaN()
	}
	t, p := wf.Time, wf.P[e]
	at := func(y []float64, x float64) float64 {
		k := sort.SearchFloat64s(t, x)
		switch {
		case k <= 0:
			return y[0]
		case k >= len(t):
			return y[len(t)-1]
		}
		return y[k-1] + (y[k]-y[k-1])*(x-t[k-1])/(t[k]-t[k-1])
	}
	en := 0.0
	for i := 1; i < len(t); i++ {
		a, b := math.Max(t[i-1], t0), math.Min(t[i], t1)
		if b > a {
			en += (b - a) * 0.5 * (at(p, a) + at(p, b))
		}
	}
	w := func(v float64) float64 { return c0 * (v*v/2 + kappa*math.Abs(v*v*v)/(3*vform)) }
	return (en - (w(at(vf, t1)) - w(at(vf, t0)))) / (t1 - t0)
}

// fcL is Meyer's L1 + L2.
func fcL() float64 {
	fc := common.MeyerFig1(common.Cell{})
	return fc.L1 + fc.L2
}

// reportPumping prints E2c and writes bias_sweep.csv and pumping.csv.
func reportPumping(dir string, quick bool) error {
	const vform, kappa = 140.0, 0.02
	fmt.Println("\nE2c. The varactor at its strongest bias, pumped at 2f0 through Meyer's chokes (kronspice transients, full ledger)")
	fmt.Println("  Bias sweep: C(V), dC/dV and the loss each bias brings; Q is the series tank's with L1 + L2 at that bias")
	csv := [][]string{{"varactor", "water", "bias_V", "C_F", "dCdV_F_per_V", "rel_per_V", "parallel_G_S", "f0_Hz", "Q"}}
	for _, w := range []common.Water{KOH30, common.Distilled} {
		pts := OxideBiasSweep(vform, kappa, w)
		for _, p := range pts {
			csv = append(csv, []string{"Al oxide 140 V", w.Name, g(p.V), g(p.C), g(p.DCdV), g(p.Rel), g(p.Loss), g(p.F0), g(p.Qloc)})
		}
		lo, hi := pts[0], pts[len(pts)-1]
		fmt.Printf("  Al oxide (V_form 140 V, κ 2 %%), %-20s C %.4g → %.4g µF over 0 … 140 V; dC/dV %.3g F/V at every bias (relative %.3g → %.3g per V), Q %.3g\n",
			w.Name+":", lo.C*1e6, hi.C*1e6, lo.DCdV, lo.Rel, hi.Rel, lo.Qloc)
	}
	for _, w := range []common.Water{KOH30, common.Tap, common.Distilled} {
		pts := DoubleLayerBiasSweep(w)
		k := 0
		for i, p := range pts {
			csv = append(csv, []string{"GCS double layer (bare)", w.Name, g(p.V), g(p.C), g(p.DCdV), g(p.Rel), g(p.Loss), g(p.F0), g(p.Qloc)})
			if p.Rel > pts[k].Rel {
				k = i
			}
		}
		var c0, c1 float64
		for _, p := range pts {
			if p.V == 0 {
				c0 = p.C
			}
			if p.V == common.ReversibleVoltage() || math.Abs(p.V-1.229) < 1e-9 {
				c1 = p.C
			}
		}
		m := (c1 - c0) / (c1 + c0)
		fmt.Printf("  GCS double layer, %-22s steepest (1/C)dC/dV %.3g per V at %.2f V; widest swing 0 … 1.229 V gives m %.3g against 2/Q = %.3g (Q %.3g)\n",
			w.Name+":", pts[k].Rel, pts[k].V, m, 2/pts[k].Qloc, pts[k].Qloc)
	}
	fmt.Println("  The oxide's slope is the same at every bias (C linear in V): its largest swing is the whole film, 0 … V_form, about a")
	fmt.Println("  bias of V_form/2, m = κ/(2 + κ) ≈ 0.0099. The double layer is a strong varactor (m up to 0.93 in distilled water) but")
	fmt.Println("  the water's resistance in series with its ~0.4 mF leaves Q ≤ 0.28: an overdamped tank has no resonance to pump.")
	if err := writeCSV(filepath.Join(dir, "bias_sweep.csv"), csv); err != nil {
		return err
	}

	fmt.Println("  Pumping: bias V_form/2 = 70 V, pump at 2f0 swinging the film ±56 V (0.4 V_form), signal at f0 at 8 phases;")
	fmt.Println("  gain = |I(f0)| pumped / unpumped; theory G = 1/(1 ∓ mQ/2) at the best and worst phase (threshold mQ/2 = 1)")
	type job struct {
		what string
		s    PumpSetup
	}
	jobs := []job{
		{"Meyer's chokes, KOH", PumpSetup{Water: KOH30, Vform: vform, Kappa: kappa, Vsig: 1e-2, Swing: 0.4}},
		{"Meyer's chokes, distilled", PumpSetup{Water: common.Distilled, Vform: vform, Kappa: kappa, Vsig: 0.1, Swing: 0.05}},
		{"control: low-loss chokes, Q 100, KOH", PumpSetup{Water: KOH30, Vform: vform, Kappa: kappa, Qtarget: 100, Vsig: 3e-4, Swing: 0.4, Cycles: 250}},
		{"control: low-loss chokes, Q 400, KOH (above threshold)", PumpSetup{Water: KOH30, Vform: vform, Kappa: kappa, Qtarget: 400, Swing: 0.4, Cycles: 300}},
	}
	if quick {
		jobs = jobs[:2]
	}
	csv = [][]string{{"case", "f0_Hz", "Q", "film_swing_V", "m", "mQ_over_2", "gain_best", "gain_worst", "theory_best", "theory_worst",
		"growth_per_period", "growth_theory", "noise_floor_rel", "pump_W", "signal_W", "heat_W", "varactor_W_f0", "varactor_W_2f0", "varactor_W_sum", "film_VA", "ledger_mismatch"}}
	var koh PumpResult
	for _, j := range jobs {
		r, err := PumpTest(j.s)
		if err != nil {
			return fmt.Errorf("%s: %w", j.what, err)
		}
		if j.what == jobs[0].what {
			koh = r
		}
		noise := 0.0
		if r.SignalF0 > 0 {
			noise = r.PumpF0 / r.SignalF0
		}
		fmt.Printf("  %s\n", j.what)
		fmt.Printf("    f0 %.5g Hz, Q %.4g, film swing %.3g V at 2f0 (pump %.4g V), m %.4g, mQ/2 = %.4g\n", r.F0, r.Q, r.Va, r.Vpump, r.M, r.X)
		if r.X < 1 {
			fmt.Printf("    gain best %.4f (theory %.4f), worst %.4f (theory %.4f); noise floor %.2g of the signal\n", r.GainMax, r.TheoryMax, r.GainMin, r.TheoryMin, noise)
		} else {
			fmt.Printf("    above threshold: grows by %.4g per period (Mathieu %.4g), to %.3g A at f0 by the end of the run\n", r.Growth, r.GrowthTheory, r.Grown)
		}
		fmt.Printf("    books: pump %.4g W in, signal %.3g W, heat %.4g W; the varactor gives %.3g W at f0 and takes %.3g W at 2f0 (sum %.2g, of %.3g VA); ledger %.2g\n",
			r.PumpW, r.SignalW, r.HeatW, -r.VarW[0], r.VarW[1], r.VarSum, r.VarVA, r.Mismatch)
		csv = append(csv, []string{j.what, g(r.F0), g(r.Q), g(r.Va), g(r.M), g(r.X), g(r.GainMax), g(r.GainMin), g(r.TheoryMax), g(r.TheoryMin),
			g(r.Growth), g(r.GrowthTheory), g(noise), g(r.PumpW), g(r.SignalW), g(r.HeatW), g(r.VarW[0]), g(r.VarW[1]), g(r.VarSum), g(r.VarVA), g(r.Mismatch)})
	}
	fmt.Printf("  Meyer's tank needs m > 2/Q = %.3g; the film gives %.4g, so κ would have to be %.3g (a %.0f %% change of film capacitance).\n",
		2/koh.Q, koh.M, 2*(2/koh.Q)/(1-2/koh.Q), 100*2*(2/koh.Q)/(1-2/koh.Q))
	xc := 2 * math.Pi * koh.F0 * (fcL())
	fmt.Printf("  Low-loss chokes reach the threshold with the same film: Q > %.0f needs the tank's whole series resistance under %.3g Ω\n", 2/koh.M, xc*koh.M/2)
	fmt.Println("  (Meyer's chokes and 1 Ω source: 2.3 Ω). Above it the tank oscillates at f0 on its own, every joule from the pump at 2f0.")
	if err := writeCSV(filepath.Join(dir, "pumping.csv"), csv); err != nil {
		return err
	}
	if quick {
		return nil
	}

	fmt.Println("  Simulator checks on Meyer's KOH tank (best and worst phase only):")
	base := jobs[0].s
	base.Phases = []float64{koh.PhaseMax, koh.PhaseMax + 90}
	csv = [][]string{{"check", "gain_best", "gain_worst", "film_mean_W", "film_VA", "ledger_mismatch", "steps_per_period"}}
	for _, c := range []struct {
		what string
		mod  func(*PumpSetup)
	}{
		{"as run (smooth law, 200 points, trapezoidal, 200 steps/period cap)", func(*PumpSetup) {}},
		{"smooth law, half the step (400 per period cap)", func(s *PumpSetup) { s.PerCycle = 400 }},
		{"smooth law, 2000 points", func(s *PumpSetup) { s.CurveN = 2000 }},
		{"smooth law, 40 points", func(s *PumpSetup) { s.CurveN = 40 }},
		{"smooth law, backward Euler", func(s *PumpSetup) { s.Method = device.BackwardEuler }},
		{"straight segments, 2000 points (first E2c runs)", func(s *PumpSetup) { s.PWL = true }},
		{"straight segments, 200 points", func(s *PumpSetup) { s.PWL, s.CurveN = true, 200 }},
	} {
		s := base
		c.mod(&s)
		r, err := PumpTest(s)
		if err != nil {
			return fmt.Errorf("check %s: %w", c.what, err)
		}
		fmt.Printf("    %-60s gain %.4f / %.4f, film mean power %.3g W of %.3g VA, ledger %.2g, %d steps per period\n",
			c.what, r.GainMax, r.GainMin, r.VarMean, r.VarVA, r.Mismatch, r.StepsPerPeriod)
		csv = append(csv, []string{c.what, g(r.GainMax), g(r.GainMin), g(r.VarMean), g(r.VarVA), g(r.Mismatch), fmt.Sprint(r.StepsPerPeriod)})
	}
	return writeCSV(filepath.Join(dir, "pumping_checks.csv"), csv)
}
