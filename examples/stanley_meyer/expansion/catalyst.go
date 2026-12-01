// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"errors"
	"fmt"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

// E1. A circuit as a catalyst (user, 2026-11-29: "we need to find
// electrical engineering circuits equivalent to a catalyst that will let
// us produce similar results with less energy").
//
// What a chemical catalyst does in electrolysis: it raises the exchange
// current density j0 of the hydrogen and oxygen reactions, so less
// overpotential η drives the same current (Butler–Volmer; Bard &
// Faulkner, Electrochemical Methods, 2nd ed., §3.4). It does not touch
// the thermodynamic floor ΔG/2F = 1.229 V per electron pair, and below
// ΔH/2F = 1.481 V the cell must take heat from its surroundings. The cell
// voltage per electron splits as
//
//	V/e = 1.229 + η_HER(j) + η_OER(j) + j·A·R_water (+ circuit losses)
//
// A circuit can act on the last terms (and on the losses its own
// waveform causes), never on the first. This file computes each term for
// declared electrode materials, then runs circuit candidates on the
// Meyer cell in kronspice at the same gas rate and reports how close each
// comes to 1.229 V and 1.481 V.

// Electrode is a declared electrode pair: overpotential at the benchmark
// 10 mA/cm² and the Tafel slope for each reaction (alkaline water).
type Electrode struct {
	Name        string
	HER10, HERb float64 // η at 100 A/m² [V], Tafel slope [V/decade]
	OER10, OERb float64
	Note        string
}

// Electrodes are the materials compared. Values are declared, inside the
// benchmark ranges of C. C. L. McCrory et al., J. Am. Chem. Soc. 135,
// 16977 (2013) (OER at 10 mA/cm², 1 M NaOH) and 137, 4347 (2015) (HER);
// stainless steel is set to give the 1.9–2 V onset of the Meyer runs.
// Each is a choice to be replaced by a measurement of the actual plates.
var Electrodes = []Electrode{
	{"stainless 304 (Meyer)", 0.45, 0.120, 0.50, 0.070, "declared, bare steel in water"},
	{"nickel", 0.30, 0.120, 0.40, 0.060, "declared, McCrory ranges"},
	{"NiMo / NiFe-LDH (non-precious catalysts)", 0.07, 0.060, 0.30, 0.040, "declared, McCrory ranges"},
	{"Pt / IrO2 (precious catalysts)", 0.04, 0.030, 0.32, 0.050, "declared, McCrory ranges"},
	{"ideal catalyst (j0 → ∞)", 0, 0.030, 0, 0.030, "limit"},
}

// eta is the Butler–Volmer overpotential at current density j for a
// reaction with η10 at 100 A/m² and Tafel slope b, symmetric transfer
// (α = ½): η = (b/ln10)·asinh(j/2j0), j0 = 100·10^(−η10/b).
func eta(j, eta10, b float64) float64 {
	if eta10 <= 0 {
		return 0
	}
	j0 := 100 * math.Pow(10, -eta10/b)
	return b / math.Ln10 * math.Asinh(j/(2*j0))
}

// Overpotential is the pair's total kinetic overpotential at j [V].
func (e Electrode) Overpotential(j float64) float64 {
	return eta(j, e.HER10, e.HERb) + eta(j, e.OER10, e.OERb)
}

// Lumped fits the cell's one-Tafel-law interface (common.Interface) to
// the pair's total overpotential at j1 and j2 (Tafel form η = B·ln(j/J0)
// through the two points). Used for the kronspice runs; the analytic
// table uses the two reactions separately.
func (e Electrode) Lumped(j1, j2 float64) common.Interface {
	in := common.StainlessDefault()
	if e.HER10 <= 0 && e.OER10 <= 0 {
		in.J0, in.B = 1e6, 0.01 // ideal: η ≈ 0 at any current of the study
		return in
	}
	e1, e2 := e.Overpotential(j1), e.Overpotential(j2)
	in.B = (e2 - e1) / math.Log(j2/j1)
	in.J0 = j1 * math.Exp(-e1/in.B)
	return in
}

// KOH30 is 30 wt% potassium hydroxide at 25 °C, the electrolyte of
// alkaline electrolysers: σ ≈ 62 S/m (R. J. Gilliam et al., Int. J.
// Hydrogen Energy 32, 359, 2007). Meyer adds none; it is here to show
// how much of the loss is the water's resistance.
var KOH30 = common.Water{Name: "KOH 30 % (62 S/m)", EpsR: 78.4, Sigma: 62, Note: "Gilliam et al. 2007"}

// Floor is the analytic DC cell voltage per electron at j on electrode e
// in water w, with the Meyer Example I cell [V], split into its parts.
type Floor struct {
	J, Rev, Eta, IR, Total float64
}

// DCFloor computes the DC floor for the Meyer Example I geometry (j on
// the inner rod, the smaller electrode).
func DCFloor(e Electrode, w common.Water, j float64) Floor {
	cell := common.Cell{Geom: common.MeyerExampleI(), Water: w, Iface: common.StainlessDefault()}
	ai, _ := cell.Geom.Areas()
	f := Floor{J: j, Rev: common.ReversibleVoltage(), Eta: e.Overpotential(j), IR: j * ai * cell.WaterR()}
	f.Total = f.Rev + f.Eta + f.IR
	return f
}

// Candidate is a drive circuit for the bare cell.
type Candidate struct {
	Name string
	Note string
	// build adds the drive between node "a" and ground with amplitude v at
	// frequency f; the cell sits from "a" to "0".
	build func(b *circuit.Builder, v, f float64, target float64)
}

// Drive constants (declared): switch / source on-resistance and the
// buck inductor's winding resistance per henry (ferrite power inductors,
// manufacturers' data, about 10 mΩ + 25 Ω/H).
const (
	rSwitch  = 0.01
	fPulse   = 10e3 // Meyer's 10 kHz
	fBuck    = 100e3
	dcrFixed = 0.01
	dcrPerH  = 25
)

func pulse(v, f, d, tr float64) circuit.Waveform {
	per := 1 / f
	return circuit.Waveform{Kind: circuit.WavePulse, Args: []float64{0, v, 0, tr, tr, d*per - tr, per}}
}

// Candidates: the circuits tried as "catalysts".
var Candidates = []Candidate{
	{"A. DC source", "the reference: steady current", func(b *circuit.Builder, v, f, _ float64) {
		b.VoltageSource("VS", "s", "0", v)
		b.Resistor("RSW", "s", "a", rSwitch)
	}},
	{"B. square pulses 50 %", "Meyer-style unipolar pulses straight onto the cell, 10 kHz, 1 µs edges", func(b *circuit.Builder, v, f, _ float64) {
		b.Add(circuit.Element{Name: "VS", Kind: circuit.VoltageSource, Value: v / 2, HasDC: true, Wave: pulse(v, f, 0.5, 1e-6)}, "s", "0")
		b.Resistor("RSW", "s", "a", rSwitch)
	}},
	{"C. square pulses 10 %", "short pulses, the same mean gas", func(b *circuit.Builder, v, f, _ float64) {
		b.Add(circuit.Element{Name: "VS", Kind: circuit.VoltageSource, Value: v / 10, HasDC: true, Wave: pulse(v, f, 0.1, 1e-6)}, "s", "0")
		b.Resistor("RSW", "s", "a", rSwitch)
	}},
	{"D. shaped pulses 50 %", "pulse shaping: edges 20 % of the period, so the double layer charges slowly", func(b *circuit.Builder, v, f, _ float64) {
		per := 1 / f
		w := circuit.Waveform{Kind: circuit.WavePulse, Args: []float64{0, v, 0, 0.2 * per, 0.2 * per, 0.3 * per, per}}
		b.Add(circuit.Element{Name: "VS", Kind: circuit.VoltageSource, Value: v / 2, HasDC: true, Wave: w}, "s", "0")
		b.Resistor("RSW", "s", "a", rSwitch)
	}},
	{"E. square pulses 50 % + blocking diode", "Meyer's 1N1198 in series: the off-time cannot drain the double layer back", func(b *circuit.Builder, v, f, _ float64) {
		b.Add(circuit.Element{Name: "VS", Kind: circuit.VoltageSource, Value: v / 2, HasDC: true, Wave: pulse(v, f, 0.5, 1e-6)}, "s", "0")
		b.Resistor("RSW", "s", "s1", rSwitch)
		b.Model("d1n1198", "D", common.MeyerFig1(common.Cell{}).Diode)
		b.Diode("D1", "s1", "a", "d1n1198")
	}},
	{"F. inductive recovery (synchronous buck)", "the same 50 % pulses through an inductor at 100 kHz: the coil returns the cell's charging energy instead of burning it", func(b *circuit.Builder, v, f, target float64) {
		// ripple ≤ 10 % of the target current at D = ½: L = V/(4f·0.1·I)
		l := v / (4 * f * 0.1 * target)
		b.Add(circuit.Element{Name: "VS", Kind: circuit.VoltageSource, Value: v / 2, HasDC: true, Wave: pulse(v, f, 0.5, 50e-9)}, "s", "0")
		b.Resistor("RSW", "s", "s1", rSwitch)
		b.Resistor("RL", "s1", "s2", dcrFixed+dcrPerH*l)
		// the coil starts at the target current (its L/R is thousands of
		// periods)
		b.Add(circuit.Element{Name: "LB", Kind: circuit.Inductor, Value: l, IC: target, HasIC: true}, "s2", "a")
	}},
}

// CatalystRun is one candidate measured at a target mean Faradaic current.
type CatalystRun struct {
	Cand        string
	Electrode   string
	Water       string
	V           float64 // drive amplitude found [V]
	If          float64 // mean electrolysis current [A]
	Pin         float64 // steady input power [W]
	VPerE       float64 // Pin / If [V]
	Chem, Eta   float64 // Gibbs and overpotential power [W]
	WaterR, Drv float64 // water resistance, drive (switch, inductor) [W]
	Gibbs, HHV  float64 // 1.229/VPerE, 1.481/VPerE
	Floor       Floor   // the analytic DC floor at the same current
	Mismatch    float64
}

// BuildCandidate makes the circuit of candidate c driving the cell at
// amplitude v (target sizes the buck inductor).
func BuildCandidate(c Candidate, cell common.Cell, v, target float64) (*circuit.Circuit, common.Names, error) {
	f := fPulse
	if c.Name[0] == 'F' {
		f = fBuck
	}
	b := circuit.NewBuilder("expansion: " + c.Name)
	c.build(b, v, f, target)
	names, err := cell.Add(b, "WFC", "a", "0")
	if err != nil {
		return nil, names, err
	}
	b.Resistor("RBM", names.Mid, "0", 1e12)
	ckt, err := b.Build()
	return ckt, names, err
}

// measure runs one candidate at amplitude v and returns the mean Faradaic
// current and the books over the last window.
func measure(c Candidate, cell common.Cell, v, target float64, periods, window, perCycle int) (CatalystRun, error) {
	var r CatalystRun
	f := fPulse
	if c.Name[0] == 'F' {
		f = fBuck
	}
	ckt, names, err := BuildCandidate(c, cell, v, target)
	if err != nil {
		return r, err
	}
	per := 1 / f
	dt := per / float64(perCycle)
	stop := float64(periods) * per
	wf, err := analysis.Tran(ckt, analysis.TranSpec{Step: dt, Stop: stop, MaxStep: dt, UIC: true},
		analysis.TranOptions{Options: analysis.Options{ITL4: 50}, MaxSteps: 20_000_000})
	if err != nil {
		return r, err
	}
	r.Mismatch = math.Abs(wf.Ledger.IntegrationMismatch) / math.Max(wf.Ledger.EnergyIn, 1e-300)
	ifar, _ := wf.ElementCurrent(names.Rev)
	t := wf.Time
	t0 := stop - float64(window)*per
	var span, q float64
	pow := map[string]float64{}
	for i := 1; i < len(t); i++ {
		if t[i] <= t0 {
			continue
		}
		h := t[i] - t[i-1]
		span += h
		q += h * 0.5 * (ifar[i] + ifar[i-1])
		for e, name := range wf.ElementNames {
			pow[name] += h * 0.5 * (wf.P[e][i] + wf.P[e][i-1])
		}
	}
	var w0 float64
	for i := range t {
		if t[i] > t0 {
			w0 = wf.Ledger.StoredEnergy[i-1]
			break
		}
	}
	dw := wf.Ledger.StoredEnergy[len(t)-1] - w0
	r.If = q / span
	r.Pin = (-pow["VS"] - dw) / span
	r.Chem = pow[names.Rev] / span
	r.Eta = pow["BWFCk"] / span
	r.WaterR = pow[names.WaterR] / span
	r.Drv = (pow["RSW"] + pow["RL"] + pow["D1"]) / span
	r.V = v
	return r, nil
}

// errNoBracket reports a candidate whose current cannot reach the target.
var errNoBracket = errors.New("expansion: target current not reached")

// AtCurrent finds the drive amplitude that gives the target mean Faradaic
// current (bisection on log V) and measures the candidate there.
func AtCurrent(c Candidate, e Electrode, w common.Water, j float64, quick bool) (CatalystRun, error) {
	cell := common.Cell{Geom: common.MeyerExampleI(), Water: w, Iface: e.Lumped(10, 1000)}
	ai, _ := cell.Geom.Areas()
	target := j * ai
	// the double layers start at their DC steady charge for this current
	cell.DLInit = common.ReversibleVoltage() + cell.OverpotentialFor(target)
	// Run at least five double-layer time constants (R_water·C_dl: 2 µs
	// in KOH, 3 ms in tap water) so the mean currents are steady, and
	// measure the last third.
	f := fPulse
	if c.Name[0] == 'F' {
		f = fBuck
	}
	tau := cell.WaterR() * cell.DoubleLayerC()
	periods, perCycle := int(math.Max(60, math.Ceil(5*tau*f))), 400
	if quick {
		periods, perCycle = int(math.Max(24, math.Ceil(2*tau*f))), 200
	}
	if c.Name[0] == 'F' {
		perCycle /= 2
	}
	window := periods / 3
	lo, hi := 1.0, 2000.0
	var best CatalystRun
	var err error
	for it := 0; it < 40; it++ {
		v := math.Sqrt(lo * hi)
		best, err = measure(c, cell, v, target, periods, window, perCycle)
		if err != nil {
			return best, fmt.Errorf("%s at %.4g V: %w", c.Name, v, err)
		}
		if math.Abs(best.If/target-1) < 2e-3 {
			break
		}
		if best.If < target {
			lo = v
		} else {
			hi = v
		}
		if hi/lo < 1+1e-7 {
			return best, errNoBracket
		}
	}
	best.Cand, best.Electrode, best.Water = c.Name, e.Name, w.Name
	best.VPerE = best.Pin / best.If
	best.Gibbs = common.ReversibleVoltage() / best.VPerE
	best.HHV = common.ThermoneutralVoltage() / best.VPerE
	best.Floor = DCFloor(e, w, j)
	return best, nil
}

// Bubble coverage (E1c). Gas bubbles cover part of the electrode and fill
// part of the gap: the kinetic area shrinks by (1 − θ) and the water's
// resistance grows by Bruggeman's (1 − ε)^−1.5 (H. Vogt, R. J. Balzer,
// Electrochim. Acta 50, 2073, 2005, review the measured coverages; the
// form below and its numbers are declared, not their correlation).
const (
	thetaMax  = 0.6    // declared coverage at high current
	jTheta    = 3000.0 // declared current density of half coverage [A/m²]
	voidRatio = 0.5    // declared gap void fraction per unit coverage
)

// Coverage is the declared bubble coverage at current density j.
func Coverage(j float64) float64 { return thetaMax * j / (j + jTheta) }

// bubbleV is the cell voltage per electron at current density j with
// coverage th (DC floor with the active area and the water's
// conductivity reduced).
func bubbleV(e Electrode, w common.Water, j, th float64) float64 {
	f := DCFloor(e, w, j/(1-th))
	f.IR = DCFloor(e, w, j).IR * math.Pow(1-voidRatio*th, -1.5)
	return f.Rev + f.Eta + f.IR
}

// PulsedBubbles compares DC with pulses of duty d at the same mean j, in
// the two limits: bubbles following the mean current (period ≪ bubble
// release time) and following the instantaneous current, leaving fully in
// every off-time (period ≫ release time, the best case for pulsing). It
// also gives the coverage the pulsed case would need to break even with
// DC.
func PulsedBubbles(e Electrode, w common.Water, j, d float64) (dc, fast, slow, thetaEven float64) {
	dc = bubbleV(e, w, j, Coverage(j))
	jon := j / d
	fast = bubbleV(e, w, jon, Coverage(j))
	slow = bubbleV(e, w, jon, Coverage(jon))
	lo, hi := 0.0, Coverage(j)
	if bubbleV(e, w, jon, 0) > dc {
		return dc, fast, slow, math.NaN() // even a clean electrode loses
	}
	for k := 0; k < 60; k++ {
		m := 0.5 * (lo + hi)
		if bubbleV(e, w, jon, m) > dc {
			hi = m
		} else {
			lo = m
		}
	}
	return dc, fast, slow, lo
}
