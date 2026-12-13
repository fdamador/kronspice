// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package common

import (
	"fmt"
	"math"
	"runtime"
	"sync"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/device"
)

// FuelCell is the circuit of US 4,936,961 Fig. 1 (col. 5–6, "In the
// Example of a fuel cell circuit of FIG. 1"):
//
//	pulse generator ─ Rg ─ primary (200 t, 24 AWG) ═ toroid ═ secondary (600 t, 36 AWG)
//	secondary top ─ L1 (100 t, 24 AWG, 1 in dia) ─ 1N1198 ─▶ cell (+, inner tube)
//	cell (−, outer tube) ─ L2 (as L1, the "wiper" choke) ─ secondary bottom = ground
//	[optional] Rlim in series with the cell: the current limiting of US 4,798,661
//
// "Such a resonant charging choke is on each side of the capacitor", and
// "the diode acts as a switch … preventing the capacitor from discharging"
// (col. 6). The primary is driven by "a 50% duty cycle pulse"; Example I
// reports resonance at a 26 V pulse to the primary (the US 4,936,961 text
// layer reads "0KHz"; US 5,149,407's identical Example I reads 10 kHz).
//
// The patent gives turns and wire, not inductances. The values here are
// computed from the stated windings with declared cores, and every one is
// a field of FuelCell so the sweeps can change it.
type FuelCell struct {
	Cell Cell
	// Drive: 0→V pulses at F with duty D, rise and fall Tr, from a
	// generator of output resistance Rg.
	V, F, D, Tr, Rg float64
	// Toroid: primary and secondary inductance, coupling and resistances.
	Lp, Ls, K, Rp, Rs float64
	// Chokes L1, L2 and their resistances.
	L1, L2, R1, R2 float64
	// Bifilar winds L1 and L2 side by side on one former (expansion E4):
	// 0 = two separate chokes (the patent's Fig. 1), +1 = aiding (the
	// loop current's flux adds), −1 = bucking (it cancels). KBif is the
	// coupling magnitude, CBif the total capacitance between the strands,
	// lumped as two halves at the winding's two ends (a π section).
	Bifilar    int
	KBif, CBif float64
	// CSec is a capacitance across the secondary's terminals (s to
	// ground): the lumped self-capacitance of a secondary wound bifilar
	// with its strands in series (Tesla, US 512,340), 0 for the patent's
	// plain winding. A secondary with its strands in parallel needs no
	// element here: its strands sit at one potential, and it enters as Rs/2.
	CSec  float64
	Rlim  float64 // series current limiter at the cell [Ω]; 0 = none
	Diode map[string]float64
	// GateOn, GateOff gate the pulse train (US 5,149,407 Fig. 7's "gated
	// pulse"): GateOn pulses, then GateOff periods without, repeated;
	// GateOn 0 is the continuous train. Periods is how many periods the
	// gated waveform covers (Run.Measure sets it to the run's length).
	GateOn, GateOff, Periods int
}

// DutyMean is the drive's mean duty over a gate cycle.
func (f FuelCell) DutyMean() float64 {
	if f.GateOn <= 0 {
		return f.D
	}
	return f.D * float64(f.GateOn) / float64(f.GateOn+f.GateOff)
}

// toroidL is N²·μ0·μr·h·ln(OD/ID)/2π for a rectangular-section toroid.
func toroidL(n, mur, od, id, h float64) float64 {
	return n * n * 4e-7 * math.Pi * mur * h * math.Log(od/id) / (2 * math.Pi)
}

// wheeler is Wheeler's single-layer solenoid formula (Proc. IRE 16, 1398,
// 1928; em/coil.go uses the same): L[µH] = r²N²/(9r + 10ℓ), r and ℓ in inches.
func wheeler(n, rIn, lenIn float64) float64 { return 1e-6 * rIn * rIn * n * n / (9*rIn + 10*lenIn) }

// Copper resistance per metre of AWG 24 and 36 (ASTM B258; 20 °C).
const (
	awg24      = 0.08422
	awg36      = 1.3608
	murDefault = 100 // declared: the patent's powdered-ferromagnetic toroid ("will not itself become permanently magnetized"); swept 10–2000
)

// MeyerFig1 is Fig. 1 with Example I's cell and drive and the declared
// cores: toroid 1.50 in OD, 0.25 in thick (as stated), 0.75 in ID
// (declared), μr 100; chokes air-cored, 100 turns close-wound (24 AWG,
// 0.56 mm over enamel: 2.2 in long) on 1 in diameter.
func MeyerFig1(cell Cell) FuelCell {
	od, id, h := 1.5*Inch, 0.75*Inch, 0.25*Inch
	turn := 2 * (h + (od-id)/2) // one toroid turn's length
	lc := wheeler(100, 0.5, 2.2)
	rc := awg24 * 100 * math.Pi * Inch
	return FuelCell{
		Cell: cell, V: 26, F: 10e3, D: 0.5, Tr: 1e-6, Rg: 1,
		Lp: toroidL(200, murDefault, od, id, h), Ls: toroidL(600, murDefault, od, id, h), K: 0.99,
		Rp: awg24 * 200 * turn, Rs: awg36 * 600 * turn,
		L1: lc, L2: lc, R1: rc, R2: rc,
		// 1N1198: 600 V, 12 A standard-recovery silicon stud rectifier
		// (declared SPICE values for that class: IS 1e-8 A, N 1.7, RS 10 mΩ,
		// CJO 100 pF, TT 3 µs, BV 600 V).
		Diode: map[string]float64{"is": 1e-8, "n": 1.7, "rs": 0.01, "cjo": 100e-12, "tt": 3e-6, "bv": 600, "ibv": 1e-5},
	}
}

// Build makes the circuit; it returns the cell's element names.
func (f FuelCell) Build() (*circuit.Circuit, Names, error) {
	b := circuit.NewBuilder("US 4,936,961 Fig. 1: water fuel cell circuit")
	per := 1 / f.F
	pw := f.D*per - f.Tr
	if pw <= 0 {
		return nil, Names{}, fmt.Errorf("pulse width %.3g s too short for rise %.3g s", pw, f.Tr)
	}
	// The operating point that starts a run sees the pulse train's mean
	// V·D (HasDC), so CG starts charged to it; see CG below.
	wave := circuit.Waveform{Kind: circuit.WavePulse, Args: []float64{0, f.V, 0, f.Tr, f.Tr, pw, per}}
	if f.GateOn > 0 {
		n := f.Periods
		if n <= 0 {
			return nil, Names{}, fmt.Errorf("gated drive needs Periods")
		}
		var a []float64
		for k := 0; k < n; k++ {
			if k%(f.GateOn+f.GateOff) >= f.GateOn {
				continue
			}
			t := float64(k) * per
			a = append(a, t, 0, t+f.Tr, f.V, t+f.Tr+pw, f.V, t+2*f.Tr+pw, 0)
		}
		a = append(a, float64(n)*per, 0)
		wave = circuit.Waveform{Kind: circuit.WavePWL, Args: a}
	}
	b.Add(circuit.Element{Name: "VP", Kind: circuit.VoltageSource, Value: f.V * f.DutyMean(), HasDC: true,
		Wave: wave}, "g", "0")
	// The generator is AC-coupled (CG): a 0→V pulse has a DC part V·D
	// that would drive a steady current through the primary's resistance
	// and saturate the toroid; a transformer passes only the AC part.
	// CG starts at the pulse train's mean, V·D, so the CG–Lp tank (about
	// 850 Hz, Q ≈ 12) does not ring for hundreds of periods.
	b.Add(circuit.Element{Name: "CG", Kind: circuit.Capacitor, Value: 10e-6, IC: f.V * f.DutyMean(), HasIC: true}, "g", "g1")
	b.Resistor("RG", "g1", "p", f.Rg)
	b.Resistor("RP", "p", "p1", f.Rp)
	b.Inductor("LP", "p1", "0", f.Lp)
	b.Inductor("LS", "s1", "0", f.Ls)
	b.Mutual("KT", "LP", "LS", f.K)
	b.Resistor("RS", "s1", "s", f.Rs)
	b.Resistor("R1", "s", "c1", f.R1)
	b.Inductor("L1", "c1", "d", f.L1)
	b.Model("d1n1198", "D", f.Diode)
	b.Diode("D1", "d", "a", "d1n1198")
	top := "a"
	if f.Rlim > 0 {
		b.Resistor("RLIM", "a", "a1", f.Rlim)
		top = "a1"
	}
	n, err := f.Cell.Add(b, "WFC", top, "k")
	if err != nil {
		return nil, n, err
	}
	// 1 TΩ references for the start-up solve (UIC pins every inductor's
	// current, so the secondary side would float); ≤ 1 nA at 1 kV.
	b.Resistor("RBS", "s", "0", 1e12)
	if f.CSec > 0 {
		b.Capacitor("CSEC", "s", "0", f.CSec)
	}
	b.Resistor("RBA", "a", "0", 1e12)
	b.Resistor("RBK", "k", "0", 1e12)
	b.Resistor("RBM", n.Mid, "0", 1e12)
	switch {
	case f.Bifilar == 0:
		b.Inductor("L2", "k", "c2", f.L2)
	case f.Bifilar > 0:
		// Both strands start at the same end of the former: L1's start c1
		// lies beside L2's start k, its end d beside L2's end c2. The loop
		// current enters both at the start (dotted) ends: fluxes add.
		b.Inductor("L2", "k", "c2", f.L2)
		b.Mutual("KBIF", "L1", "L2", f.KBif)
		f.strandC(b, "c1", "k", "d", "c2")
	default:
		// L2 wound the other way along the former: its dotted end c2 lies
		// beside c1, k beside d. The loop current enters L2 at k, the
		// undotted end: fluxes cancel.
		b.Inductor("L2", "c2", "k", f.L2)
		b.Mutual("KBIF", "L1", "L2", f.KBif)
		f.strandC(b, "c1", "c2", "d", "k")
	}
	b.Resistor("R2", "c2", "0", f.R2)
	c, err := b.Build()
	return c, n, err
}

// strandC adds the strand-to-strand capacitance of a bifilar choke pair as
// two halves, a1–b1 at one end of the former and a2–b2 at the other, each
// with 1 Ω in series (the dielectric's loss, declared; RC 1 ns, far below
// the drive's period). The resistor also keeps the two strands' nodes apart
// in the UIC start, where an uncharged capacitor is a short.
func (f FuelCell) strandC(b *circuit.Builder, a1, b1, a2, b2 string) {
	if f.CBif <= 0 {
		return
	}
	b.Resistor("RBIF1", a1, "cb1", 1)
	b.Capacitor("CBIF1", "cb1", b1, f.CBif/2)
	b.Resistor("RBIF2", a2, "cb2", 1)
	b.Capacitor("CBIF2", "cb2", b2, f.CBif/2)
}

// Run is one simulated run: Cycles periods, the last Window measured.
type Run struct {
	FuelCell
	Cycles, Window, PerCycle int
}

// Result is what a run measures over its window.
type Result struct {
	VcellPeak, VcellMean float64 // across the cell's electrodes (a1/a to k) [V]
	Icell                float64 // mean current into the cell [A]
	Ifaradaic            float64 // mean electrolysis current [A] (0 for a blocking cell)
	Pin                  float64 // mean power the circuit takes in steady state [W] (below)
	Pgen                 float64 // mean power from the pulse generator over the window [W]
	Drift                float64 // |change of stored energy| over the window / generator energy
	Pchem                float64 // mean Gibbs power carried by the gas [W]
	Yield                Yield
	VwaterPeak           float64            // peak |voltage| across the water layer itself [V]
	Mismatch             float64            // ledger integration mismatch / energy in, whole run
	ElementPower         map[string]float64 // mean absorbed power per element over the window [W]
	IgenRMS              float64            // rms generator current over the window [A]
	PeakPerPeriod        []float64          // cell peak voltage in each period of the run [V]
	Retried              bool               // the first run failed; this one allowed 50 Newton iterations per step (and maybe another step)
	BackwardEuler        bool               // ... and backward Euler
	Wave                 Wave               // the window's waveforms, for figures
}

// Wave is the measured window, decimated for plotting.
type Wave struct{ T, Vcell, Vsec, Ifar, Vwater []float64 }

// Measure runs the transient and reduces it.
func (r Run) Measure(opt analysis.Options) (Result, error) {
	var res Result
	if r.GateOn > 0 {
		r.FuelCell.Periods = r.Cycles
	}
	c, names, err := r.Build()
	if err != nil {
		return res, err
	}
	per := 1 / r.F
	dt := per / float64(r.PerCycle)
	stop := float64(r.Cycles) * per
	spec := analysis.TranSpec{Step: dt, Stop: stop, MaxStep: dt, UIC: r.Cell.DLInit != 0}
	wf, err := analysis.Tran(c, spec, analysis.TranOptions{Options: opt, MaxSteps: 20_000_000})
	if err != nil {
		// The diode's hard turn-off with current in the toroid and chokes
		// (L1, L2, the bifilar capacitance) is stiff: Newton can need more
		// than SPICE's 10 iterations per step (itl4), and the trapezoidal
		// rule rings on the inductors there, so their error estimates shrink
		// the step geometrically until it falls below MinStep. Whether a run
		// gets through depends on its step sequence. Retry with itl4 = 50 at
		// the same step, then with steps that give another sequence, then
		// with backward Euler, and say so (Retried, BackwardEuler).
		o := opt
		o.ITL4 = 50
		for _, try := range []struct {
			scale float64
			m     device.Method
		}{{1, device.Trapezoidal}, {0.97, device.Trapezoidal}, {1.03, device.Trapezoidal}, {0.97, device.BackwardEuler}, {0.61, device.BackwardEuler}} {
			s2 := spec
			s2.Step, s2.MaxStep = try.scale*dt, try.scale*dt
			wf, err = analysis.Tran(c, s2, analysis.TranOptions{Options: o, Method: try.m, MaxSteps: 40_000_000})
			if err == nil {
				res.BackwardEuler = try.m == device.BackwardEuler
				res.Retried = true
				break
			}
		}
		if err != nil {
			return res, err
		}
	}
	res.Mismatch = math.Abs(wf.Ledger.IntegrationMismatch) / math.Max(wf.Ledger.EnergyIn, 1e-300)
	top := "a"
	if r.Rlim > 0 {
		top = "a1"
	}
	va, _ := wf.NodeVoltage(top)
	vk, _ := wf.NodeVoltage("k")
	vg, _ := wf.NodeVoltage("g")
	vs, _ := wf.NodeVoltage("s")
	vm, _ := wf.NodeVoltage(names.Mid)
	// The water layer lies a–mid for a bare cell (then the double layers)
	// and mid–k for a coated one (after the coat).
	water := func(i int) float64 {
		if r.Cell.Coat == nil {
			return va[i] - vm[i]
		}
		return vm[i] - vk[i]
	}
	ig, _ := wf.ElementCurrent("VP")
	idio, _ := wf.ElementCurrent("D1")
	var ifar []float64
	if names.Rev != "" {
		ifar, _ = wf.ElementCurrent(names.Rev)
	}
	t := wf.Time
	t0 := stop - float64(r.Window)*per
	var span, ein, q, qc, vsum float64
	res.VcellPeak = math.Inf(-1)
	for i := 1; i < len(t); i++ {
		if t[i] <= t0 {
			continue
		}
		h := t[i] - t[i-1]
		span += h
		ein += h * 0.5 * (-vg[i]*ig[i] - vg[i-1]*ig[i-1])
		qc += h * 0.5 * (idio[i] + idio[i-1])
		vc, vc0 := va[i]-vk[i], va[i-1]-vk[i-1]
		vsum += h * 0.5 * (vc + vc0)
		res.VcellPeak = math.Max(res.VcellPeak, vc)
		res.VwaterPeak = math.Max(res.VwaterPeak, math.Abs(water(i)))
		if ifar != nil {
			q += h * 0.5 * (ifar[i] + ifar[i-1])
		}
	}
	res.VcellMean = vsum / span
	res.Icell = qc / span
	// Where the energy goes: each element's mean absorbed power over the
	// window (sources negative), the generator's rms current, and the
	// cell's peak voltage in every period of the run (step charging).
	res.ElementPower = map[string]float64{}
	for e, name := range wf.ElementNames {
		var en float64
		for i := 1; i < len(t); i++ {
			if t[i] > t0 {
				en += (t[i] - t[i-1]) * 0.5 * (wf.P[e][i] + wf.P[e][i-1])
			}
		}
		res.ElementPower[name] = en / span
	}
	var i2 float64
	for i := 1; i < len(t); i++ {
		if t[i] > t0 {
			i2 += (t[i] - t[i-1]) * 0.5 * (ig[i]*ig[i] + ig[i-1]*ig[i-1])
		}
	}
	res.IgenRMS = math.Sqrt(i2 / span)
	res.PeakPerPeriod = make([]float64, r.Cycles)
	for k := range res.PeakPerPeriod {
		res.PeakPerPeriod[k] = math.Inf(-1)
	}
	for i := range t {
		k := int(t[i] / per)
		if k >= r.Cycles {
			k = r.Cycles - 1
		}
		res.PeakPerPeriod[k] = math.Max(res.PeakPerPeriod[k], va[i]-vk[i])
	}
	res.Ifaradaic = q / span
	// Pin is the generator's energy less what went into storage over the
	// window (½Cv² + ½Li², the ledger's StoredEnergy): the power the
	// circuit dissipates and carries off in steady state, which is what a
	// long run would draw. Drift says how far from steady the window is.
	var w0, w1 float64
	for i := range t {
		if t[i] > t0 {
			w0 = wf.Ledger.StoredEnergy[i-1]
			break
		}
	}
	w1 = wf.Ledger.StoredEnergy[len(t)-1]
	res.Pgen = ein / span
	res.Pin = (ein - (w1 - w0)) / span
	res.Drift = math.Abs(w1-w0) / math.Max(math.Abs(ein), 1e-300)
	res.Pchem = ReversibleVoltage() * res.Ifaradaic
	res.Yield = NewYield(q, res.Pin*span)
	// decimate the last few periods for figures
	tw := stop - math.Min(4, float64(r.Window))*per
	for i := range t {
		if t[i] >= tw {
			res.Wave.T = append(res.Wave.T, t[i]-tw)
			res.Wave.Vcell = append(res.Wave.Vcell, va[i]-vk[i])
			res.Wave.Vsec = append(res.Wave.Vsec, vs[i])
			res.Wave.Vwater = append(res.Wave.Vwater, water(i))
			if ifar != nil {
				res.Wave.Ifar = append(res.Wave.Ifar, ifar[i])
			} else {
				res.Wave.Ifar = append(res.Wave.Ifar, 0)
			}
		}
	}
	return res, nil
}

// Steady measures a bare cell at its steady state: a first run with the
// double layers started at E_rev gives the mean cell current; the second
// starts them at E_rev + η(I) (Cell.OverpotentialFor), where the Faradaic
// current carries the cell's whole mean current. Coated cells have no
// Faradaic path and run once.
func (r Run) Steady(opt analysis.Options) (Result, error) {
	if r.Cell.Coat != nil && r.Cell.Coat.Pinhole == 0 {
		return r.Measure(opt)
	}
	r.Cell.DLInit = ReversibleVoltage()
	first, err := r.Measure(opt)
	if err != nil {
		return first, err
	}
	r.Cell.DLInit = ReversibleVoltage() + r.Cell.OverpotentialFor(first.Icell)
	return r.Measure(opt)
}

// SteadyAll runs Steady for every run on every CPU; results and errors
// stay in run order.
func SteadyAll(runs []Run, opt analysis.Options) ([]Result, []error) {
	res := make([]Result, len(runs))
	errs := make([]error, len(runs))
	idx := make(chan int)
	var wg sync.WaitGroup
	for w := 0; w < runtime.NumCPU(); w++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			for i := range idx {
				res[i], errs[i] = runs[i].Steady(opt)
			}
		}()
	}
	for i := range runs {
		idx <- i
	}
	close(idx)
	wg.Wait()
	return res, errs
}

// GasPerHour is the H2 + O2 made per hour at a run's mean Faradaic rate
// [L/h at STP].
func GasPerHour(r Result) float64 { return GasLitresSTP(H2Moles(r.Ifaradaic * 3600)) }

// Split is where a run's steady-state input goes [W].
type Split struct {
	Chemical      float64 // 1.229 V × the Faradaic current: Gibbs energy carried off by the gas
	Overpotential float64 // the electrodes' kinetic (Tafel) loss
	Water         float64 // ohmic heat in the water
	Coat          float64 // leakage heat in the coat
	Limiter       float64 // the series current limiter Rlim
	Circuit       float64 // windings, chokes, diode, generator resistance
	Storage       float64 // net into the capacitors and coils over the window (≈ 0 in steady state)
}

// EnergySplit sorts the window's element powers of the cell named "WFC"
// (as Build names it) into the Split; the parts add up to Pgen.
func EnergySplit(r Result) Split {
	var s Split
	for name, p := range r.ElementPower {
		switch {
		case name == "VP":
		case name == "VWFCrev":
			s.Chemical += p
		case name == "BWFCk":
			s.Overpotential += p
		case name == "RWFCw":
			s.Water += p
		case name == "RWFCc":
			s.Coat += p
		case name == "RLIM":
			s.Limiter += p
		case name[0] == 'C' || name[0] == 'L' || name == "CWFCdl":
			s.Storage += p
		default:
			s.Circuit += p
		}
	}
	return s
}
