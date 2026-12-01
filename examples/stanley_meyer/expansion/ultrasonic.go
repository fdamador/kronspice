// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"math/cmplx"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/exchange"
	"github.com/fdamador/kronspice/fluid"
	"github.com/fdamador/kronspice/output"
)

// E3u. The ultrasonic device (user, 2026-11-30: "Sonoluminescence is
// created by ultrasonic devices not electric pulses. Can we add the
// ultrasonic device for this?").
//
// The device is the drive chain of examples/acoustic_drive, with the
// sonoluminescing bubble of examples/bubble_collapse as its load: a 50 Ω
// generator, a series inductor that tunes out the transducer's clamped
// capacitance, a piezoelectric ring (clamped capacitance C0, force factor
// φ, moving mass, spring, mechanical loss), its coupling area into the
// breathing mode of a 3 cm water sphere, the mode (fluid.SphericalResonator)
// and the bubble at the centre as its fundamental admittance Y₁, taken from
// bubble_collapse's cycle (Part 2 of its run_output.txt). Electrical,
// mechanical and acoustic domains are one kronspice netlist joined by
// gyrators (doc/domains.md), so the ledger books every watt from the
// generator to the bubble. The transducer values are those declared in
// acoustic_drive (assumed, typical of a Langevin ring); the flask Q is
// declared there as 1500.
const (
	usRadius = 0.03   // flask radius [m]
	usQMode  = 1500.0 // breathing-mode Q (declared, as in acoustic_drive)
	usSEff   = 2e-4   // coupling area [m²] (declared)
	usC0     = 4e-9   // transducer clamped capacitance [F]
	usPhi    = 0.6    // force factor [N/V]
	usMass   = 4e-3   // moving mass [kg]
	usBMech  = 3.0    // mechanical loss [N·s/m]
	usRGen   = 50.0   // generator resistance [Ω]
	usRWire  = 0.5    // matching-inductor resistance [Ω]
)

// usBubbleY is the SL bubble's fundamental admittance at 1.3 atm, 25.02 kHz
// [m³/(Pa·s)], from examples/bubble_collapse Part 2 (½·Re(Y₁)·Pa² = 357.66 µW
// = its cycle work × f).
var usBubbleY = complex(4.123e-14, 2.825e-14)

// usChain builds the device. bubble adds the SL bubble at the centre node p;
// sin > 0 makes the generator a sine of that amplitude at frequency f for a
// transient run (else a 1 V AC source).
func usChain(bubble bool, sin, f float64) (*circuit.Circuit, float64, error) {
	f0, ca, ma, rpar, err := fluid.SphericalResonator(usRadius, fluid.Water, usQMode)
	if err != nil {
		return nil, 0, err
	}
	w0 := 2 * math.Pi * f0
	k := w0 * w0 * usMass
	gen := circuit.Element{Name: "VGEN", Kind: circuit.VoltageSource, ACMag: 1}
	if sin > 0 {
		gen = circuit.Element{Name: "VGEN", Kind: circuit.VoltageSource,
			Wave: circuit.Waveform{Kind: circuit.WaveSin, Args: []float64{0, sin, f, 0, 0, 0}}}
	}
	b := circuit.NewBuilder("ultrasonic SL drive").
		Domain(exchange.Mechanical, "v").Domain(exchange.Acoustic, "p").
		Add(gen, "g", "0").
		Resistor("RGEN", "g", "a", usRGen).
		Inductor("LMATCH", "a", "e", 1/(w0*w0*usC0)).Resistor("RWIRE", "e", "x", usRWire).
		Capacitor("C0", "x", "0", usC0).Gyrator("YPZT", "x", "0", "v", "0", usPhi).
		Capacitor("CMASS", "v", "0", usMass).Inductor("LSPRING", "v", "0", 1/k).Resistor("RLOSS", "v", "0", 1/usBMech).
		Gyrator("YCOUPLE", "v", "0", "p", "0", usSEff).
		Capacitor("CMODE", "p", "0", ca).Inductor("LMODE", "p", "0", ma).Resistor("RMODE", "p", "0", rpar)
	if bubble {
		y := usBubbleY
		b.Resistor("RBUBBLE", "p", "0", 1/real(y))
		if imag(y) > 0 {
			b.Capacitor("CBUBBLE", "p", "0", imag(y)/w0)
		} else if imag(y) < 0 {
			b.Inductor("LBUBBLE", "p", "0", -1/(w0*imag(y)))
		}
	}
	var c *circuit.Circuit
	if sin > 0 {
		c, err = b.BuildTransient()
	} else {
		c, err = b.Build()
	}
	return c, f0, err
}

// USDrive is the ultrasonic device driven to the SL pressure.
type USDrive struct {
	F0, FPeak    float64            // breathing mode and loaded peak [Hz]
	PerVolt      float64            // centre pressure per generator volt [Pa/V]
	EMF          float64            // generator amplitude for 1.3 atm [V]
	Source       float64            // generator power [W]
	Heat         map[string]float64 // per element [W]
	Residual     float64            // AC ledger relative residual
	Tran         USTran             // transient check at FPeak
	GapModeHz    float64            // half-wave across Meyer's 1/16 in annulus [Hz]
	LengthModeHz float64            // half-wave along its 4 in length [Hz]
}

// USTran is the time-domain run of the same device switched on at FPeak.
type USTran struct {
	Tau         float64 // fitted amplitude time constant of the build-up [s]
	PeakPa      float64 // centre pressure amplitude over the last cycles [Pa]
	SourceW     float64 // generator power over the last cycles [W]
	BubbleW     float64 // power into the bubble over the last cycles [W]
	EnergyIn    float64 // total from the generator [J]
	Mismatch    float64 // ledger integration mismatch / energy in
	MaxResidual float64 // ledger per-point relative residual
	Steps       int
}

// UltrasonicSL drives the device to the SL pressure pa: AC sweep at the
// peak, then a transient run of tranCycles cycles from rest. tranCycles = 0
// skips the transient.
func UltrasonicSL(pa float64, tranCycles int) (USDrive, error) {
	c, f0, err := usChain(true, 0, 0)
	if err != nil {
		return USDrive{}, err
	}
	r, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 4001, FStart: 0.995 * f0, FStop: 1.005 * f0}, analysis.Options{})
	if err != nil {
		return USDrive{}, err
	}
	p, _ := r.NodeVoltage("p")
	best := 0
	for i := range p {
		if cmplx.Abs(p[i]) > cmplx.Abs(p[best]) {
			best = i
		}
	}
	d := USDrive{F0: f0, FPeak: r.Freq[best], PerVolt: cmplx.Abs(p[best]), Heat: map[string]float64{}}
	d.EMF = pa / d.PerVolt
	scale := d.EMF * d.EMF
	d.Source = r.Ledger.Inflow[best] * scale
	d.Residual = r.Ledger.MaxRelativeResidual
	for e, name := range r.ElementNames {
		el := c.Elements[c.Index(name)]
		if el.Kind != circuit.Resistor {
			continue
		}
		v := acV(r, el.Nodes[0], best) - acV(r, el.Nodes[1], best)
		d.Heat[name] = 0.5 * real(v*cmplx.Conj(r.I[e][best])) * scale
	}
	// Meyer's Example I annulus as an acoustic resonator, rigid walls:
	// half-wave across the gap and along the length.
	cw := 1501.5 // sound speed in water at 300 K [m/s] (IAPWS-95, as bubble_collapse)
	d.GapModeHz = cw / (2 * 0.0625 * 0.0254)
	d.LengthModeHz = cw / (2 * 4 * 0.0254)
	if tranCycles > 0 {
		t, err := usTransient(d.EMF, d.FPeak, tranCycles)
		if err != nil {
			return d, err
		}
		d.Tran = t
	}
	return d, nil
}

func usTransient(emf, f float64, cycles int) (USTran, error) {
	c, _, err := usChain(true, emf, f)
	if err != nil {
		return USTran{}, err
	}
	T := 1 / f
	dt := T / 256 // trapezoidal frequency warping (ωh)²/12 = 5e-5, below the mode bandwidth 1/Q
	w, err := analysis.Tran(c, analysis.TranSpec{Step: dt, Stop: float64(cycles) * T, MaxStep: dt},
		analysis.TranOptions{MaxSteps: 4 * 256 * cycles})
	if err != nil {
		return USTran{}, fmt.Errorf("ultrasonic transient: %w", err)
	}
	p, _ := w.NodeVoltage("p")
	var t USTran
	t.Steps = w.Stats.Accepted
	t.EnergyIn = w.Ledger.EnergyIn
	if t.EnergyIn != 0 {
		t.Mismatch = math.Abs(w.Ledger.IntegrationMismatch) / t.EnergyIn
	}
	t.MaxResidual = w.Ledger.MaxRelativeResidual
	// Cycle peaks of |p| for the envelope; steady state over the last 20 cycles.
	stop := w.Time[len(w.Time)-1]
	tail := stop - 20*T
	peaks := make([]float64, cycles)
	for k, tk := range w.Time {
		n := int(tk / T)
		if n >= cycles {
			n = cycles - 1
		}
		if a := math.Abs(p[k]); a > peaks[n] {
			peaks[n] = a
		}
		if tk >= tail && math.Abs(p[k]) > t.PeakPa {
			t.PeakPa = math.Abs(p[k])
		}
	}
	// Envelope A(t) = A∞(1 − e^(−t/τ)): τ from the cycle where A reaches 1 − 1/e of the final value.
	final := t.PeakPa
	for n, a := range peaks {
		if a >= (1-1/math.E)*final {
			t.Tau = (float64(n) + 0.5) * T
			break
		}
	}
	// Mean powers over the last 20 cycles.
	ib := -1
	for e, name := range w.ElementNames {
		if name == "rbubble" || name == "RBUBBLE" {
			ib = e
		}
	}
	var src, bub, span float64
	for k := 1; k < len(w.Time); k++ {
		if w.Time[k-1] < tail {
			continue
		}
		h := w.Time[k] - w.Time[k-1]
		span += h
		src += 0.5 * (w.Ledger.Inflow[k] + w.Ledger.Inflow[k-1]) * h
		if ib >= 0 {
			bub += 0.5 * (w.P[ib][k] + w.P[ib][k-1]) * h
		}
	}
	if span > 0 {
		t.SourceW = src / span
		t.BubbleW = bub / span
	}
	return t, nil
}

func acV(r *output.ACResult, n, k int) complex128 {
	if n == 0 {
		return 0
	}
	return r.V[n][k]
}
