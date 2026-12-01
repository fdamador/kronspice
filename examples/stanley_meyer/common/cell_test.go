// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package common

import (
	"errors"
	"math"
	"math/cmplx"
	"testing"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/exchange"
)

func near(t *testing.T, what string, got, want, rel float64) {
	t.Helper()
	if math.Abs(got-want) > rel*math.Abs(want) {
		t.Errorf("%s = %.6g, want %.6g (±%g)", what, got, want, rel)
	}
}

func TestConstants(t *testing.T) {
	near(t, "E_rev", ReversibleVoltage(), 1.2288, 1e-4)
	near(t, "E_tn", ThermoneutralVoltage(), 1.4812, 1e-4)
	// 1 A·h of electrolysis gives 0.01866 mol H2 (0.418 L H2, 0.627 L H2+O2 at STP).
	near(t, "H2 per A·h", H2Moles(3600), 0.018655, 1e-4)
	near(t, "HHO per A·h", GasLitresSTP(H2Moles(3600)), 0.6272, 1e-3)
	near(t, "Faraday ceiling", FaradayCeiling(), 0.11763, 1e-3)
	near(t, "Gibbs ceiling", GibbsCeiling(), 0.14178, 1e-3)
}

func TestWater(t *testing.T) {
	// ε/σ: 1.26e-4 s ultrapure, 6.9e-6 s distilled, 1.39e-8 s tap.
	near(t, "τ ultrapure", Ultrapure.RelaxationTime(), 78.4*Eps0/5.5e-6, 1e-12)
	near(t, "τ tap", Tap.RelaxationTime(), 1.3883e-8, 1e-3)
	near(t, "crossover tap", Tap.CrossoverHz(), 11.46e6, 1e-3)
	near(t, "crossover ultrapure", Ultrapure.CrossoverHz(), 1261, 1e-2)
}

// Example I of US 4,936,961: a 2.0 nF water capacitor, and R·C = ε/σ.
func TestMeyerExampleI(t *testing.T) {
	g := MeyerExampleI()
	for _, w := range Grades() {
		c := Cell{Geom: g, Water: w, Iface: StainlessDefault()}
		near(t, "C "+w.Name, c.WaterC(), 1.9858e-9, 1e-3)
		near(t, "RC "+w.Name, c.WaterR()*c.WaterC(), w.RelaxationTime(), 1e-12)
	}
	near(t, "R tap", Cell{Geom: g, Water: Tap}.WaterR(), 6.990, 1e-3)
}

// A coating of thickness t: series capacitance by the cylindrical formula,
// reducing to plates for thin coats.
func TestCoating(t *testing.T) {
	g := MeyerExampleI()
	k := EpoxyPaint(50e-6)
	c := Cell{Geom: g, Water: Tap, Coat: &k}
	gi, go_ := g.CoatG(k.T)
	ai, ao := g.Areas()
	near(t, "inner coat ≈ plate", gi, ai/k.T, 0.01)
	near(t, "outer coat ≈ plate", go_, ao/k.T, 0.01)
	// Two 50 µm coats of εr 3.6 have less capacitance than the 1.5 mm of
	// water (εr 78.4): (3.6/100 µm)/(78.4/1.49 mm) = 0.68. In series, most
	// of a slow voltage falls across the paint, not the water.
	if r := c.CoatC() / c.WaterC(); math.Abs(r-0.678) > 0.01 {
		t.Errorf("coat/water capacitance ratio %.3g", r)
	}
	if err := (Cell{Geom: g, Water: Tap, Coat: &Coating{T: 1e-3, EpsR: 3, Rho: 1}}).Validate(); !errors.Is(err, ErrBadCell) {
		t.Errorf("a coat thicker than half the gap must be rejected: %v", err)
	}
}

// The circuit's small-signal impedance equals the cell's formula (bare:
// water ∥ then double layers; coated: water then coat).
func TestImpedanceMatchesCircuit(t *testing.T) {
	k := EpoxyPaint(50e-6)
	for _, c := range []Cell{
		{Geom: MeyerExampleI(), Water: Tap, Iface: StainlessDefault()},
		{Geom: MeyerExampleI(), Water: Ultrapure, Iface: StainlessDefault()},
		{Geom: MeyerExampleI(), Water: Distilled, Coat: &k},
	} {
		b := circuit.NewBuilder("cell")
		b.Add(circuit.Element{Name: "VAC", Kind: circuit.VoltageSource, HasDC: true, ACMag: 1}, "a", "0")
		if _, err := c.Add(b, "X", "a", "0"); err != nil {
			t.Fatal(err)
		}
		ckt, err := b.Build()
		if err != nil {
			t.Fatal(err)
		}
		r, err := analysis.AC(ckt, analysis.ACSpec{Variation: "dec", Points: 5, FStart: 10, FStop: 1e8}, analysis.Options{})
		if err != nil {
			t.Fatal(err)
		}
		i, _ := r.ElementCurrent("VAC")
		for j, f := range r.Freq {
			z := -1 / i[j]
			if d := cmplx.Abs(z-c.Impedance(f)) / cmplx.Abs(c.Impedance(f)); d > 1e-6 {
				t.Errorf("%s at %g Hz: circuit %v, formula %v", c.Describe(), f, z, c.Impedance(f))
			}
		}
	}
}

// DC electrolysis of tap water: gas by Faraday's law, the Gibbs energy on
// the chemical channel, the rest heat, and the ledger closed.
func TestDCElectrolysis(t *testing.T) {
	c := Cell{Geom: MeyerExampleI(), Water: Tap, Iface: StainlessDefault()}
	for _, v := range []float64{1.0, 2.0, 3.0, 12.0} {
		b := circuit.NewBuilder("dc")
		b.VoltageSource("VS", "a", "0", v)
		n, err := c.Add(b, "X", "a", "0")
		if err != nil {
			t.Fatal(err)
		}
		ckt, err := b.Build()
		if err != nil {
			t.Fatal(err)
		}
		r, err := analysis.OP(ckt, analysis.Options{})
		if err != nil {
			t.Fatal(err)
		}
		src, _ := r.Element("VS")
		rev, _ := r.Element(n.Rev)
		iIn, iF := -src.Current, rev.Current
		near(t, "all DC current is electrolysis", iF, iIn, 1e-6)
		var chem float64
		for _, row := range r.Ledger.Rows {
			if row.Channel == exchange.Chemical {
				chem += row.PowerW
			}
		}
		near(t, "chemical outflow = 1.229 V × I", -chem, ReversibleVoltage()*iF, 1e-6)
		if r.Ledger.RelativeResidual() > 1e-9 {
			t.Errorf("%g V: ledger residual %g", v, r.Ledger.RelativeResidual())
		}
		y := NewYield(iF, v*iIn) // one second
		if v < ReversibleVoltage() {
			if iF > 1e-9 {
				t.Errorf("%g V is below 1.229 V but %g A flows", v, iF)
			}
			continue
		}
		if y.VoltsPerElectron < ReversibleVoltage() {
			t.Errorf("%g V: %g V per electron is below the Gibbs floor", v, y.VoltsPerElectron)
		}
		near(t, "V per electron = applied V", y.VoltsPerElectron, v, 1e-6)
		t.Logf("%5.1f V: %.4g A, %.4g L/kJ (ceiling %.4g), HHV efficiency %.3f", v, iF, y.LitresPerKJ, FaradayCeiling(), y.Efficiency)
	}
}

// A perfect coating blocks DC: no electrolysis, only leakage.
func TestCoatedBlocksDC(t *testing.T) {
	k := EpoxyPaint(50e-6)
	c := Cell{Geom: MeyerExampleI(), Water: Tap, Coat: &k}
	b := circuit.NewBuilder("dc")
	b.VoltageSource("VS", "a", "0", 1000)
	if _, err := c.Add(b, "X", "a", "0"); err != nil {
		t.Fatal(err)
	}
	ckt, _ := b.Build()
	r, err := analysis.OP(ckt, analysis.Options{})
	if err != nil {
		t.Fatal(err)
	}
	src, _ := r.Element("VS")
	near(t, "leakage", -src.Current, 1000/(c.CoatR()+c.WaterR()), 1e-6)
	if -src.Current > 1e-6 {
		t.Errorf("coated leakage %g A at 1 kV", -src.Current)
	}
}

// The varactors: Gouy–Chapman–Stern double layer and Booth saturation.
func TestVaractors(t *testing.T) {
	near(t, "Debye length tap", Tap.DebyeLength(), 4.69e-9, 0.02)
	if l := Ultrapure.DebyeLength(); l < 0.3e-6 || l > 2e-6 {
		t.Errorf("ultrapure Debye length %g m", l)
	}
	c := Cell{Geom: MeyerExampleI(), Water: Tap, Iface: StainlessDefault()}
	// At zero charge the diffuse layers (ε/λ_D = 0.148 F/m² in tap water)
	// lower the series capacitance below the compact layers' alone.
	c0, cH := c.DoubleLayerSmallSignal(), c.DoubleLayerC()
	if !(c0 < cH && c0 > 0.3*cH) {
		t.Errorf("GCS small-signal %g F vs compact %g F", c0, cH)
	}
	// Strictly rising, through the origin.
	cur := c.DoubleLayerCurve()
	for j := 2; j < len(cur); j += 2 {
		if cur[j] <= cur[j-2] || cur[j+1] <= cur[j-1] {
			t.Fatalf("double-layer curve not rising at %d", j)
		}
	}
	// Water saturation: negligible at Meyer's 1e6 V/m, half near 2e9 V/m.
	if d := 1 - Tap.SaturatedEps(1e6)/Tap.EpsR; d < 0 || d > 1e-6 {
		t.Errorf("saturation at 1 MV/m = %g", d)
	}
	if r := Tap.SaturatedEps(2e9) / Tap.EpsR; r < 0.4 || r > 0.6 {
		t.Errorf("ε(2e9 V/m)/ε_s = %g", r)
	}
	// The nonlinear cell still runs DC electrolysis with the same current
	// (capacitors carry none at DC).
	for _, vr := range []bool{false, true} {
		c.Varactor = vr
		b := circuit.NewBuilder("dc")
		b.VoltageSource("VS", "a", "0", 3)
		n, _ := c.Add(b, "X", "a", "0")
		ckt, err := b.Build()
		if err != nil {
			t.Fatal(err)
		}
		r, err := analysis.OP(ckt, analysis.Options{})
		if err != nil {
			t.Fatal(err)
		}
		rev, _ := r.Element(n.Rev)
		near(t, "3 V electrolysis current", rev.Current, 0.1437, 2e-3)
	}
}

// The aluminium anodic oxide on the inner electrode (the repo's water-cell
// varactor, sparkgap_diodebridge part E): film capacitance εr·ε0·A/(k·Vform).
func TestAnodicOxide(t *testing.T) {
	k := AnodicOxide(140)
	c := Cell{Geom: MeyerExampleI(), Water: Tap, Coat: &k}
	ai, _ := c.Geom.Areas()
	near(t, "film C", c.CoatC(), 9.5*Eps0*ai/(1.4e-9*140), 1e-3)
	// The film is µF where the water is nF: in series the cell is the
	// water capacitor, and nearly all of a fast voltage lies across the
	// water, the reverse of the thick epoxy paint.
	if c.CoatC() < 100*c.WaterC() {
		t.Errorf("film %g F vs water %g F", c.CoatC(), c.WaterC())
	}
}
