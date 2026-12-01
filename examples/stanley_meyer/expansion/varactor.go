// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"math/cmplx"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

// E2. The water cell as the repo's varactor (user, 2026-11-29: "Use the
// varactor example as much as possible").
//
// examples/sparkgap_diodebridge part E made a varactor with memory from an
// aluminium–water cell: the anodic oxide formed at V_form is about
// 1.4 nm/V thick, so its capacitance goes as 1/V_form and a 1 mH tank
// across it tunes as √V_form. examples/al_cell_pump put the same film in a
// resonant ground pump and found 2f parametric pumping needs a swing
// m = ΔC/C above 2/Q (Mathieu; Kouřil & Vrba §10.2) that the oxide's ≤ 2 %
// never reaches. Here the same film is the inner electrode of Meyer's
// Example I cell (common.AnodicOxide, the "same cell, different plates"
// variant) and Meyer's own resonant charging chokes L1 + L2 are the tank.

// TunePoint is the Al-oxide Meyer cell resonating with Meyer's chokes.
type TunePoint struct {
	Vform     float64
	CellC     float64 // the cell's small-signal capacitance at 1 Hz [F]
	F0, Q     float64 // kronspice AC peak of the cell voltage and its −3 dB Q
	F0Formula float64 // 1/(2π√((L1+L2)·C))
	QFormula  float64 // (1/R)·√(L/C), R = water + chokes + 1 Ω source
}

// Tune sweeps the forming voltage of the Al-oxide Meyer cell in water w,
// with Meyer's chokes (MeyerFig1) in series from a 50 Ω AC source.
func Tune(vform float64, w common.Water) (TunePoint, error) {
	coat := common.AnodicOxide(vform)
	cell := common.Cell{Geom: common.MeyerExampleI(), Water: w, Iface: common.StainlessDefault(), Coat: &coat}
	fc := common.MeyerFig1(cell)
	tp := TunePoint{Vform: vform}
	z := cell.Impedance(1)
	tp.CellC = -1 / (2 * math.Pi * imag(z))
	l := fc.L1 + fc.L2
	tp.F0Formula = 1 / (2 * math.Pi * math.Sqrt(l*tp.CellC))
	tp.QFormula = math.Sqrt(l/tp.CellC) / (cell.WaterR() + fc.R1 + fc.R2 + 1)
	b := circuit.NewBuilder("expansion: Al-oxide Meyer cell with Meyer's chokes")
	b.Add(circuit.Element{Name: "VAC", Kind: circuit.VoltageSource, ACMag: 1}, "src", "0")
	b.Resistor("RSRC", "src", "p", 1)
	b.Resistor("R1", "p", "p1", fc.R1)
	b.Inductor("L1", "p1", "a", fc.L1)
	names, err := cell.Add(b, "WFC", "a", "k")
	if err != nil {
		return tp, err
	}
	b.Resistor("RBM", names.Mid, "0", 1e12)
	b.Inductor("L2", "k", "k1", fc.L2)
	b.Resistor("R2", "k1", "0", fc.R2)
	ckt, err := b.Build()
	if err != nil {
		return tp, err
	}
	res, err := analysis.AC(ckt, analysis.ACSpec{Variation: "dec", Points: 2000, FStart: tp.F0Formula / 30, FStop: tp.F0Formula * 30}, analysis.Options{})
	if err != nil {
		return tp, err
	}
	va, _ := res.NodeVoltage("a")
	vk, _ := res.NodeVoltage("k")
	mag := make([]float64, len(va))
	k := 0
	for i := range va {
		mag[i] = cmplx.Abs(va[i] - vk[i])
		if mag[i] > mag[k] {
			k = i
		}
	}
	tp.F0 = res.Freq[k]
	top := mag[k] / math.Sqrt2
	i1, i2 := k, k
	for i1 > 0 && mag[i1] > top {
		i1--
	}
	for i2 < len(mag)-1 && mag[i2] > top {
		i2++
	}
	if i1 > 0 && i2 < len(mag)-1 {
		tp.Q = tp.F0 / (res.Freq[i2] - res.Freq[i1])
	}
	return tp, nil
}

// Swing is the parametric test of a cell's own varactor.
type Swing struct {
	What      string
	M         float64 // capacitance swing ΔC/C under the declared pump
	Q         float64 // Q of the tank it would pump
	Threshold float64 // 2/Q
}

// DoubleLayerSwing is the Gouy–Chapman–Stern double layer of a bare cell
// pumped ±vp about vb (the electrolysis onset keeps |v| below ~1.2 V per
// pair): m = (C(vb+vp) − C(vb−vp)) / (C(vb+vp) + C(vb−vp)).
func DoubleLayerSwing(w common.Water, vb, vp float64) float64 {
	cell := common.Cell{Geom: common.MeyerExampleI(), Water: w, Iface: common.StainlessDefault(), Varactor: true}
	cur := cell.DoubleLayerCurve()
	capAt := func(v float64) float64 {
		for i := 2; i < len(cur); i += 2 {
			if cur[i] >= v {
				return (cur[i+1] - cur[i-1]) / (cur[i] - cur[i-2])
			}
		}
		return math.NaN()
	}
	c1, c2 := capAt(vb+vp), capAt(vb-vp)
	return (c1 - c2) / (c1 + c2)
}

// BareTankQ is the Q of a bare cell in series with Meyer's chokes:
// (1/R_water)·√(L/C_dl), the water resistance in series with the double
// layers.
func BareTankQ(w common.Water) float64 {
	cell := common.Cell{Geom: common.MeyerExampleI(), Water: w, Iface: common.StainlessDefault()}
	fc := common.MeyerFig1(cell)
	return math.Sqrt((fc.L1+fc.L2)/cell.DoubleLayerC()) / (cell.WaterR() + fc.R1 + fc.R2)
}

// WaterSwing is the Booth dielectric-saturation swing of the water at
// field e: m = (ε(0) − ε(e)) / (ε(0) + ε(e)).
func WaterSwing(w common.Water, e float64) float64 {
	es := w.SaturatedEps(e)
	return (w.EpsR - es) / (w.EpsR + es)
}
