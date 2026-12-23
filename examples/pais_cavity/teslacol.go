// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"encoding/json"
	"fmt"
	"io"
	"math"
	"math/cmplx"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

// A Tesla transformer's secondary as the ship's centre column (user question,
// 2026-12-22), after US 593,138: joined at the bottom to the floor's many
// capacitor plates (user, same day), whose other set is the hull, about a quarter
// wave long, high voltage at the top. The winding is one long charged rod with
// a net current along it, so E is radial, B circles it, and the power passing
// upward between column and hull at height z is V(z,t)·I(z,t) (E×B integrated
// over the gap; Heaviside's result for a coaxial pair).
//
// Winding as a line: C per metre of a cylinder in a cylinder, L per metre of a
// long solenoid in a flux-tight hull plus the axial current's own part (sheath
// helix with β·a ≪ 1; end effects left out). Dimensions, turns and Q declared.

// TeslaColumn is the secondary and its surroundings.
type TeslaColumn struct {
	A, Hull float64 // winding and hull radius [m]
	Len     float64 // winding length [m]
	Turns   float64
	Q       float64 // ωL/R of the winding at its quarter-wave frequency
	VPeak   float64 // highest voltage anywhere on the column [V]
	N       int     // ladder sections

	// Floor plates, interleaved: every second one on the coil, the others on
	// the hull.
	Plates    int
	PlateArea float64 // facing area of one gap [m²]
	PlateGap  float64 // [m]
}

// DefaultTeslaColumn is a 5 m, 1000-turn column in the 2 m hull at 1 MV.
func DefaultTeslaColumn() TeslaColumn {
	return TeslaColumn{A: 0.25, Hull: 2, Len: 5, Turns: 1000, Q: 200, VPeak: 1e6, N: 100, Plates: 24, PlateArea: 1, PlateGap: 0.02}
}

// Line returns L and C per metre, the natural impedance and the wave speed.
func (t TeslaColumn) Line() (l, c, z0, v float64) {
	n := t.Turns / t.Len
	ln := math.Log(t.Hull / t.A)
	c = 2 * math.Pi * pcEps0 / ln
	l = pcMu0*n*n*math.Pi*t.A*t.A*(1-t.A*t.A/(t.Hull*t.Hull)) + pcMu0/(2*math.Pi)*ln
	return l, c, math.Sqrt(l / c), 1 / math.Sqrt(l*c)
}

// CPlates is the plate stack's capacitance, (n − 1)·ε0·A/d [F]; fringing left out.
func (t TeslaColumn) CPlates() float64 {
	return float64(t.Plates-1) * pcEps0 * t.PlateArea / t.PlateGap
}

// Freq is the first resonance [Hz] of the open column in series with the
// plates: Z0·cot(θ) + 1/(ωC) = 0 with θ = ωℓ/v, just above a quarter wave.
func (t TeslaColumn) Freq() float64 {
	_, _, z0, v := t.Line()
	lo, hi := math.Pi/2, math.Pi*(1-1e-9)
	for range 100 {
		th := (lo + hi) / 2
		if z0/math.Tan(th)+t.Len/(th*v*t.CPlates()) > 0 {
			lo = th
		} else {
			hi = th
		}
	}
	return lo * v / (2 * math.Pi * t.Len)
}

// ColumnWave holds the peak phasors at the section midpoints, bottom to top.
type ColumnWave struct {
	F    float64
	Dz   float64
	V, I []complex128

	VPlates float64 // peak voltage across the floor plates [V]
}

// ColumnDrive says where the column is fed and loaded.
type ColumnDrive struct {
	TopLoad  float64 // from the top to the hull [Ω]; 0: open
	FootLoad float64 // between the foot and the plates [Ω]; 0: none
	FromTop  bool    // fed between the top and the hull instead of at the foot
}

// Solve runs the column as a ladder in kronspice at Freq, scaled to VPeak.
// Fed at the foot, the primary's induced voltage is in series there.
func (t TeslaColumn) Solve(d ColumnDrive) (ColumnWave, error) {
	l, c, _, _ := t.Line()
	f := t.Freq()
	dz := t.Len / float64(t.N)
	r := 2 * math.Pi * f * l / t.Q
	b := circuit.NewBuilder("Tesla transformer as the centre column")
	// RB, the plates' leakage (declared), fixes the DC level.
	foot := "n0"
	if !d.FromTop {
		foot = "ft"
		b.Add(circuit.Element{Name: "V1", Kind: circuit.VoltageSource, ACMag: 1}, "n0", foot)
	} else {
		b.Add(circuit.Element{Name: "V1", Kind: circuit.VoltageSource, ACMag: 1}, fmt.Sprintf("n%d", t.N), "0")
	}
	b.Resistor("RF", foot, "pl", math.Max(d.FootLoad, 1e-6))
	b.Capacitor("CB", "pl", "0", t.CPlates())
	b.Resistor("RB", "pl", "0", 1e9)
	for k := 0; k < t.N; k++ {
		a, m, e := fmt.Sprintf("n%d", k), fmt.Sprintf("m%d", k), fmt.Sprintf("n%d", k+1)
		cs := c * dz
		if k == t.N-1 {
			cs /= 2
		}
		b.Resistor(fmt.Sprintf("R%d", k), a, m, r*dz)
		b.Inductor(fmt.Sprintf("L%d", k), m, e, l*dz)
		b.Capacitor(fmt.Sprintf("C%d", k), e, "0", cs)
	}
	if d.TopLoad > 0 {
		b.Resistor("RL", fmt.Sprintf("n%d", t.N), "0", d.TopLoad)
	}
	ck, err := b.Build()
	if err != nil {
		return ColumnWave{}, err
	}
	res, err := analysis.AC(ck, analysis.ACSpec{Variation: "lin", Points: 1, FStart: f, FStop: f}, analysis.Options{})
	if err != nil {
		return ColumnWave{}, err
	}
	w := ColumnWave{F: f, Dz: dz}
	node := func(k int) complex128 {
		v, _ := res.NodeVoltage(fmt.Sprintf("n%d", k))
		return v[0]
	}
	top := 0.0
	for k := 0; k <= t.N; k++ {
		top = math.Max(top, cmplx.Abs(node(k)))
	}
	s := complex(t.VPeak/top, 0)
	vp, _ := res.NodeVoltage("pl")
	w.VPlates = cmplx.Abs(vp[0] * s)
	for k := 0; k < t.N; k++ {
		i, ok := res.ElementCurrent(fmt.Sprintf("L%d", k))
		if !ok {
			return w, fmt.Errorf("no current for L%d", k)
		}
		w.V = append(w.V, s*(node(k)+node(k+1))/2)
		w.I = append(w.I, s*i[0])
	}
	return w, nil
}

// Flow returns, at section k, the mean of the upward power V·I [W] and the
// amplitude of its swing at 2f: the flow runs between mean − swing and
// mean + swing.
func (w ColumnWave) Flow(k int) (mean, swing float64) {
	return real(w.V[k]*cmplx.Conj(w.I[k])) / 2, cmplx.Abs(w.V[k]*w.I[k]) / 2
}

// Momentum returns the mean and swing of G = ∫V·I dz/c² [N·s]; the force on
// the ship is −dG/dt, amplitude 2ω·swing, mean zero.
func (w ColumnWave) Momentum() (mean, swing float64) {
	var osc complex128
	for k := range w.V {
		m, _ := w.Flow(k)
		mean += m * w.Dz
		osc += w.V[k] * w.I[k] / 2 * complex(w.Dz, 0)
	}
	return mean / (pcC * pcC), cmplx.Abs(osc) / (pcC * pcC)
}

type columnCase struct {
	key, name string
	d         ColumnDrive
}

func columnCases(z0 float64) []columnCase {
	return []columnCase{
		{"open", "open top (ordinary Tesla coil, standing wave)", ColumnDrive{}},
		{"matched", "top loaded with the natural impedance (travelling wave)", ColumnDrive{TopLoad: z0}},
		{"partial", "top loaded with ten times the natural impedance (between the two)", ColumnDrive{TopLoad: 10 * z0}},
		{"foot", "load of 1 kΩ at the bottom, primary at the bottom, open top", ColumnDrive{FootLoad: 1e3}},
		{"down", "load of the natural impedance at the bottom, fed from the top", ColumnDrive{FootLoad: z0, FromTop: true}},
	}
}

// topPower is the power [W] in the top load, from the voltage of the last section.
func topPower(w ColumnWave, d ColumnDrive) float64 {
	if d.TopLoad == 0 {
		return 0
	}
	v := cmplx.Abs(w.V[len(w.V)-1])
	return v * v / (2 * d.TopLoad)
}

func writeTeslaCol(out io.Writer) error {
	t := DefaultTeslaColumn()
	l, c, z0, v := t.Line()
	fmt.Fprintf(out, "Tesla transformer as the centre column: %.0f turns on a %.2f m radius, %.0f m tall, hull radius %.0f m\n", t.Turns, t.A, t.Len, t.Hull)
	fmt.Fprintf(out, "  line %.4g mH/m, %.4g pF/m; natural impedance %.4g kΩ; wave speed %.3g m/s; quarter wave at %.4g kHz\n", l*1e3, c*1e12, z0/1e3, v, v/(4*t.Len)/1e3)
	fmt.Fprintf(out, "  floor: %d plates, %.3g m² per gap, %.0f mm apart, %.4g nF = %.4g Ω at the resonance, %.4g kHz\n", t.Plates, t.PlateArea, t.PlateGap*1e3, t.CPlates()*1e9, 1/(2*math.Pi*t.Freq()*t.CPlates()), t.Freq()/1e3)
	for _, r := range columnCases(z0) {
		w, err := t.Solve(r.d)
		if err != nil {
			return err
		}
		mid := t.N / 2
		m, s := w.Flow(mid)
		g, gs := w.Momentum()
		ph := cmplx.Phase(w.V[mid]/w.I[mid]) * 180 / math.Pi
		fmt.Fprintf(out, "\n%s\n", r.name)
		fmt.Fprintf(out, "  current: bottom %.4g A, top %.4g A peak; voltage: bottom %.4g kV, top %.4g kV peak\n", cmplx.Abs(w.I[0]), cmplx.Abs(w.I[t.N-1]), cmplx.Abs(w.V[0])/1e3, cmplx.Abs(w.V[t.N-1])/1e3)
		fmt.Fprintf(out, "  half way up: V and I %.1f° apart; upward power runs from %.4g to %.4g MW, mean %.4g MW\n", ph, (m-s)/1e6, (m+s)/1e6, m/1e6)
		fmt.Fprintf(out, "  on the floor plates: %.4g kV peak, %.3g MV/m in the gaps\n", w.VPlates/1e3, w.VPlates/t.PlateGap/1e6)
		p0, _ := w.Flow(0)
		i0 := cmplx.Abs(w.I[0])
		fmt.Fprintf(out, "  taken by a load at the top %.4g MW, at the foot %.4g MW\n", topPower(w, r.d)/1e6, i0*i0*r.d.FootLoad/2/1e6)
		fmt.Fprintf(out, "  mean power up the column at its foot %.4g MW; force on the ship ±%.3g N at %.4g kHz, mean 0 (steady field momentum %.3g N·s)\n", p0/1e6, 4*math.Pi*w.F*gs, 2*w.F/1e3, g)
	}
	return nil
}

// writeTeslaColJSON writes the diagram's data: V and I phasors per section.
func writeTeslaColJSON(out io.Writer) error {
	t := DefaultTeslaColumn()
	_, _, z0, _ := t.Line()
	doc := map[string]any{}
	for _, r := range columnCases(z0) {
		w, err := t.Solve(r.d)
		if err != nil {
			return err
		}
		pair := func(p []complex128) (a [][2]float64) {
			for _, x := range p {
				a = append(a, [2]float64{real(x), imag(x)})
			}
			return a
		}
		doc[r.key] = map[string]any{"v": pair(w.V), "i": pair(w.I)}
	}
	return json.NewEncoder(out).Encode(doc)
}
