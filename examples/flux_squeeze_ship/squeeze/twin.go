// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package squeeze

import (
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

// Thin picks up to n points of a run up to its peak field.
func (r Result) Thin(n int) []Point {
	k := 0
	for k < len(r.Points)-1 && r.Points[k].T < r.Peak.T {
		k++
	}
	ps := r.Points[:k+1]
	if len(ps) <= n {
		return ps
	}
	out := make([]Point, 0, n)
	for j := 0; j < n; j++ {
		out = append(out, ps[j*(len(ps)-1)/(n-1)])
	}
	return out
}

// Twin is the squeeze as Kron would draw it: two windings whose
// inductances both depend on one moving coordinate, the shell radius R.
// Axial mesh: bank, leads, L(R) and the shell's resistance. Circling mesh:
// the shell as a one-turn coil L2 = µ0πR²/l whose current holds the trapped
// field. The path R(t) and the two resistive voltages come from the run;
// kronspice solves the currents.
func (t Tube) Twin(ps []Point) (*circuit.Circuit, error) {
	b := circuit.NewBuilder("Spark-driven plasma flux compression")
	L0, L20 := t.L(t.R0)-t.Le, Mu0*math.Pi*t.R0*t.R0/t.Len
	var s1, s2, v1, v2 []float64
	last := -1.
	for _, p := range ps {
		if p.T <= last {
			continue
		}
		last = p.T
		s1 = append(s1, p.T, (t.L(p.R)-t.Le)/L0)
		s2 = append(s2, p.T, p.R*p.R/(t.R0*t.R0))
		v1 = append(v1, p.T, p.I*p.Rp)
		v2 = append(v2, p.T, 2*math.Pi*p.R*p.Eta/p.Delta*(p.B-t.B0)/Mu0)
	}
	w := func(a []float64) circuit.Waveform { return circuit.Waveform{Kind: circuit.WavePWL, Args: a} }
	b.CapacitorIC("CBANK", "a", "0", t.C, t.V0).InductorIC("LLEAD", "a", "b", t.Le, 0).Resistor("RLEAD", "b", "c", t.Re)
	b.VaryingInductor("LAXIAL", "c", "d", L0, w(s1)).VoltageWave("VSHELL", "d", "0", w(v1))
	b.Add(circuit.Element{Name: "LCIRC", Kind: circuit.NonlinearInductor, Value: L20, IC: t.B0 * t.Len / Mu0, HasIC: true, Scale: w(s2)}, "0", "e")
	b.VoltageWave("VLEAK", "e", "0", w(v2))
	return b.BuildTransient()
}

// RunTwin returns the engine's bank current and trapped field at the peak.
func (t Tube) RunTwin(r Result) (I, B float64, err error) {
	c, err := t.Twin(r.Thin(1 << 30))
	if err != nil {
		return
	}
	T := r.Peak.T
	wf, err := analysis.Tran(c, analysis.TranSpec{Step: T / 4000, Stop: T, MaxStep: T / 4000, UIC: true},
		analysis.TranOptions{Options: analysis.Options{RelTol: 1e-6}})
	if err != nil {
		return
	}
	i1, _ := wf.ElementCurrent("LAXIAL")
	i2, _ := wf.ElementCurrent("LCIRC")
	return i1[len(i1)-1], i2[len(i2)-1] * Mu0 / t.Len, nil
}

// CoreTurns is the pickup's number of turns, so that its capacitor is the one
// that tunes the primary.
func (t Tube) CoreTurns(cp float64) float64 { return math.Sqrt(t.Core.C / cp) }

// CoreTwin is the pickup as a circuit for the engine: shell and pickup are two
// coaxial one-turn coils whose mutual inductance is the pickup's own Lc, so
// they form a T with L2(R) − Lc in the shell's arm and Lc shared. The path
// R(t) and the leak voltage come from the run.
func (t Tube) CoreTwin(ps []Point) (*circuit.Circuit, error) {
	lc := t.CoreL(t.Core.R)
	l2 := func(R float64) float64 { return Mu0*math.Pi*R*R/t.Len - lc }
	var s, v []float64
	last := -1.
	for _, p := range ps {
		if p.T <= last {
			continue
		}
		last = p.T
		s = append(s, p.T, l2(p.R)/l2(t.R0))
		v = append(v, p.T, -2*math.Pi*p.R*p.Eta/p.Delta*(p.B-t.B0)/Mu0)
	}
	i0 := t.B0 * t.Len / Mu0
	w := func(a []float64) circuit.Waveform { return circuit.Waveform{Kind: circuit.WavePWL, Args: a} }
	b := circuit.NewBuilder("Pickup coil on the axis of the squeezed tube")
	b.VoltageWave("VLEAK", "a", "0", w(v))
	b.Add(circuit.Element{Name: "LSHELL", Kind: circuit.NonlinearInductor, Value: l2(t.R0), IC: i0, HasIC: true, Scale: w(s)}, "a", "b")
	b.InductorIC("LPICK", "b", "0", lc, i0)
	b.Model("rect", "d", map[string]float64{"is": 1e-6, "n": 1})
	b.Diode("DR", "b", "c", "rect").Resistor("RCU", "c", "d", t.Core.Res).CapacitorIC("CPICK", "d", "0", t.Core.C, 0)
	return b.BuildTransient()
}

// RunCoreTwin returns the engine's energy in the pickup's capacitor.
func (t Tube) RunCoreTwin(r Result) (float64, error) {
	c, err := t.CoreTwin(r.Points)
	if err != nil {
		return 0, err
	}
	T := r.Points[len(r.Points)-1].T
	w, err := analysis.Tran(c, analysis.TranSpec{Step: T / 4000, Stop: T, MaxStep: T / 4000, UIC: true},
		analysis.TranOptions{Options: analysis.Options{RelTol: 1e-6}})
	if err != nil {
		return 0, err
	}
	d, _ := w.NodeVoltage("d")
	v := d[len(d)-1]
	return .5 * t.Core.C * v * v, nil
}
