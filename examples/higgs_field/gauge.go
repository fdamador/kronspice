// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"errors"
	"fmt"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/kron"
	"github.com/fdamador/kronspice/solver"
)

// The W, the Z and the photon as three capacitors and three equal inductors.
//
// With each gauge field scaled by its coupling, the Lagrangian of the
// electroweak theory at rest is ½(1/g²)Ẇ_a² + ½(1/g′²)Ḃ² − ½(v²/4)[W₁² + W₂²
// + (W₃ − B)²] (tree level; e.g. PDG review "Electroweak Model and
// Constraints on New Physics"). Read as a circuit with the field as flux:
//
//	W±      capacitor K/g² with an inductor 4/(v²K) to ground (twice)
//	W₃, B   capacitors K/g² and K/g′² joined by the same inductor
//
// The third inductor touches no ground. Its two ends can therefore rise and
// fall together at no cost, and that motion is the photon.

const kHz = 2 * math.Pi * 1e3 // 1 GeV ↔ 1 kHz

// Electroweak holds the circuit values.
type Electroweak struct {
	V        float64 // field strength [GeV]
	CW, CB   float64 // 1/g², 1/g′²
	K        float64 // farads per unit of 1/g²
	MW, MZ   float64 // tree-level masses [GeV]
	Sin2, E2 float64
}

// Predict takes the electric charge (1/α at the Z), v and the Z mass and
// returns everything else at tree level.
func Predict(alphaInv, v, mz float64) Electroweak {
	tot := alphaInv / (4 * math.Pi)     // 1/e² = 1/g² + 1/g′²
	prod := v * v / 4 * tot / (mz * mz) // (1/g²)(1/g′²)
	d := math.Sqrt(tot*tot/4 - prod)    // the smaller root is 1/g²
	w := Electroweak{V: v, CW: tot/2 - d, CB: tot/2 + d, K: 1e-9, MZ: mz, E2: 1 / tot}
	w.MW = v / 2 / math.Sqrt(w.CW)
	w.Sin2 = w.CW / tot
	return w
}

func (w Electroweak) inductor() float64 { return 4 / (w.V * w.V * w.K * kHz * kHz) }

// Build makes the circuit with a unit AC current into the named node.
func (w Electroweak) Build(drive string) (*circuit.Circuit, error) {
	b := circuit.NewBuilder("W, Z and photon")
	l := w.inductor()
	b.Capacitor("CW1", "w1", "0", w.CW*w.K).Inductor("LW1", "w1", "0", l)
	b.Capacitor("CW2", "w2", "0", w.CW*w.K).Inductor("LW2", "w2", "0", l)
	b.Capacitor("CW3", "w3", "0", w.CW*w.K).Inductor("LW3", "w3", "b", l)
	b.Capacitor("CB", "b", "0", w.CB*w.K)
	b.Resistor("RDC", "b", "0", 1e9) // gives the operating point a DC path
	b.Add(circuit.Element{Name: "IS", Kind: circuit.CurrentSource, ACMag: 1}, "0", drive)
	return b.BuildTransient()
}

// susceptance is Im(I/V) at the driven node.
func susceptance(c *circuit.Circuit, node string, f []float64) ([]float64, error) {
	out := make([]float64, len(f))
	if len(f) > 1 {
		r, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: len(f), FStart: f[0], FStop: f[len(f)-1]}, analysis.Options{})
		if err != nil {
			return nil, err
		}
		v, _ := r.NodeVoltage(node)
		for i := range v {
			out[i] = imag(1 / v[i])
		}
		return out, nil
	}
	r, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 1, FStart: f[0], FStop: f[0]}, analysis.Options{})
	if err != nil {
		return nil, err
	}
	v, _ := r.NodeVoltage(node)
	out[0] = imag(1 / v[0])
	return out, nil
}

// Resonances scans [lo, hi] and returns every resonance seen from node: the
// susceptance of a lossless network only rises (Foster), so an upward sign
// change is a resonance and a downward one a pole of the admittance.
func Resonances(c *circuit.Circuit, node string, lo, hi float64, n int) ([]float64, error) {
	f := make([]float64, n)
	for i := range f {
		f[i] = lo + (hi-lo)*float64(i)/float64(n-1)
	}
	b, err := susceptance(c, node, f)
	if err != nil {
		return nil, err
	}
	var out []float64
	for i := 1; i < n; i++ {
		if !(b[i-1] < 0 && b[i] >= 0) {
			continue
		}
		x, y := f[i-1], f[i]
		for k := 0; k < 60 && y-x > 1e-13*y; k++ {
			m := (x + y) / 2
			s, err := susceptance(c, node, []float64{m})
			if errors.Is(err, solver.ErrSingularMatrix) {
				x, y = m, m // a lossless circuit driven exactly at its resonance
				break
			}
			if err != nil {
				return nil, err
			}
			if s[0] < 0 {
				x = m
			} else {
				y = m
			}
		}
		out = append(out, (x+y)/2)
	}
	return out, nil
}

// --- the free motion absorbed ---------------------------------------------

// Chain is the valley field and the electromagnetic field along a line of N
// cells, linear (small waves). The phase of the field is the flux of the
// "a" rail: inductors L (its stiffness) between neighbours, C0 from each
// node to the "b" rail, whose voltage is the electric potential and whose
// link capacitors CL hold the electric field. Lattice dispersion, with
// s² = 4 sin²(k/2):
//
//	b rail grounded (no electric field):  ω² = s²/(L·C0)
//	b rail free:                          ω² = s²/(L·C0) + 1/(L·CL)
//
// The transverse wave is an ordinary LC line with a shunt inductor Ls to
// ground for the charged field's current: ω² = s²/(L·C0) + 1/(Ls·C0).
// Equal masses need L·CL = Ls·C0: one massive particle, three directions.
type Chain struct {
	N        int
	L, C0, M float64 // M: mass as a rate [rad/s]
}

type Wave int

const (
	Goldstone    Wave = iota // valley field alone
	Photon                   // light alone
	Longitudinal             // valley field with the electric field switched in
	Transverse               // light inside the settled field
)

func (w Wave) String() string {
	return [...]string{"valley motion alone", "light alone", "valley motion + electric field", "light in the settled field"}[w]
}

func (w Wave) Massive() bool { return w == Longitudinal || w == Transverse }

func (c Chain) Build(w Wave) (*circuit.Circuit, error) {
	b := circuit.NewBuilder(w.String())
	for i := 0; i < c.N; i++ {
		id := fmt.Sprint(i)
		a, r := "a"+id, "0"
		if w == Longitudinal {
			r = "b" + id
			b.Resistor("RB"+id, r, "0", 1e9)
			if i+1 < c.N {
				b.Capacitor("CL"+id, r, fmt.Sprint("b", i+1), 1/(c.L*c.M*c.M))
			}
		}
		b.Capacitor("C"+id, a, r, c.C0)
		if i+1 < c.N {
			b.Inductor("L"+id, a, fmt.Sprint("a", i+1), c.L)
		}
		if w == Transverse {
			// 1 µΩ in series: at DC the inductors alone are a loop of shorts.
			b.Inductor("LS"+id, a, "g"+id, 1/(c.C0*c.M*c.M))
			b.Resistor("RS"+id, "g"+id, "0", 1e-6)
		}
	}
	b.Resistor("RA", "a0", "0", 1e9)
	b.Add(circuit.Element{Name: "IS", Kind: circuit.CurrentSource, ACMag: 1}, "0", "a0")
	return b.BuildTransient()
}

// Exact is the frequency [Hz] of standing wave m (k = mπ/N, free ends).
func (c Chain) Exact(w Wave, m int) float64 {
	s := 2 * math.Sin(math.Pi*float64(m)/float64(2*c.N))
	w2 := s * s / (c.L * c.C0)
	if w.Massive() {
		w2 += c.M * c.M
	}
	return math.Sqrt(w2) / (2 * math.Pi)
}

// KronCheck solves the chain at the given frequencies in Kron's node-pair
// frame and returns the largest relative difference from MNA.
func KronCheck(c *circuit.Circuit, f []float64) (float64, error) {
	k, err := kron.AC(c, f, kron.NodeForm)
	if err != nil {
		return 0, err
	}
	worst := 0.0
	for i, x := range f {
		m, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 1, FStart: x, FStop: x}, analysis.Options{})
		if err != nil {
			return 0, err
		}
		var num, den float64
		for n := 1; n < len(m.V); n++ {
			d := m.V[n][0] - k.V[n][i]
			num = math.Max(num, math.Hypot(real(d), imag(d)))
			den = math.Max(den, math.Hypot(real(m.V[n][0]), imag(m.V[n][0])))
		}
		worst = math.Max(worst, num/den)
	}
	return worst, nil
}
