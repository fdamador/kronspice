// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"strconv"
	"strings"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/netlist"
)

func num(v float64) string { return strconv.FormatFloat(v, 'g', 7, 64) }

// LinearInductances returns the rod-linked (magnetizing) inductances of
// coils 2 and 9 with the core linear (μr = 1 + Ms/a, open return path as
// the gap g = Nd·ℓ), plus the coupling of the full coils.
func (d Design) LinearInductances() (L2, L9, k float64) {
	p := d.Derive()
	mur := 1 + d.Mat.Ms/d.Mat.A
	perN2 := p.Area / (d.Len/(mu0*mur) + p.Gap/mu0)
	lm2, lm9 := d.N2*d.N2*perN2, d.N9*d.N9*perN2
	L2, L9 = lm2+p.Ls2, lm9+p.Ls9
	k = math.Sqrt(lm2 * lm9 / (L2 * L9))
	return
}

// Netlist is Smith's circuit with the rod replaced by its linear coupled
// coils (the kronspice twin, and the exported schematic). Node names: 1 the
// DC input, c collector, b base, e emitter, x coil 9 / item 5, o output.
func (d Design) Netlist(title string, control ...string) string {
	p := d.Derive()
	L2, L9, k := d.LinearInductances()
	var b strings.Builder
	fmt.Fprintf(&b, "* %s\n", title)
	fmt.Fprintf(&b, "* Donald L. Smith, Magnetic Resonance Power System for Water Systems; rod %s, %.0f x %.1f mm,\n", d.Mat.Name, d.Len*1e3, d.Diam*1e3)
	fmt.Fprintf(&b, "* as linear coupled coils (mu_r = 1 + Ms/a, open return path Nd = %.4f); the magnetoelastic rod is in model.go\n", p.Nd)
	fmt.Fprintf(&b, "V1 1 0 DC %s PWL(0 0 10u %s)\n", num(d.VCC), num(d.VCC)) // DC for .op, PWL ramp for .tran
	if d.Blocking {
		// Blocking oscillator: coil 2 = L2 (collector), coil 9 = L1 (base winding).
		fmt.Fprintf(&b, "L2 1 n2 %s\nR2 n2 c %s\n", num(L2), num(p.R2))
		if d.S9 > 0 {
			fmt.Fprintf(&b, "L9 1 n9 %s\nR9 n9 x %s\n", num(L9), num(p.R9))
		} else {
			fmt.Fprintf(&b, "L9 n9 1 %s\nR9 n9 x %s\n", num(L9), num(p.R9))
		}
		fmt.Fprintf(&b, "K1 L2 L9 %s\n", num(k))
		fmt.Fprintf(&b, "Q3 c b 0 QSMITH\n")
		fmt.Fprintf(&b, "R4 x b %s\n", num(d.R4))
		fmt.Fprintf(&b, "DOUT c o DSCH\n.model DSCH D(IS=%s N=%s)\n", num(DOutIS), num(DOutN))
		fmt.Fprintf(&b, "C10 o 0 %s\nR10LEAK o 0 %s\n", num(d.C10), num(p.Rl10))
		fmt.Fprintf(&b, "RL o 0 %s\n", num(d.RL))
		writeQ(&b, d.Q, "0")
		for _, c := range control {
			fmt.Fprintln(&b, c)
		}
		b.WriteString(".end\n")
		return b.String()
	}
	fmt.Fprintf(&b, "L2 1 n2 %s\nR2 n2 c %s\n", num(L2), num(p.R2))
	if d.S9 > 0 {
		fmt.Fprintf(&b, "L9 e n9 %s\nR9 n9 x %s\n", num(L9), num(p.R9))
	} else {
		fmt.Fprintf(&b, "L9 n9 e %s\nR9 n9 x %s\n", num(L9), num(p.R9))
	}
	fmt.Fprintf(&b, "K1 L2 L9 %s\n", num(k))
	fmt.Fprintf(&b, "Q3 c b e QSMITH\n")
	fmt.Fprintf(&b, "R4 1 b %s\nR6 b 0 %s\n", num(d.R4), num(d.R6))
	fmt.Fprintf(&b, "C5 b x %s\nR5LEAK b x %s\n", num(d.C5), num(p.Rl5))
	if d.RE > 0 {
		fmt.Fprintf(&b, "RE x 0 %s\n", num(d.RE))
	}
	fmt.Fprintf(&b, "C10 c o %s\nR10LEAK c o %s\n", num(d.C10), num(p.Rl10))
	fmt.Fprintf(&b, "RL o 0 %s\n", num(d.RL))
	writeQ(&b, d.Q, "e")
	for _, c := range control {
		fmt.Fprintln(&b, c)
	}
	b.WriteString(".end\n")
	return b.String()
}

func writeQ(b *strings.Builder, q BJT, e string) {
	if q.VEBO > 0 {
		fmt.Fprintf(b, "DZBE b %s DEBO\n.model DEBO D(IS=1e-20 BV=%s IBV=1m)\n", e, num(q.VEBO))
	}
	fmt.Fprintf(b, ".model QSMITH NPN(IS=%s BF=%s BR=%s IKF=%s CJE=%s CJC=%s MJE=0 MJC=0)\n",
		num(q.IS), num(q.BF), num(q.BR), num(q.IKF), num(q.CJE), num(q.CJC))
}

// Circuit builds the twin netlist as a kronspice circuit.
func (d Design) Circuit(control ...string) (*circuit.Circuit, error) {
	deck, err := netlist.ParseString(d.Netlist("don_smith_mrd linear twin", control...))
	if err != nil {
		return nil, err
	}
	return circuit.FromDeck(deck)
}

// TwinCheck runs the design with the core linear and the rod clamped in
// this program and in kronspice, from rest to stop, and returns the largest
// collector-voltage difference over the collector swing, and both ledgers'
// relative residuals.
type TwinCheck struct {
	MaxDiff, Swing         float64
	OwnResidual, KronResid float64
	OwnSource, KronSource  float64
}

func Twin(d Design, stop, dt float64) (TwinCheck, error) {
	var tc TwinCheck
	own, err := Run(d, Options{Stop: stop, Dt: dt, Linear: true, Keep: int(stop/dt) + 1})
	if err != nil {
		return tc, err
	}
	c, err := d.Circuit()
	if err != nil {
		return tc, err
	}
	w, err := analysis.Tran(c, analysis.TranSpec{Step: dt, Stop: stop, MaxStep: dt, UIC: true}, analysis.TranOptions{MaxSteps: 5_000_000})
	if err != nil {
		return tc, err
	}
	vc, _ := w.NodeVoltage("c")
	lo, hi := math.Inf(1), math.Inf(-1)
	for i, t := range own.T {
		v := interp(w.Time, vc, t)
		tc.MaxDiff = math.Max(tc.MaxDiff, math.Abs(v-own.Vc[i]))
		lo, hi = math.Min(lo, own.Vc[i]), math.Max(hi, own.Vc[i])
	}
	tc.Swing = hi - lo
	tc.OwnSource = own.Whole.Source
	tc.OwnResidual = own.Whole.Residual() / own.Whole.Source
	// kronspice's EnergyIn also books the instants when an element (the
	// transistor, the breakdown diode) returns power to the circuit, with
	// the same amount in EnergyOut; the source energy is V1's own
	// ∫v·i dt.
	v1, _ := w.NodeVoltage("1")
	i1, _ := w.ElementCurrent("V1")
	for k := 1; k < len(w.Time); k++ {
		tc.KronSource -= 0.5 * (v1[k]*i1[k] + v1[k-1]*i1[k-1]) * (w.Time[k] - w.Time[k-1])
	}
	tc.KronResid = w.Ledger.IntegrationMismatch / math.Max(w.Ledger.EnergyIn, 1e-30)
	return tc, nil
}

func interp(xs, ys []float64, x float64) float64 {
	if x <= xs[0] {
		return ys[0]
	}
	lo, hi := 0, len(xs)-1
	for hi-lo > 1 {
		m := (lo + hi) / 2
		if xs[m] <= x {
			lo = m
		} else {
			hi = m
		}
	}
	if hi >= len(xs) || xs[hi] == xs[lo] {
		return ys[lo]
	}
	f := (x - xs[lo]) / (xs[hi] - xs[lo])
	return ys[lo] + f*(ys[hi]-ys[lo])
}
