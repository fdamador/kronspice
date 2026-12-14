// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"strings"
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/internal/export"
)

// demo is the hand design of main's twin check: 24 V, power NPN, coil 9
// opposing, Terfenol-D rod 100 × 12 mm; re = 0 is Smith's drawing.
func demo(m Material, re float64) Design {
	d := DesignFrom([]float64{24, 1e3, 1e3, 10e-6, 0.22e-6, 100, 300, 100, 1e-3, 1e-3, 0.1, 0.012, 0.5e-3, 2, 2, 10, 1, 4, 100}, m)
	d.RE = re
	return d
}

// One potential gives both constitutive laws: B = −∂Φ/∂Hm and σ = ∂Φ/∂ε
// with Φ = U − Hm·B (examples/magnetostrictive_transformer).
func TestPotential(t *testing.T) {
	for _, m := range []Material{Terfenol, Samfenol, Nickel, CobaltFerrite} {
		phi := func(h, e float64) float64 { B, _, U := m.state(h, e); return U - h*B }
		for _, h := range []float64{-2 * m.A, -0.3 * m.A, 0.1 * m.A, 0.7 * m.A, 3 * m.A} {
			for _, e := range []float64{-m.LambdaM, 0, 0.5 * m.LambdaM} {
				B, sig, _ := m.state(h, e)
				dh, de := 1e-5*m.A, 1e-9
				bn := -(phi(h+dh, e) - phi(h-dh, e)) / (2 * dh)
				sn := (phi(h, e+de) - phi(h, e-de)) / (2 * de)
				if math.Abs(bn-B) > 1e-6*math.Max(math.Abs(B), 1e-3) {
					t.Errorf("%s H %.3g ε %.3g: B %.9g, −∂Φ/∂Hm %.9g", m.Name, h, e, B, bn)
				}
				if math.Abs(sn-sig) > 1e-5*math.Max(math.Abs(sig), 1e3) {
					t.Errorf("%s H %.3g ε %.3g: σ %.9g, ∂Φ/∂ε %.9g", m.Name, h, e, sig, sn)
				}
			}
		}
	}
}

// Every declared material is stable: coupling k < 1 at any bias.
func TestCoupling(t *testing.T) {
	for _, m := range []Material{Terfenol, Samfenol, Nickel, CobaltFerrite} {
		for _, f := range []float64{0.05, 0.3, 0.66, 1, 2} {
			if _, _, k2 := m.Small(f * m.A); !(k2 >= 0 && k2 < 1) {
				t.Errorf("%s at %.2g·a: k² = %.3g", m.Name, f, k2)
			}
		}
	}
}

// The ledger closes over a run from rest, and the static Earth field does
// no net work over the steady window.
func TestLedger(t *testing.T) {
	for _, m := range []Material{Terfenol, Samfenol} {
		for _, re := range []float64{0, 100} {
			r, err := Run(demo(m, re), Options{Stop: 6e-3, Earth: true})
			if err != nil {
				t.Fatalf("%s RE %g: %v", m.Name, re, err)
			}
			if f := math.Abs(r.Whole.Residual()) / r.Whole.Source; f > 1e-3 {
				t.Errorf("%s RE %g: whole-run residual %.2e of the inflow", m.Name, re, f)
			}
			if f := math.Abs(r.Window.Residual()) / r.Window.Source; f > 1e-3 {
				t.Errorf("%s RE %g: window residual %.2e of the inflow", m.Name, re, f)
			}
			// The static field's work is A·ℓ·H_E·ΔB: a state function,
			// no net supply over a run (to the quadrature of dB/dt).
			p := r.D.Derive()
			if w := p.Area * r.D.Len * HEarth * (r.B[len(r.B)-1] - r.B0); math.Abs(r.Whole.Earth-w) > 1e-5*r.Whole.Source {
				t.Errorf("%s RE %g: Earth-field work %.4g J, A·ℓ·H_E·ΔB %.4g J", m.Name, re, r.Whole.Earth, w)
			}
		}
	}
}

// The electrical twin: this program with the core linear and the rod
// clamped against kronspice on the same netlist.
func TestTwin(t *testing.T) {
	for _, re := range []float64{0, 100} {
		tc, err := Twin(demo(Terfenol, re), 2e-3, 0.05e-6)
		if err != nil {
			t.Fatal(err)
		}
		if tc.MaxDiff > 0.01*tc.Swing {
			t.Errorf("RE %g: max |Δv_c| %.4g V of a %.4g V swing", re, tc.MaxDiff, tc.Swing)
		}
		if math.Abs(tc.OwnSource-tc.KronSource) > 1e-3*tc.KronSource {
			t.Errorf("RE %g: source energy %.6g J vs kronspice %.6g J", re, tc.OwnSource, tc.KronSource)
		}
	}
}

// As drawn (no emitter return), the emitter's DC path ends on the base
// through item 5, so the steady emitter current averages to zero and the
// collector carries no steady AC; with RE it oscillates.
func TestVariantA(t *testing.T) {
	r, err := Run(demo(Terfenol, 0), Options{Stop: 15e-3, Earth: true})
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(r.IeMean) > 1e-4 {
		t.Errorf("variant A: window mean emitter current %.3g A, want ≈ 0", r.IeMean)
	}
	if r.VcAC > 0.01*r.D.VCC {
		t.Errorf("variant A: collector AC %.3g V rms, want none", r.VcAC)
	}
	rb, err := Run(demo(Terfenol, 100), Options{Stop: 15e-3, Earth: true})
	if err != nil {
		t.Fatal(err)
	}
	if rb.VcAC < 0.1*rb.D.VCC || rb.Freq <= 0 {
		t.Errorf("variant B: collector AC %.3g V rms at %.3g Hz, want a sustained oscillation", rb.VcAC, rb.Freq)
	}
}

// Netlists, KiCad schematics and results sheets of the twin circuits
// (KRONSPICE_EXPORT=1 writes them to export/).
func TestExport(t *testing.T) {
	var items []export.Item
	for _, v := range []struct {
		name string
		m    Material
		re   float64
	}{
		{"don_smith_mrd_A_terfenol", Terfenol, 0},
		{"don_smith_mrd_B_terfenol", Terfenol, 100},
		{"don_smith_mrd_B_samfenol", Samfenol, 100},
	} {
		d := demo(v.m, v.re)
		items = append(items, export.Item{
			Name:    v.name,
			Build:   func() (*circuit.Circuit, error) { return d.Circuit() },
			Control: []string{".tran 0.2u 2m uic"},
		})
	}
	// The evolved variant-B designs of the committed run, as linear twins.
	ds, err := readDesigns("viz/data/summary.json")
	if err != nil {
		t.Fatal(err)
	}
	for _, d := range ds {
		items = append(items, export.Item{
			Name:    "don_smith_mrd_B_" + strings.ToLower(strings.FieldsFunc(d.Mat.Name, func(r rune) bool { return r == '-' || r == ' ' })[0]) + "_evolved",
			Build:   func() (*circuit.Circuit, error) { return d.Circuit() },
			Control: []string{".tran 0.2u 2m uic"},
		})
	}
	export.Test(t, "export", items...)
}

// The Earth electric link is a Norton source (E·h open, J·A short): its
// inflow never exceeds the matched-load bound E·h·J·A/4, and the ledger
// still closes with it on.
func TestEarthElectric(t *testing.T) {
	for _, node := range []int{1, 2, 3, 4} {
		d := demo(Terfenol, 100)
		d.EH, d.EA, d.ENode = 30, 10, node
		r, err := Run(d, Options{Stop: 6e-3, Earth: true, EarthE: true})
		if err != nil {
			t.Fatalf("node %d: %v", node, err)
		}
		if f := math.Abs(r.Whole.Residual()) / r.Whole.Source; f > 1e-3 {
			t.Errorf("node %d: residual %.2e of the inflow", node, f)
		}
		bound := EFair * d.EH * JAir * d.EA / 4 * 6e-3
		if r.Whole.EarthE > bound*(1+1e-9) {
			t.Errorf("node %d: Earth electric inflow %.4g J above the Norton bound %.4g J", node, r.Whole.EarthE, bound)
		}
		off, err := Run(d, Options{Stop: 6e-3, Earth: true})
		if err != nil {
			t.Fatal(err)
		}
		if off.Whole.EarthE != 0 {
			t.Errorf("node %d: link off but %.3g J booked", node, off.Whole.EarthE)
		}
	}
}

// NdFeB end magnets are a static MMF: they magnetize the rod far beyond
// the Earth's field, the ledger closes, and their work is A·F·ΔB (a
// state function, no net supply).
func TestMagnets(t *testing.T) {
	d := demo(Terfenol, 100)
	d.TMag = 3e-3
	r, err := Run(d, Options{Stop: 6e-3, Earth: true})
	if err != nil {
		t.Fatal(err)
	}
	if f := math.Abs(r.Whole.Residual()) / r.Whole.Source; f > 1e-3 {
		t.Errorf("residual %.2e of the inflow", f)
	}
	fm, _ := d.magnets()
	p := d.Derive()
	if w := p.Area * fm * (r.B[len(r.B)-1] - r.B0); math.Abs(r.Whole.Magnets-w) > 1e-3*r.Whole.Source { // trapezoid quadrature of the BDF2 dB/dt over the oscillation
		t.Errorf("magnets' work %.4g J, A·F·ΔB %.4g J", r.Whole.Magnets, w)
	}
	off, err := Run(demo(Terfenol, 100), Options{Stop: 6e-3, Earth: true})
	if err != nil {
		t.Fatal(err)
	}
	if r.B0 < 100*off.B0 {
		t.Errorf("rest flux density with magnets %.4g T, without %.4g T", r.B0, off.B0)
	}
	t.Logf("rest B: %.4g T with 2×3 mm NdFeB, %.4g T with the Earth only; magnets %.4g J vs %.4g J of %.4g J in", r.B0, off.B0, r.Whole.Magnets, p.Area*fm*(r.B[len(r.B)-1]-r.B0), r.Whole.Source)
}

// Bucking end magnets: a single-flux rod cancels them; the two-half rod
// holds its halves at opposite flux, the flux leaving at the middle, and
// the ledger closes with the magnets' work A·(F_t·ΔB1 + F_b·ΔB2).
func TestBucking(t *testing.T) {
	d := demo(Terfenol, 100)
	d.TMag, d.MagSign = 3e-3, -1
	one, err := Run(d, Options{Stop: 6e-3})
	if err != nil {
		t.Fatal(err)
	}
	if one.B0 != 0 || one.B02 != 0 {
		t.Errorf("single-flux rod with bucking magnets: rest B %.3g, %.3g T (want 0)", one.B0, one.B02)
	}
	for _, sg := range []float64{1, -1} {
		d.Split, d.MagSign = true, sg
		r, err := Run(d, Options{Stop: 6e-3, Earth: true})
		if err != nil {
			t.Fatalf("sign %g: %v", sg, err)
		}
		if f := math.Abs(r.Whole.Residual()) / r.Whole.Source; f > 1e-3 {
			t.Errorf("sign %g: residual %.2e of the inflow", sg, f)
		}
		// the Earth's field adds to both halves, so the bucking pair is not quite symmetric
		if sg < 0 && !(r.B0 > 0.1 && r.B02 < -0.1 && math.Abs(r.B0+r.B02) < 1e-2*r.B0) {
			t.Errorf("bucking: rest B %.4g T (upper), %.4g T (lower)", r.B0, r.B02)
		}
		if sg > 0 && math.Abs(r.B0-r.B02) > 1e-6*r.B0 {
			t.Errorf("aiding: rest B %.4g, %.4g T (want equal)", r.B0, r.B02)
		}
		ft, fb, _, _ := d.mmfs(d.Derive())
		p := d.Derive()
		w := p.Area * (ft*(r.B[len(r.B)-1]-r.B0) + fb*(r.B2[len(r.B2)-1]-r.B02))
		if math.Abs(r.Whole.Magnets-w) > 1e-3*r.Whole.Source {
			t.Errorf("sign %g: magnets' work %.4g J, A·ΣF·ΔB %.4g J", sg, r.Whole.Magnets, w)
		}
		t.Logf("sign %+g: rest B %.4g / %.4g T, peak |M|/Ms %.3f, P_in %.4g W", sg, r.B0, r.B02, r.MpkOverMs, r.PIn)
	}
}

// Variant C (blocking oscillator): this program against kronspice on the
// linear twin, and the circuit oscillates on the magnetoelastic rod with
// the ledger closed.
func TestBlocking(t *testing.T) {
	d := DesignFrom([]float64{3, 470, 1e3, 10e-6, 10e-6, 100, 200, 100, 0.5e-3, 0.3e-3, 0.06, 0.01, 0.5e-3, 2, 2, 10, 1, 4, 0}, Terfenol)
	d.Blocking = true
	tc, err := Twin(d, 0.3e-3, 0.005e-6)
	if err != nil {
		t.Fatal(err)
	}
	if tc.MaxDiff > 0.02*tc.Swing {
		t.Errorf("twin: max |Δv_c| %.4g V of a %.4g V swing", tc.MaxDiff, tc.Swing)
	}
	if math.Abs(tc.OwnSource-tc.KronSource) > 2e-3*tc.KronSource {
		t.Errorf("twin: source energy %.6g J vs kronspice %.6g J", tc.OwnSource, tc.KronSource)
	}
	t.Logf("twin: max |Δv_c| %.4g V of %.4g V, source %.6g vs %.6g J", tc.MaxDiff, tc.Swing, tc.OwnSource, tc.KronSource)
	r, err := Run(d, Options{Stop: 10e-3, Earth: true, EarthE: true})
	if err != nil {
		t.Fatal(err)
	}
	if r.Freq <= 0 || r.VcAC < 0.1*d.VCC {
		t.Errorf("no oscillation: f %.4g Hz, collector AC %.4g V", r.Freq, r.VcAC)
	}
	if f := math.Abs(r.Whole.Residual()) / r.Whole.Source; f > 1e-3 {
		t.Errorf("residual %.2e of the inflow", f)
	}
}

// TestStudyCache: a finished study is cached and read back unchanged, and
// the search's checkpoint lets a rerun skip it.
func TestStudyCache(t *testing.T) {
	dir := t.TempDir()
	a, err := study(Terfenol, "A", 4, 2, 1, dir, nil)
	if err != nil {
		t.Fatal(err)
	}
	b, err := study(Terfenol, "A", 4, 2, 1, dir, nil)
	if err != nil {
		t.Fatal(err)
	}
	if a.Fitness != b.Fitness || a.Res.POut != b.Res.POut || len(a.Res.T) != len(b.Res.T) || a.Design.VCC != b.Design.VCC {
		t.Fatalf("cached study differs: fitness %g vs %g", a.Fitness, b.Fitness)
	}
}
