// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package em

import (
	"errors"
	"math"
	"testing"
)

func TestHelixBessel(t *testing.T) {
	// Reference values (A&S Table 9.8; scipy.special.iv/kv).
	cases := []struct{ x, i0, i1, k0, k1 float64 }{
		{0.5, 1.0634833707413236, 0.25789430539089636, 0.9244190712276659, 1.6564411200033007},
		{1, 1.2660658777520082, 0.5651591039924851, 0.42102443824070834, 0.6019072301972346},
		{3, 4.880792585865024, 3.953370217402609, 0.03473950438627925, 0.04015643112819418},
		{6, 67.23440697647798, 61.34193677764024, 0.0012439943280131223, 0.0013439197177355814},
	}
	for _, c := range cases {
		for _, p := range [][2]float64{{besselI0(c.x), c.i0}, {besselI1(c.x), c.i1}, {besselK0(c.x), c.k0}, {besselK1(c.x), c.k1}} {
			if e := math.Abs(p[0]/p[1] - 1); e > 3e-7 {
				t.Errorf("x = %g: %.10g vs %.10g (%.2g)", c.x, p[0], p[1], e)
			}
		}
	}
}

// TestHelixNagaoka: Knight's W82W against the exact Lorenz/Nagaoka form.
func TestHelixNagaoka(t *testing.T) {
	for _, lod := range []float64{0.1, 0.5, 1, 3, 10, 40} {
		R, l := 0.5, lod
		exact := Nagaoka(R, l, 1) / (Mu0 * math.Pi * R * R / l)
		if e := math.Abs(NagaokaWeaver(1/lod)/exact - 1); e > 2.5e-5 {
			t.Errorf("ℓ/D %g: W82W %.8g, exact %.8g (%.2g)", lod, NagaokaWeaver(1/lod), exact, e)
		}
	}
}

// TestHelixKnightPTFE reproduces Knight's worked example (§11 p. 96):
// PTFE core, ℓ/D = 3.08 → v_hx(nom)/c = 1.169, f0 = 17.98 MHz (measured
// 17.939 MHz).
func TestHelixKnightPTFE(t *testing.T) {
	h := Helix{Length: 0.2181, Diameter: 0.0708, Turns: 43.8, EpsInner: 2.1}
	vf, err := h.VelocityFactor()
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(vf-1.169) > 0.0006 {
		t.Errorf("VF %.5g, Knight 1.169", vf)
	}
	if w := h.WireLength(); math.Abs(w-9.745) > 0.002 {
		t.Errorf("wire length %.5g m, Knight 9.745", w)
	}
	f0, _ := h.SelfResonance(false)
	if math.Abs(f0/17.98e6-1) > 1e-3 {
		t.Errorf("SRF %.5g MHz, Knight 17.98", f0/1e6)
	}
	if e := math.Abs(f0/17.939e6 - 1); e > 0.005 {
		t.Errorf("SRF %.5g MHz vs measured 17.939 (%.2g)", f0/1e6, e)
	}
	fg, _ := h.SelfResonance(true)
	if fg != f0/2 {
		t.Errorf("grounded SRF %g, want half of %g", fg, f0)
	}
	cl, _ := h.SelfCapacitance()
	t.Logf("PTFE coil: VF %.5g (Knight 1.169), SRF %.5g MHz (Knight 17.98, measured 17.939), C_L %.3g pF, Medhurst %.3g pF",
		vf, f0/1e6, cl*1e12, h.MedhurstCapacitance()*1e12)
}

// TestHelixTrends: air-cored free coils go superluminal as they lengthen
// (Drude 1902, Knight §1.2), a dielectric former or medium slows them, and
// bad inputs are refused.
func TestHelixTrends(t *testing.T) {
	prev := 0.0
	for _, lod := range []float64{0.1, 0.5, 1, 2, 4, 8} {
		vf := KnightVF(lod, 1, 1)
		if vf < prev {
			t.Errorf("ℓ/D %g: VF %.4g fell from %.4g", lod, vf, prev)
		}
		prev = vf
		t.Logf("air core ℓ/D %4g: v_hx(nom)/c = %.4g", lod, vf)
	}
	if v := KnightVF(0.1, 1, 1); v > 1 {
		t.Errorf("short coil VF %.4g, Drude's short coils are below c", v)
	}
	if v := KnightVF(8, 1, 1); v < 1.3 || v > 2.2 {
		t.Errorf("long coil VF %.4g, Drude/Pettit 1.3–2", v)
	}
	if KnightVF(3, 2.1, 1) >= KnightVF(3, 1, 1) || KnightVF(3, 1, 2.0) >= KnightVF(3, 1, 1) {
		t.Error("dielectric does not slow the helical wave")
	}
	for _, h := range []Helix{{}, {Length: 1, Diameter: -1, Turns: 3}, {Length: 1, Diameter: 1, Turns: 3, EpsInner: 0.5}} {
		if _, err := h.VelocityFactor(); !errors.Is(err, ErrHelixGeometry) {
			t.Errorf("%+v: err %v", h, err)
		}
	}
}
