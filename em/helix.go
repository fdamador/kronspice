// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package em

import (
	"errors"
	"fmt"
	"math"
)

// Helical transmission-line model of a single-layer solenoid (CLAUDE.md
// §3e): D. W. Knight, "The self-resonance and self-capacitance of solenoid
// coils: applicable theory, models and calculation methods", v1.00, 2016,
// DOI 10.13140/RG.2.1.1472.0887 (reference/self-res.pdf).
//
// Knight treats the coil as a helical line (HTL) terminated at each end by
// its axial-field and fringe-field capacitances (the HTL'//CEF model, §11).
// Its inputs are the length/diameter ratio ℓ/D, the permittivity εi of a
// solid coil former and εx of the medium outside (1 in air; a liquid from
// fluid/media.go for a coil immersed in it). It returns the nominal helical
// velocity factor v_hx(nom)/c of a free coil (no connections) at its first
// self-resonance, so that
//
//	f0 = v_hx(nom) / (2 ℓ_w)        (ℓ_w the conductor length)
//
// and a coil with one end on a ground plane resonates at about half that
// (Knight §13 point 1; λ/4 instead of λ/2). The SRF is an upper limit:
// ball electrodes, leads and tubular formers change it (§11, p. 96).
//
// The calculation, §11 pp. 95–97 (equation numbers are Knight's):
//
//	(11.16–17)  x = π(D/ℓ)/2 + 0.117·exp(−22·exp(−0.75 ℓ/D))
//	            k_L = Nagaoka's coefficient (Wheeler 1982 / Weaver, ±21 ppm)
//	(11.18)     εrad = (εx/2)[1 + k_L + (εi/εx)(1 − k_L)]
//	(11.19)     v_hx/c = W(x)/√εrad,  W(x) = √(I0K0/(I1K1)) (Ollendorff, 1.5)
//	(11.22)     C_FF/D = 2ε0εrad / (1 + ln(1 + ℓ/D))
//	(11.21)     C_AF/D = ε0(εi + εx) / arccosh(1.015 + (ℓ/D)²)
//	(11.20)     R0 tanψ = (1/√εrad)(Z0/2π)√(2 K1 I1 K0 I0)
//	(11.13–14)  a = π/(2 v_hx/c),  b = (ℓ/D)/(c π (C_FF/D + C_AF/D) R0 tanψ),
//	            solve y = (1/a)·arctan(b/y) by Newton; v_hx(nom)/c = y.
//
// Validation (helix_test.go): Knight's PTFE-cored coil (ℓ = 218.1 mm,
// D = 70.8 mm, 43.8 turns, εi = 2.1) gives 1.169 and f0 = 17.98 MHz against
// the measured 17.939 MHz; free coils in air reproduce the superluminal
// nominal velocity of Drude's data (up to about 2c for long coils, below c
// for short ones) and grounding halves the SRF.
//
// Turn-to-turn capacitance theories have no predictive power for
// single-layer solenoids (Knight §6, §13 point 8); the self-capacitance
// here is Knight's DAE formula (§5, function CLDAE), the in-circuit value
// that reproduces the coil's low-frequency reactance near resonance, and
// Medhurst's formula (§3) is kept for comparison only.

// ErrHelixGeometry reports a coil outside the helical model's inputs.
var ErrHelixGeometry = errors.New("em: invalid helical coil")

// Helix is a single-layer solenoid on a uniform solid cylindrical former.
type Helix struct {
	Length   float64 // winding length ℓ [m]
	Diameter float64 // mean turn diameter D [m]
	Turns    float64 // N
	EpsInner float64 // εi of the former (1 for air core; 0 means 1)
	EpsOuter float64 // εx of the surrounding medium (0 means 1)
}

func (h Helix) eps() (ei, ex float64) {
	ei, ex = h.EpsInner, h.EpsOuter
	if ei == 0 {
		ei = 1
	}
	if ex == 0 {
		ex = 1
	}
	return ei, ex
}

// Validate checks the inputs: positive finite geometry, permittivities ≥ 1.
func (h Helix) Validate() error {
	ei, ex := h.eps()
	ok := func(v float64) bool { return v > 0 && !math.IsInf(v, 0) && !math.IsNaN(v) }
	if !ok(h.Length) || !ok(h.Diameter) || !ok(h.Turns) || !(ei >= 1) || !(ex >= 1) || math.IsInf(ei, 0) || math.IsInf(ex, 0) {
		return fmt.Errorf("%w: ℓ = %g, D = %g, N = %g, εi = %g, εx = %g", ErrHelixGeometry, h.Length, h.Diameter, h.Turns, ei, ex)
	}
	return nil
}

// WireLength is the conductor length ℓ_w = √((πDN)² + ℓ²) [m].
func (h Helix) WireLength() float64 { return math.Hypot(math.Pi*h.Diameter*h.Turns, h.Length) }

// VelocityFactor is Knight's nominal helical velocity factor v_hx(nom)/c of
// the free coil at its first self-resonance (HTL'//CEF model, §11).
func (h Helix) VelocityFactor() (float64, error) {
	if err := h.Validate(); err != nil {
		return 0, err
	}
	ei, ex := h.eps()
	return KnightVF(h.Length/h.Diameter, ei, ex), nil
}

// SelfResonance is the first self-resonant frequency [Hz] of the free coil
// (grounded = false) or of the coil with one end on a ground plane
// (grounded = true, about half; Knight §13 point 1).
func (h Helix) SelfResonance(grounded bool) (float64, error) {
	vf, err := h.VelocityFactor()
	if err != nil {
		return 0, err
	}
	f := vf * SpeedOfLight / (2 * h.WireLength())
	if grounded {
		f /= 2
	}
	return f, nil
}

// SelfCapacitance is Knight's DAE self-capacitance C_L [F] (§5, CLDAE):
// C_L/D = (4ε0εx/π)(ℓ/D)[1 + k_c(1 + εi/εx)/2],
// k_c = 0.717439(D/ℓ) + 0.933048(D/ℓ)^1.5 + 0.106(D/ℓ)².
func (h Helix) SelfCapacitance() (float64, error) {
	if err := h.Validate(); err != nil {
		return 0, err
	}
	ei, ex := h.eps()
	ff := h.Length / h.Diameter
	kc := 0.717439/ff + 0.933048*math.Pow(ff, -1.5) + 0.106/(ff*ff)
	return 4 * Eps0 * ex / math.Pi * ff * (1 + kc*(1+ei/ex)/2) * h.Diameter, nil
}

// MedhurstCapacitance is Medhurst's 1947 empirical self-capacitance [F]
// for comparison (Knight §3): C = D·(0.1126 ℓ/D + 0.08 + 0.27√(D/ℓ)) pF/cm.
func (h Helix) MedhurstCapacitance() float64 {
	ff := h.Length / h.Diameter
	return h.Diameter * 100 * (0.1126*ff + 0.08 + 0.27/math.Sqrt(ff)) * 1e-12
}

// KnightVF is the nominal helical velocity factor for length/diameter lod,
// former permittivity ei and external permittivity ex (Knight's VFnom).
func KnightVF(lod, ei, ex float64) float64 {
	x := math.Pi/(2*lod) + 0.117*math.Exp(-22*math.Exp(-0.75*lod))
	kL := NagaokaWeaver(1 / lod)
	erad := ex / 2 * (1 + kL + (ei/ex)*(1-kL))
	vf0 := 1 / math.Sqrt(erad)
	i0, i1, k0, k1 := besselI0(x), besselI1(x), besselK0(x), besselK1(x)
	vfh := vf0 * math.Sqrt(i0*k0/(i1*k1))
	cff := 2 * Eps0 * erad / (1 + math.Log(1+lod))
	caf := Eps0 * (ei + ex) / math.Acosh(1.015+lod*lod)
	z0 := Mu0 * SpeedOfLight
	r0t := vf0 * z0 / (2 * math.Pi) * math.Sqrt(2*i0*k0*i1*k1)
	b := lod / (SpeedOfLight * math.Pi * (cff + caf) * r0t)
	a := math.Pi / (2 * vfh)
	z := vfh
	y := z
	for n := 0; n < 256; n++ {
		y = math.Atan(b/z) / a
		diff := z - y
		der := -(b / a) / (z*z + b*b)
		z += diff / (der - 1)
		if math.Abs(diff) < 1e-13 {
			break
		}
	}
	return y
}

// NagaokaWeaver is Nagaoka's coefficient for diameter/length x by Wheeler's
// 1982 formula as modified by R. Weaver (±21 ppm; Knight §9, W82W).
func NagaokaWeaver(x float64) float64 {
	if x == 0 {
		return 1
	}
	zk := 2 / (math.Pi * x)
	k0 := 1 / (math.Log(8/math.Pi) - 0.5)
	k2 := 24 / (3*math.Pi*math.Pi - 16)
	w := -0.47 / math.Pow(0.755+x, 1.44)
	p := k0 + 3.437/x + k2/(x*x) + w
	return zk * (math.Log(1+1/zk) + 1/p)
}

// Modified Bessel functions I0, I1, K0, K1 for x > 0: polynomial
// approximations of M. Abramowitz, I. A. Stegun, Handbook of Mathematical
// Functions, NBS 1964, 9.8.1–9.8.8 (relative error below about 2e-7).

func besselI0(x float64) float64 {
	if x <= 3.75 {
		t := x / 3.75
		t *= t
		return 1 + t*(3.5156229+t*(3.0899424+t*(1.2067492+t*(0.2659732+t*(0.0360768+t*0.0045813)))))
	}
	t := 3.75 / x
	return math.Exp(x) / math.Sqrt(x) * (0.39894228 + t*(0.01328592+t*(0.00225319+t*(-0.00157565+t*(0.00916281+
		t*(-0.02057706+t*(0.02635537+t*(-0.01647633+t*0.00392377))))))))
}

func besselI1(x float64) float64 {
	if x <= 3.75 {
		t := x / 3.75
		t *= t
		return x * (0.5 + t*(0.87890594+t*(0.51498869+t*(0.15084934+t*(0.02658733+t*(0.00301532+t*0.00032411))))))
	}
	t := 3.75 / x
	return math.Exp(x) / math.Sqrt(x) * (0.39894228 + t*(-0.03988024+t*(-0.00362018+t*(0.00163801+t*(-0.01031555+
		t*(0.02282967+t*(-0.02895312+t*(0.01787654-t*0.00420059))))))))
}

func besselK0(x float64) float64 {
	if x <= 2 {
		t := x * x / 4
		return -math.Log(x/2)*besselI0(x) + (-0.57721566 + t*(0.42278420+t*(0.23069756+t*(0.03488590+t*(0.00262698+t*(0.00010750+t*0.0000074))))))
	}
	t := 2 / x
	return math.Exp(-x) / math.Sqrt(x) * (1.25331414 + t*(-0.07832358+t*(0.02189568+t*(-0.01062446+t*(0.00587872+t*(-0.00251540+t*0.00053208))))))
}

func besselK1(x float64) float64 {
	if x <= 2 {
		t := x * x / 4
		return math.Log(x/2)*besselI1(x) + (1/x)*(1+t*(0.15443144+t*(-0.67278579+t*(-0.18156897+t*(-0.01919402+t*(-0.00110404-t*0.00004686))))))
	}
	t := 2 / x
	return math.Exp(-x) / math.Sqrt(x) * (1.25331414 + t*(0.23498619+t*(-0.03655620+t*(0.01504268+t*(-0.00780353+t*(0.00325614-t*0.00068245))))))
}
