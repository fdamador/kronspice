// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"errors"
	"fmt"
	"math"
)

const (
	mu0 = 1.25663706212e-6
	vt  = 0.025852 // thermal voltage at 300.15 K [V]
	// HEarth is the Earth's field taken along the rod: 50 µT / µ0
	// (mid-latitude total field; the worst case, all of it along the axis).
	HEarth = 50e-6 / mu0
	// EFair and JAir are the fair-weather atmospheric electric field at the
	// ground and the air–earth conduction current density (Rycroft,
	// Israelsson & Price, J. Atmos. Sol.-Terr. Phys. 62, 1563, 2000:
	// ≈ 130 V/m, ≈ 2 pA/m²). An elevated collector at height h with
	// collecting area A is a Norton source into its circuit node:
	// open-circuit E·h, short-circuit J·A (the air's resistance E·h/(J·A)
	// lies outside the boundary), so it can deliver at most E·h·J·A/4.
	EFair = 130.0
	// DOut is the blocking oscillator's output rectifier (Schottky,
	// 1N5819 class, declared): Shockley IS 3e-8 A, n 1.05.
	DOutIS = 3e-8
	DOutN  = 1.05
	// NdFeB N42 end magnets (declared, typical data sheet values): Br 1.30 T,
	// recoil permeability 1.05, so each magnet of thickness t on an end face
	// is an MMF Br·t/(μ0·μr) in series with its own reluctance t/(μ0·μr·A).
	MagBr  = 1.30
	MagMur = 1.05
	JAir   = 2e-12
	rhoCu  = 1.72e-8 // copper resistivity [Ω·m]
	gmin   = 1e-12   // conductance across each junction, as kronspice's GMIN [S]
)

// Material is the rod material in the anhysteretic, quadratic
// magnetostriction model of examples/magnetostrictive_transformer (H37),
// with a play hysteresis and eddy currents added:
//
//	Hm = (1 − c)·play_Hc(H) + c·H          (magnetization field)
//	M = Ms·tanh(Hm/a),  λ = λm·tanh²(Hm/a), σ = E·(ε − λ)
//	B = μ0·(Hm + M) + σ·λ′(Hm)
//
// B and σ come from one potential Φ(Hm, ε) = ½E(ε−λ)² − μ0(Hm²/2 +
// Ms·a·ln cosh(Hm/a)), B = −∂Φ/∂Hm, σ = ∂Φ/∂ε; the stored energy density
// is U = Φ + Hm·B, with dU = Hm·dB + σ·dε. The field the windings apply
// is H; the difference (H − Hm)·dB is the hysteresis work, whose cycle
// integral is the loop area. λm < 0 is a negative-magnetostriction
// material (nickel), as Smith specifies.
type Material struct {
	Name      string
	Ms, A     float64 // [A/m]
	LambdaM   float64 // saturation magnetostriction (signed) [–]
	E, Rho, Q float64 // Young's modulus at constant H [Pa], density [kg/m³], mechanical Q
	Hc, C     float64 // play half-width [A/m], reversible fraction [–]
	Resist    float64 // electrical resistivity [Ω·m] (eddy currents)
}

// Declared materials (sources in the README).
var (
	Terfenol = Material{Name: "Terfenol-D", Ms: 8.0e5, A: 8.7e4, LambdaM: 1500e-6, E: 30e9, Rho: 9250, Q: 10,
		Hc: 3000, C: 0.4, Resist: 6.0e-7}
	// Samfenol: SmFe2, the negative-magnetostriction Laves compound
	// (λs ≈ −1560 ppm polycrystalline, Clark 1980). Without the Dy that
	// lowers TbFe2's anisotropy in Terfenol-D it needs a larger field:
	// a = 250 kA/m is declared, which also keeps the coupling below one
	// (k ≈ 0.6 at the bias; with Terfenol-D's a the potential would give
	// k > 1, a material unstable at constant B). Other values declared.
	Samfenol = Material{Name: "Samfenol (SmFe2)", Ms: 6.0e5, A: 2.5e5, LambdaM: -1560e-6, E: 50e9, Rho: 8500, Q: 10,
		Hc: 3000, C: 0.4, Resist: 6.0e-7}
	Nickel = Material{Name: "nickel", Ms: 4.85e5, A: 1500, LambdaM: -33e-6, E: 200e9, Rho: 8900, Q: 100,
		Hc: 150, C: 0.4, Resist: 6.9e-8}
	// Sintered cobalt ferrite CoFe2O4: an insulating ceramic, λ ≈ −200 ppm.
	CobaltFerrite = Material{Name: "cobalt ferrite", Ms: 4.0e5, A: 1.5e5, LambdaM: -200e-6, E: 150e9, Rho: 5300, Q: 200,
		Hc: 15e3, C: 0.4, Resist: 1e5}
)

func logcosh(x float64) float64 {
	x = math.Abs(x)
	return x + math.Log1p(math.Exp(-2*x)) - math.Ln2
}

// at returns M, dM/dHm, λ, λ′ at Hm.
func (m Material) at(h float64) (M, dM, l, dl float64) {
	t := math.Tanh(h / m.A)
	s2 := 1 - t*t
	return m.Ms * t, m.Ms * s2 / m.A, m.LambdaM * t * t, m.LambdaM * 2 * t * s2 / m.A
}

// state returns B, σ and the stored energy density U at (Hm, ε).
func (m Material) state(h, eps float64) (B, sig, U float64) {
	M, _, l, dl := m.at(h)
	sig = m.E * (eps - l)
	B = mu0*(h+M) + sig*dl
	phi := 0.5*m.E*(eps-l)*(eps-l) - mu0*(h*h/2+m.Ms*m.A*logcosh(h/m.A))
	return B, sig, phi + h*B
}

// Small returns, at the bias Hm = hb, the incremental permeability at
// constant stress μr^σ, d = λ′ and the coupling k² = E·d²/(μ0·μr^σ + E·d²).
func (m Material) Small(hb float64) (mur, d, k2 float64) {
	_, dM, _, dl := m.at(hb)
	d = dl
	// ∂B/∂H at constant ε is μ0(1+M′) − E·λ′² (the λ″σ term vanishes at σ = 0);
	// at constant σ it is μ0(1+M′).
	mur = 1 + dM
	k2 = m.E * d * d / (mu0 * mur)
	return
}

// BJT is the transistor: the SPICE Gummel–Poon model with only IS, BF,
// BR, IKF and constant junction capacitances (MJE = MJC = 0), the subset
// the kronspice twin uses, plus its ratings.
type BJT struct {
	Name                      string
	IS, BF, BR, IKF, CJE, CJC float64
	VCEO, ICMax, PMax         float64 // ratings [V], [A], [W]
	// VEBO is the emitter–base breakdown (avalanche/Zener) voltage of the
	// data sheet, modelled as a diode b→e with IS = 1e-20 A and BV = VEBO,
	// IBV = 1 mA (SPICE diode breakdown); 0 leaves it out.
	VEBO float64
	xbv  float64
}

const isZ, ibvZ = 1e-20, 1e-3

// withBreakdown sets the SPICE3 breakdown knee XBV: IS·(e^((BV−XBV)/vt) − 1 +
// XBV/vt) = IBV.
func (q BJT) withBreakdown() BJT {
	if q.VEBO == 0 {
		return q
	}
	x := q.VEBO
	for i := 0; i < 50; i++ {
		x = q.VEBO - vt*math.Log(1+ibvZ/isZ-x/vt)
	}
	q.xbv = x
	return q
}

// zener is the b→e breakdown diode current (forward part negligible).
func (q BJT) zener(vbe float64) float64 {
	if q.VEBO == 0 || vbe > -q.xbv+40*vt {
		return isZ * (math.Exp(math.Min(vbe/vt, 80)) - 1)
	}
	return -isZ * math.Exp(math.Min(-(q.xbv+vbe)/vt, 80))
}

// Transistors the search may pick (gene 1, 2 or 3).
var Transistors = []BJT{
	{Name: "2N3904", IS: 6.734e-15, BF: 416.4, BR: 0.7371, IKF: 66.78e-3, CJE: 4.493e-12, CJC: 3.638e-12,
		VCEO: 40, ICMax: 0.2, PMax: 0.625, VEBO: 6},
	{Name: "power NPN (TIP41C class, declared)", IS: 5e-12, BF: 70, BR: 5, IKF: 3, CJE: 600e-12, CJC: 150e-12,
		VCEO: 100, ICMax: 6, PMax: 65, VEBO: 5},
	// Added for the saturation runs: a high-current power NPN (MJ15003
	// class, TO-3: 140 V, 20 A, 250 W, hFE ≈ 25 at 5 A; declared values).
	{Name: "high-current NPN (MJ15003 class, declared)", IS: 1e-11, BF: 40, BR: 3, IKF: 8, CJE: 1.5e-9, CJC: 0.5e-9,
		VCEO: 140, ICMax: 20, PMax: 250, VEBO: 7},
}

// currents returns ic, ib, ie for vbe, vbc (GP transport form, q1 = 1).
func (q BJT) currents(vbe, vbc float64) (ic, ib, ie float64) {
	ef := math.Exp(math.Min(vbe/vt, 80))
	er := math.Exp(math.Min(vbc/vt, 80))
	ibf, ibr := q.IS*(ef-1), q.IS*(er-1)
	qb := 0.5 * (1 + math.Sqrt(math.Max(1+4*ibf/q.IKF, 0)))
	it := (ibf - ibr) / qb
	iz := q.zener(vbe)
	ib = ibf/q.BF + ibr/q.BR + gmin*(vbe+vbc) + iz
	ic = it - ibr/q.BR - gmin*vbc
	ie = ic + ib
	return
}

// Design is one set of component values for Smith's circuit. Item numbers
// are Smith's: 1 DC input, 2 and 9 the coils, 3 the NPN, 4 and 6 the base
// resistors, 5 the electrolytic, 8 the rod, 10 the output capacitor.
type Design struct {
	VCC       float64 // item 1 [V]
	R4, R6    float64 // [Ω]
	C5, C10   float64 // [F]
	RL        float64 // load across the output (terminal 10 to ground) [Ω]
	N2, N9    float64 // turns
	D2, D9    float64 // wire diameters [m]
	S9        float64 // +1 aiding, −1 opposing (winding sense of coil 9)
	Q         BJT
	Mat       Material
	Len, Diam float64 // rod [m]
	// Earth electric link: collector height [m], area [m²] and the node it
	// feeds (1 base, 2 collector, 3 coil 9 / item 5 return, 4 output).
	EH, EA float64
	ENode  int
	// TMag is the thickness of each of two axially magnetized NdFeB discs
	// of the rod's diameter on its end faces, aiding the windings' sense
	// of coil 2 (0 = no magnets).
	TMag float64
	// MagSign is the bottom magnet's sense relative to the top one: +1
	// aiding (default, 0 reads as +1), −1 bucking (like poles facing into
	// the rod).
	MagSign float64
	// Split models the rod as two halves (upper with coil 2, lower with
	// coil 9, as drawn) joined at a middle node whose flux can leave
	// sideways through the air (reluctance of half the end return gap,
	// declared). Needed for bucking magnets, which a single-flux rod
	// cancels exactly.
	Split bool
	// Blocking selects the blocking oscillator ("Joule thief") instead of
	// Smith's circuit: VCC → coil 9 (base winding, L1) → R4 (R1) → base;
	// VCC → coil 2 (collector winding, L2) → collector; emitter to ground;
	// the collector's flyback pulses go through diode DOut to item 10 (C10,
	// output to ground) and RL. R6, C5 and RE are not used.
	Blocking bool
	Lam      float64 // lamination thickness [m] (≥ Diam means solid)
	// RE is a resistor from the lower end of coil 9 (item 5's − lead) to
	// ground (variant B; 0 = the drawing). As drawn the emitter's only DC
	// path returns to its own base through item 5, so it carries no bias
	// current; RE gives it one.
	RE float64
}

// Derived holds the quantities computed from a design.
type Derived struct {
	Area, Vol, Nd, Gap float64 // rod area, volume, demagnetizing factor, equivalent gap g = Nd·ℓ
	Mass, Damp, Kappa  float64 // modal mass, damping, eddy coefficient κ (H_e = κ·dB/dt)
	R2, R9, Ls2, Ls9   float64 // winding resistances and leakage inductances
	Build2, Build9     float64 // winding build thickness [m]
	FMode              float64 // free–free fundamental at constant H [Hz]
	Rl5, Rl10          float64 // electrolytic leakage resistances
}

// Demag is the magnetometric demagnetizing factor of a prolate ellipsoid
// of aspect m = ℓ/d (Osborn 1945), the rod's open return path.
func Demag(m float64) float64 {
	if m <= 1.0001 {
		return 1.0 / 3
	}
	s := math.Sqrt(m*m - 1)
	return (m/s*math.Log(m+s) - 1) / (m*m - 1)
}

func (d Design) Derive() Derived {
	var p Derived
	p.Area = math.Pi * d.Diam * d.Diam / 4
	p.Vol = p.Area * d.Len
	p.Nd = Demag(d.Len / d.Diam)
	p.Gap = p.Nd * d.Len
	// Free–free rod, node at the middle: k = EA/ℓ, ω = πc/ℓ, m = ρAℓ/π².
	c := math.Sqrt(d.Mat.E / d.Mat.Rho)
	p.FMode = c / (2 * d.Len)
	p.Mass = d.Mat.Rho * p.Area * d.Len / (math.Pi * math.Pi)
	p.Damp = p.Mass * 2 * math.Pi * p.FMode / d.Mat.Q
	t := math.Min(d.Lam, d.Diam)
	if t >= d.Diam { // solid round rod: classical d²/32ρ
		p.Kappa = d.Diam * d.Diam / (32 * d.Mat.Resist)
	} else { // laminations of thickness t: t²/12ρ
		p.Kappa = t * t / (12 * d.Mat.Resist)
	}
	wind := func(n, dw float64) (r, ls, build float64) {
		lw := 0.4 * d.Len // each coil covers 40 % of the rod
		perLayer := math.Max(math.Floor(lw/dw), 1)
		layers := math.Ceil(n / perLayer)
		build = layers * dw
		dm := d.Diam + build // mean turn diameter
		r = n * math.Pi * dm * rhoCu / (math.Pi * dw * dw / 4)
		// Leakage: the flux in the winding's own annulus, plus 2 % of the
		// rod-linked inductance (declared).
		lm := n * n * p.Area * mu0 * (1 + d.Mat.Ms/d.Mat.A) / (d.Len + p.Gap*(1+d.Mat.Ms/d.Mat.A))
		ls = mu0*n*n*math.Pi*(dm*dm-d.Diam*d.Diam)/4/lw + 0.02*lm
		return
	}
	p.R2, p.Ls2, p.Build2 = wind(d.N2, d.D2)
	p.R9, p.Ls9, p.Build9 = wind(d.N9, d.D9)
	// Electrolytic leakage: I = 0.01·C·V (C in µF, I in µA) → R = 100 s / C.
	p.Rl5, p.Rl10 = 100/d.C5, 100/d.C10
	return p
}

// Options control a run.
type Options struct {
	Stop, Dt    float64 // [s]; 0 picks the defaults (15 ms, T_mode/200 ≤ 0.5 µs)
	Ramp        float64 // VCC rise time [s] (default 10 µs)
	Earth       bool    // include the Earth's field as an MMF source ℓ·H_E
	EarthE      bool    // include the Earth electric link (atmospheric collector, EFair, JAir)
	NoBreakdown bool    // leave out the emitter–base breakdown
	Linear      bool    // twin mode: M = (Ms/a)·H, no λ, no hysteresis, no eddy, rod clamped
	Keep        int     // samples kept for plotting (0 = 2000)
	Ctx         context.Context
}

// Ledger is the energy account of a run or a window [J].
type Ledger struct {
	Source, Earth, EarthE                            float64 // inflow: DC input, Earth magnetic field, Earth electric link
	Magnets                                          float64 // inflow: work of the end magnets' MMF (A·F·ΔB, a state function)
	Load, R4, R6, RE, Coil2, Coil9, Leak, Transistor float64 // dissipation (Leak: both electrolytics)
	Diode                                            float64 // blocking oscillator's output rectifier
	Hyst, Eddy, Mech                                 float64 // core and rod losses
	StoredStart, StoredEnd                           float64
	Stored                                           [2]map[string]float64 // by element, start and end
}

func (l Ledger) Diss() float64 {
	return l.Diode + l.Load + l.R4 + l.R6 + l.RE + l.Coil2 + l.Coil9 + l.Leak + l.Transistor + l.Hyst + l.Eddy + l.Mech
}

// Residual is inflow − dissipation − Δstored.
func (l Ledger) Residual() float64 {
	return l.Source + l.Earth + l.EarthE + l.Magnets - l.Diss() - (l.StoredEnd - l.StoredStart)
}

// Result is one run.
type Result struct {
	D        Design
	P        Derived
	Steps    int
	Substeps int // backward-Euler substeps taken where Newton failed at the full step
	// Samples for plots.
	T, Vc, Vb, Ve, Vx, Vo, I2, I9, H, Hm, B, B2, Eps, Lam []float64 // H, Hm, B: upper half; B2: lower half
	// Window (last third) metrics.
	Win                                [2]float64
	VcAC, Freq, MpkOverMs, HmPkOverA   float64
	MSwing                             float64 // (max M − min M)/Ms over the window: how far the oscillation swings the rod
	EpsAC, LamAC, MechGain             float64
	Steady                             bool
	VceMax, IcMax, PQ, VC5Min, VC10Min float64
	IcRMS, IeMean, IeNegFrac           float64 // collector current rms, emitter mean, share of window with ie < 0
	PIn, POut, Eff                     float64
	BDC, HDC, HmDC                     float64 // window means
	B0, B02                            float64 // flux density at t = 0 (the Earth- and magnet-magnetized rest state), upper and lower half
	Whole, Window                      Ledger
	FluxLoopArea                       float64 // ∮H dB per cycle in the window [J/m³] (sign: + absorbs)
}

var (
	ErrNoConvergence = errors.New("don_smith_mrd: Newton did not converge")
	ErrBlowUp        = errors.New("don_smith_mrd: solution left the physical range")
)

// stateful quantities kept for the BDF2 derivatives.
const (
	kQ5  = iota // vb − vx
	kQ10        // vc − vo
	kQje        // vb − ve
	kQjc        // vb − vc
	kI2
	kI9
	kB
	kB2 // lower half (Split)
	kX
	kV
	nHist
)

// unknowns
const (
	yb = iota
	yc
	ye
	yx
	yo
	yI2
	yI9
	yH
	yH2 // lower half (Split; pinned to yH otherwise)
	yX
	yV
	nY
)

type sim struct {
	d          Design
	p          Derived
	o          Options
	m          Material
	dt         float64
	a0, a1, a2 float64
	h1, h2     [nHist]float64 // histories at n and n−1
	hp         [2]float64     // play states at n (upper, lower half)
	vcc        float64
}

func (s *sim) mat(H, hp float64) (hm, hpNew float64) {
	if s.o.Linear || s.m.Hc == 0 {
		return H, H
	}
	hpNew = math.Min(math.Max(hp, H-s.m.Hc), H+s.m.Hc)
	return (1-s.m.C)*hpNew + s.m.C*H, hpNew
}

// core returns B, σ, U (energy density) at (Hm, ε).
func (s *sim) core(hm, eps float64) (B, sig, U float64) {
	if s.o.Linear {
		mur := 1 + s.m.Ms/s.m.A
		B = mu0 * mur * hm
		return B, 0, 0.5 * B * hm
	}
	return s.m.state(hm, eps)
}

func (s *sim) D(k int, q float64) float64 {
	return (s.a0*q + s.a1*s.h1[k] + s.a2*s.h2[k]) / s.dt
}

// halves returns, for the upper and lower half of the rod, Hm, B, σ, U
// and the new play states at the state y (play states hp at n).
func (s *sim) halves(y *[nY]float64, hp [2]float64) (hm, B, sig, U, hpN [2]float64) {
	eps := y[yX] / s.d.Len
	H := [2]float64{y[yH], y[yH2]}
	if !s.d.Split {
		H[1] = H[0]
	}
	for h := range 2 {
		hm[h], hpN[h] = s.mat(H[h], hp[h])
		B[h], sig[h], U[h] = s.core(hm[h], eps)
	}
	return
}

// links returns the share of each half's flux change that coils 2 and 9
// see: the whole rod (½, ½) for a single-flux rod, their own half when Split.
func (d Design) links() (w2, w9 [2]float64) {
	if d.Split {
		return [2]float64{1, 0}, [2]float64{0, 1}
	}
	return [2]float64{0.5, 0.5}, [2]float64{0.5, 0.5}
}

// mmfs returns the top and bottom magnets' MMF [A], each one's series
// reluctance times area (t/(μ0·μr)), and the middle gap [m] (0 unless Split).
func (d Design) mmfs(p Derived) (ft, fb, rm1, gm float64) {
	fm, rm := d.magnets()
	sg := d.MagSign
	if sg == 0 {
		sg = 1
	}
	if d.Split {
		gm = p.Gap / 2
	}
	return fm / 2, sg * fm / 2, rm / 2, gm
}

func (s *sim) hist(y *[nY]float64) (q [nHist]float64) {
	_, Bh, _, _, _ := s.halves(y, s.hp)
	B := Bh[0]
	q[kQ5] = y[yb] - y[yx]
	q[kQ10] = y[yc] - y[yo]
	if s.d.Blocking {
		q[kQ10] = y[yo]
	}
	q[kQje] = y[yb] - y[ye]
	q[kQjc] = y[yb] - y[yc]
	q[kI2], q[kI9] = y[yI2], y[yI9]
	q[kB], q[kB2], q[kX], q[kV] = B, Bh[1], y[yX], y[yV]
	return
}

// residual of the circuit, magnetic and mechanical equations at n+1.
func (s *sim) residual(y *[nY]float64, f *[nY]float64) {
	d, p := s.d, s.p
	vb, vc, ve, vx, vo := y[yb], y[yc], y[ye], y[yx], y[yo]
	i2, i9, x, v := y[yI2], y[yI9], y[yX], y[yV]
	_, B, sg2, _, _ := s.halves(y, s.hp)
	sig := (sg2[0] + sg2[1]) / 2
	dB := [2]float64{s.D(kB, B[0]), s.D(kB2, B[1])}
	w2, w9 := d.links()
	ic, ib, ie := d.Q.currents(vb-ve, vb-vc)
	iJE := d.Q.CJE * s.D(kQje, vb-ve)
	iJC := d.Q.CJC * s.D(kQjc, vb-vc)
	i5 := d.C5*s.D(kQ5, vb-vx) + (vb-vx)/p.Rl5
	i10 := d.C10*s.D(kQ10, vc-vo) + (vc-vo)/p.Rl10
	if d.Blocking {
		iD := dOut(vc - vo)
		i10 = d.C10*s.D(kQ10, vo) + vo/p.Rl10
		f[yb] = (vx-vb)/d.R4 - ib - iJE - iJC
		f[yc] = i2 - ic + iJC - iD
		f[ye] = ve // emitter grounded
		f[yx] = i9 - (vx-vb)/d.R4
		f[yo] = iD - i10 - vo/d.RL
	} else {
		f[yb] = (s.vcc-vb)/d.R4 - vb/d.R6 - ib - iJE - iJC - i5
		f[yc] = i2 - ic + iJC - i10
		f[ye] = ie + iJE - i9
		f[yx] = i9 + i5
		if d.RE > 0 {
			f[yx] -= vx / d.RE
		}
		f[yo] = i10 - vo/d.RL
	}
	if k, ia := s.air(y); k >= 0 {
		f[k] += ia
	}
	f[yI2] = s.vcc - vc - p.R2*i2 - p.Ls2*s.D(kI2, i2) - d.N2*p.Area*(w2[0]*dB[0]+w2[1]*dB[1])
	top9 := ve // Smith: coil 9 from the emitter down to x; blocking: from VCC down to x
	if d.Blocking {
		top9 = s.vcc
	}
	f[yI9] = top9 - vx - p.R9*i9 - p.Ls9*s.D(kI9, i9) - d.S9*d.N9*p.Area*(w9[0]*dB[0]+w9[1]*dB[1])
	he := 0.0
	if s.o.Earth {
		he = HEarth
	}
	ft, fb, rm1, gm := d.mmfs(p)
	kap := p.Kappa
	if s.o.Linear {
		kap = 0
	}
	H := [2]float64{y[yH], y[yH2]}
	if !d.Split {
		f[yH] = (d.N2*i2 + d.S9*d.N9*i9 + d.Len*he + ft + fb - d.Len*(H[0]+kap*dB[0]) - p.Gap*B[0]/mu0 - 2*rm1*B[0]) / d.Len
		f[yH2] = H[1] - H[0]
	} else {
		// Two loops through the middle node: upper half + top end path +
		// middle path, lower half + bottom end path + middle path.
		half, end := d.Len/2, p.Gap/2/mu0+rm1
		mid := gm / mu0 * (B[1] - B[0])
		f[yH] = (d.N2*i2 + half*he + ft - half*(H[0]+kap*dB[0]) - end*B[0] + mid) / d.Len
		f[yH2] = (d.S9*d.N9*i9 + half*he + fb - half*(H[1]+kap*dB[1]) - end*B[1] - mid) / d.Len
	}
	if s.o.Linear {
		f[yX] = x
		f[yV] = v
		return
	}
	f[yX] = s.D(kX, x) - v
	f[yV] = (p.Mass*s.D(kV, v) + p.Damp*v + p.Area*sig) / (p.Area * s.m.E * 1e-6)
}

// scales: typical magnitudes of the unknowns (finite-difference steps,
// convergence).
func (s *sim) scales() (sc [nY]float64) {
	for i := yb; i <= yo; i++ {
		sc[i] = 1e-3
	}
	sc[yI2], sc[yI9] = 1e-5, 1e-5
	sc[yH], sc[yH2] = 1e-2, 1e-2
	sc[yX] = 1e-12 * s.d.Len
	sc[yV] = 1e-9
	return
}

func solveLin(a *[nY][nY]float64, b *[nY]float64) bool {
	for c := 0; c < nY; c++ {
		piv, best := c, math.Abs(a[c][c])
		for r := c + 1; r < nY; r++ {
			if v := math.Abs(a[r][c]); v > best {
				piv, best = r, v
			}
		}
		if best == 0 || math.IsNaN(best) {
			return false
		}
		a[c], a[piv] = a[piv], a[c]
		b[c], b[piv] = b[piv], b[c]
		for r := c + 1; r < nY; r++ {
			f := a[r][c] / a[c][c]
			if f == 0 {
				continue
			}
			for k := c; k < nY; k++ {
				a[r][k] -= f * a[c][k]
			}
			b[r] -= f * b[c]
		}
	}
	for c := nY - 1; c >= 0; c-- {
		v := b[c]
		for k := c + 1; k < nY; k++ {
			v -= a[c][k] * b[k]
		}
		b[c] = v / a[c][c]
	}
	return true
}

// newton solves the step from the guess y.
func (s *sim) newton(y *[nY]float64) error {
	sc := s.scales()
	var f, fp [nY]float64
	var J [nY][nY]float64
	for it := 0; it < 60; it++ {
		s.residual(y, &f)
		for j := 0; j < nY; j++ {
			h := 1e-6 * math.Max(math.Abs(y[j]), sc[j]*1e3)
			old := y[j]
			y[j] = old + h
			s.residual(y, &fp)
			y[j] = old
			for i := 0; i < nY; i++ {
				J[i][j] = (fp[i] - f[i]) / h
			}
		}
		dx := f
		for i := range dx {
			dx[i] = -dx[i]
		}
		if !solveLin(&J, &dx) {
			return ErrNoConvergence
		}
		// Limit junction steps (pnjlim-like): at most 0.1 V on vbe, vbc.
		dbe := dx[yb] - dx[ye]
		dbc := dx[yb] - dx[yc]
		lim := 1.0
		if m := math.Max(math.Abs(dbe), math.Abs(dbc)); m > 0.1 && (y[yb]-y[ye] > 0.4 || y[yb]-y[yc] > 0.4 || y[yb]-y[ye]+dbe > 0.4 || y[yb]-y[yc]+dbc > 0.4) {
			lim = 0.1 / m
		}
		if s.d.Blocking {
			vd, dd := y[yc]-y[yo], dx[yc]-dx[yo]
			if math.Abs(dd) > 0.1 && (vd > 0.2 || vd+dd > 0.2) {
				lim = math.Min(lim, 0.1/math.Abs(dd))
			}
		}
		conv := lim == 1
		for i := range dx {
			y[i] += lim * dx[i]
			tol := sc[i] + 1e-6*math.Abs(y[i])
			if math.Abs(dx[i]) > tol {
				conv = false
			}
			if math.IsNaN(y[i]) || math.IsInf(y[i], 0) {
				return ErrBlowUp
			}
		}
		if conv {
			return nil
		}
	}
	return ErrNoConvergence
}

// magnets returns the end magnets' MMF [A] and their series reluctance
// times area (2t/(μ0·μr)), so their H drop is rm·B.
func (d Design) magnets() (fm, rm float64) {
	if d.TMag <= 0 {
		return 0, 0
	}
	return 2 * MagBr * d.TMag / (mu0 * MagMur), 2 * d.TMag / (mu0 * MagMur)
}

// static returns the rest state H of the two halves under the Earth's field
// and the end magnets (no current, rod free, hysteresis play centred), and
// whether there is any static MMF at all.
func (s *sim) static() ([2]float64, bool) {
	d, p := s.d, s.p
	he := 0.0
	if s.o.Earth {
		he = HEarth
	}
	ft, fb, rm1, gm := d.mmfs(p)
	if he == 0 && ft == 0 && fb == 0 {
		return [2]float64{}, false
	}
	bOf := func(H [2]float64) [2]float64 {
		var B [2]float64
		var l float64
		var hm [2]float64
		for h := range 2 {
			hm[h] = H[h]
			_, _, lh, _ := d.Mat.at(hm[h])
			if s.o.Linear {
				lh = 0
			}
			l += lh / 2
		}
		for h := range 2 {
			B[h], _, _ = s.core(hm[h], l)
		}
		return B
	}
	g := func(H [2]float64) [2]float64 {
		B := bOf(H)
		if !d.Split {
			return [2]float64{(d.Len*he + ft + fb - d.Len*H[0] - p.Gap*B[0]/mu0 - 2*rm1*B[0]) / d.Len, H[1] - H[0]}
		}
		half, end := d.Len/2, p.Gap/2/mu0+rm1
		mid := gm / mu0 * (B[1] - B[0])
		return [2]float64{(half*he + ft - half*H[0] - end*B[0] + mid) / d.Len, (half*he + fb - half*H[1] - end*B[1] - mid) / d.Len}
	}
	var H [2]float64
	for it := 0; it < 200; it++ {
		f := g(H)
		if math.Abs(f[0])+math.Abs(f[1]) < 1e-9*(he+1) {
			break
		}
		var J [2][2]float64
		for j := range 2 {
			hh := H
			step := 1e-6 * math.Max(math.Abs(H[j]), 1)
			hh[j] += step
			fp := g(hh)
			J[0][j], J[1][j] = (fp[0]-f[0])/step, (fp[1]-f[1])/step
		}
		det := J[0][0]*J[1][1] - J[0][1]*J[1][0]
		if det == 0 || math.IsNaN(det) {
			break
		}
		dx := [2]float64{-(J[1][1]*f[0] - J[0][1]*f[1]) / det, -(-J[1][0]*f[0] + J[0][0]*f[1]) / det}
		// damped: halve until the residual falls
		lam := 1.0
		n0 := math.Hypot(f[0], f[1])
		for k := 0; k < 40; k++ {
			hn := [2]float64{H[0] + lam*dx[0], H[1] + lam*dx[1]}
			fn := g(hn)
			if math.Hypot(fn[0], fn[1]) < n0 {
				H = hn
				break
			}
			lam /= 2
		}
	}
	return H, true
}

// air returns the unknown the Earth electric link feeds and its current
// (−1 when the link is off).
func (s *sim) air(y *[nY]float64) (int, float64) {
	d := s.d
	if !s.o.EarthE || d.EH <= 0 || d.EA <= 0 {
		return -1, 0
	}
	k := [...]int{yb, yb, yc, yx, yo}[min(max(d.ENode, 1), 4)]
	voc := EFair * d.EH
	isc := JAir * d.EA
	return k, isc * (1 - y[k]/voc)
}

type powers struct {
	src, earth, earthE, mag, diode, load, r4, r6, re, c2, c9, leak, q, hyst, eddy, mech float64
	stored                                                                              map[string]float64
}

func (s *sim) powers(y *[nY]float64, hm, B, dB [2]float64) powers {
	d, p := s.d, s.p
	vb, vc, ve, vx, vo := y[yb], y[yc], y[ye], y[yx], y[yo]
	ic, ib, _ := d.Q.currents(vb-ve, vb-vc)
	var w powers
	w.src = s.vcc * (y[yI2] + (s.vcc-vb)/d.R4)
	if d.Blocking {
		w.src = s.vcc * (y[yI2] + y[yI9])
	}
	if s.o.Earth {
		w.earth = p.Area * d.Len / 2 * HEarth * (dB[0] + dB[1])
	}
	if k, ia := s.air(y); k >= 0 {
		w.earthE = y[k] * ia
	}
	ft, fb, rm1, gm := d.mmfs(p)
	w.mag = p.Area * (ft*dB[0] + fb*dB[1])
	w.load = vo * vo / d.RL
	w.r4 = (s.vcc - vb) * (s.vcc - vb) / d.R4
	w.r6 = vb * vb / d.R6
	if d.RE > 0 {
		w.re = vx * vx / d.RE
	}
	if d.Blocking {
		w.r4, w.r6, w.re = (vx-vb)*(vx-vb)/d.R4, 0, 0
		w.diode = (vc - vo) * dOut(vc-vo)
	}
	w.c2 = p.R2 * y[yI2] * y[yI2]
	w.c9 = p.R9 * y[yI9] * y[yI9]
	w.leak = (vb-vx)*(vb-vx)/p.Rl5 + (vc-vo)*(vc-vo)/p.Rl10
	if d.Blocking {
		w.leak = vo * vo / p.Rl10
	}
	w.q = ic*(vc-ve) + ib*(vb-ve)
	if !s.o.Linear {
		H := [2]float64{y[yH], y[yH2]}
		if !d.Split {
			H[1] = H[0]
		}
		w.hyst = p.Vol / 2 * ((H[0]-hm[0])*dB[0] + (H[1]-hm[1])*dB[1])
		w.eddy = p.Vol / 2 * p.Kappa * (dB[0]*dB[0] + dB[1]*dB[1])
		w.mech = p.Damp * y[yV] * y[yV]
	}
	var U float64
	for h := range 2 {
		_, _, u := s.core(hm[h], y[yX]/d.Len)
		U += u / 2
	}
	w.stored = map[string]float64{
		"C5":           0.5 * d.C5 * (vb - vx) * (vb - vx),
		"C10":          0.5 * d.C10 * (vc - vo) * (vc - vo),
		"junctions":    0.5*d.Q.CJE*(vb-ve)*(vb-ve) + 0.5*d.Q.CJC*(vb-vc)*(vb-vc),
		"leakage L":    0.5*p.Ls2*y[yI2]*y[yI2] + 0.5*p.Ls9*y[yI9]*y[yI9],
		"rod (U)":      p.Vol * U,
		"return field": p.Area * (p.Gap/2*(B[0]*B[0]+B[1]*B[1]) + gm*(B[1]-B[0])*(B[1]-B[0])) / (2 * mu0),
		"magnets":      p.Area * rm1 * (B[0]*B[0] + B[1]*B[1]) / 2,
		"rod motion":   0.5 * p.Mass * y[yV] * y[yV],
	}
	if d.Blocking {
		w.stored["C5"] = 0
		w.stored["C10"] = 0.5 * d.C10 * vo * vo
	}
	return w
}

// dOut is the output Schottky's current at forward voltage v.
func dOut(v float64) float64 {
	return DOutIS * (math.Exp(math.Min(v/(DOutN*vt), 80)) - 1)
}

func sum(m map[string]float64) (t float64) {
	for _, v := range m {
		t += v
	}
	return
}

// Run integrates the circuit from rest (all states zero, VCC ramped).
func Run(d Design, o Options) (*Result, error) {
	p := d.Derive()
	if o.NoBreakdown {
		d.Q.VEBO = 0
	}
	d.Q = d.Q.withBreakdown()
	if o.Stop == 0 {
		o.Stop = 15e-3
	}
	if o.Dt == 0 {
		o.Dt = math.Min(1/(200*p.FMode), 0.5e-6)
	}
	if o.Ramp == 0 {
		o.Ramp = 10e-6
	}
	if o.Keep == 0 {
		o.Keep = 2000
	}
	if o.Ctx == nil {
		o.Ctx = context.Background()
	}
	s := &sim{d: d, p: p, o: o, m: d.Mat, dt: o.Dt}
	r := &Result{D: d, P: p}
	n := int(math.Ceil(o.Stop / o.Dt))
	r.Steps = n
	every := max(n/o.Keep, 1)
	tw := o.Stop * 2 / 3
	r.Win = [2]float64{tw, o.Stop}

	var y [nY]float64
	// initial play/history at zero; the Earth field and the end magnets,
	// when present, act from t = 0 with the rod already magnetized by them
	// (the static state: no current, rod free, play centred).
	if h, ok := s.static(); ok {
		y[yH], y[yH2] = h[0], h[1]
		s.hp = h
		if !o.Linear {
			hm, _, _, _, _ := s.halves(&y, s.hp)
			_, _, l0, _ := d.Mat.at(hm[0])
			_, _, l1, _ := d.Mat.at(hm[1])
			y[yX] = (l0 + l1) / 2 * d.Len
		}
	}
	s.h1 = s.hist(&y)
	s.h2 = s.h1
	hm0, Bh0, _, _, _ := s.halves(&y, s.hp)
	w0 := s.powers(&y, hm0, Bh0, [2]float64{})
	B0 := Bh0[0]
	r.B02 = Bh0[1]
	r.Whole.Stored[0] = w0.stored
	r.Whole.StoredStart = sum(w0.stored)
	r.B0 = B0
	prev := w0
	var sVc, sVc2, sB, sH, sHm, nW float64
	var vcHalf [2][3]float64 // sums for the two halves of the window
	var epsMin, epsMax, lamMin, lamMax = math.Inf(1), math.Inf(-1), math.Inf(1), math.Inf(-1)
	mMin, mMax := [2]float64{math.Inf(1), math.Inf(1)}, [2]float64{math.Inf(-1), math.Inf(-1)}
	var crossings int
	var lastSign float64
	var loop float64
	r.VC5Min, r.VC10Min = math.Inf(1), math.Inf(1)
	var pqW, icSq, ieSum, ieNeg float64
	inWin := false
	var firstCross, lastCross float64 = -1, -1
	type sub struct {
		y      [nY]float64
		t, h   float64
		dB, hp [2]float64
	}
	commit := func(y [nY]float64, t, h float64, dB, hp [2]float64, sample bool) {
		wg := h / o.Dt
		hmh, Bh, _, _, _ := s.halves(&y, s.hp)
		w := s.powers(&y, hmh, Bh, dB)
		hm, B := hmh[0], Bh[0]
		trap := func(a, b float64) float64 { return 0.5 * (a + b) * h }
		add := func(l *Ledger) {
			l.Source += trap(prev.src, w.src)
			l.Earth += trap(prev.earth, w.earth)
			l.EarthE += trap(prev.earthE, w.earthE)
			l.Magnets += trap(prev.mag, w.mag)
			l.Load += trap(prev.load, w.load)
			l.R4 += trap(prev.r4, w.r4)
			l.R6 += trap(prev.r6, w.r6)
			l.RE += trap(prev.re, w.re)
			l.Coil2 += trap(prev.c2, w.c2)
			l.Coil9 += trap(prev.c9, w.c9)
			l.Leak += trap(prev.leak, w.leak)
			l.Transistor += trap(prev.q, w.q)
			l.Diode += trap(prev.diode, w.diode)
			l.Hyst += trap(prev.hyst, w.hyst)
			l.Eddy += trap(prev.eddy, w.eddy)
			l.Mech += trap(prev.mech, w.mech)
		}
		add(&r.Whole)
		if t > tw {
			if !inWin {
				inWin = true
				r.Window.Stored[0] = prev.stored
				r.Window.StoredStart = sum(prev.stored)
			}
			add(&r.Window)
			vc := y[yc]
			sVc += vc * wg
			sVc2 += vc * vc * wg
			half := 0
			if t > (tw+o.Stop)/2 {
				half = 1
			}
			vcHalf[half][0] += vc * wg
			vcHalf[half][1] += vc * vc * wg
			vcHalf[half][2] += wg
			sB += B * wg
			sH += y[yH] * wg
			sHm += hm * wg
			nW += wg
			var l float64
			for hh := range 2 {
				M, _, lh, _ := d.Mat.at(hmh[hh])
				if o.Linear {
					M, lh = s.m.Ms/s.m.A*hmh[hh], 0
				}
				l += lh / 2
				r.MpkOverMs = math.Max(r.MpkOverMs, math.Abs(M)/d.Mat.Ms)
				r.HmPkOverA = math.Max(r.HmPkOverA, math.Abs(hmh[hh])/d.Mat.A)
				// the swing is taken per half (bucking halves sit at opposite M)
				mMin[hh], mMax[hh] = math.Min(mMin[hh], M), math.Max(mMax[hh], M)
			}
			eps := y[yX] / d.Len
			epsMin, epsMax = math.Min(epsMin, eps), math.Max(epsMax, eps)
			lamMin, lamMax = math.Min(lamMin, l), math.Max(lamMax, l)
			ic, _, _ := d.Q.currents(y[yb]-y[ye], y[yb]-y[yc])
			r.VceMax = math.Max(r.VceMax, y[yc]-y[ye])
			r.IcMax = math.Max(r.IcMax, math.Abs(ic))
			_, _, ie := d.Q.currents(y[yb]-y[ye], y[yb]-y[yc])
			icSq += ic * ic * wg
			ieSum += ie * wg
			if ie < 0 {
				ieNeg += wg
			}
			pqW += w.q * h
			r.VC5Min = math.Min(r.VC5Min, y[yb]-y[yx])
			if d.Blocking {
				r.VC10Min = math.Min(r.VC10Min, y[yo])
				r.VC5Min = 0
			} else {
				r.VC10Min = math.Min(r.VC10Min, y[yc]-y[yo])
			}
			if d.Split {
				loop += (y[yH]*(Bh[0]-s.h1[kB]) + y[yH2]*(Bh[1]-s.h1[kB2])) / 2
			} else {
				loop += y[yH] * (B - s.h1[kB])
			}
		}
		// zero crossings of vc about VCC (collector swings about the supply)
		sg := math.Copysign(1, y[yc]-d.VCC)
		if t > tw {
			if lastSign != 0 && sg != lastSign && sg > 0 {
				crossings++
				if firstCross < 0 {
					firstCross = t
				}
				lastCross = t
			}
		}
		lastSign = sg
		s.h2 = s.h1
		s.h1 = s.hist(&y)
		s.hp = hp
		prev = w
		if sample {
			r.T = append(r.T, t)
			r.Vc = append(r.Vc, y[yc])
			r.Vb = append(r.Vb, y[yb])
			r.Ve = append(r.Ve, y[ye])
			r.Vx = append(r.Vx, y[yx])
			r.Vo = append(r.Vo, y[yo])
			r.I2 = append(r.I2, y[yI2])
			r.I9 = append(r.I9, y[yI9])
			r.H = append(r.H, y[yH])
			r.Hm = append(r.Hm, hm)
			r.B = append(r.B, B)
			r.B2 = append(r.B2, Bh[1])
			r.Eps = append(r.Eps, y[yX]/d.Len)
			var l float64
			if !o.Linear {
				_, _, l0, _ := d.Mat.at(hmh[0])
				_, _, l1, _ := d.Mat.at(hmh[1])
				l = (l0 + l1) / 2
			}
			r.Lam = append(r.Lam, l)
		}
	}
	nextBE := true
	for k := 1; k <= n; k++ {
		if k%2000 == 0 {
			if err := o.Ctx.Err(); err != nil {
				return nil, err
			}
		}
		t := float64(k) * o.Dt
		sample := k%every == 0 || k == n
		y0, h1s, h2s, hps := y, s.h1, s.h2, s.hp
		s.dt = o.Dt
		if nextBE {
			s.a0, s.a1, s.a2 = 1, -1, 0
		} else {
			s.a0, s.a1, s.a2 = 1.5, -2, 0.5
		}
		s.vcc = d.VCC * math.Min(t/o.Ramp, 1)
		err := s.newton(&y)
		if err == nil {
			_, B, _, _, hp := s.halves(&y, s.hp)
			commit(y, t, o.Dt, [2]float64{s.D(kB, B[0]), s.D(kB2, B[1])}, hp, sample)
			nextBE = false
			continue
		}
		// Retry the step as m backward-Euler substeps.
		var subs []sub
		for _, m := range []int{4, 16, 64, 256} {
			y, s.h1, s.h2, s.hp = y0, h1s, h2s, hps
			subs = subs[:0]
			s.dt = o.Dt / float64(m)
			s.a0, s.a1, s.a2 = 1, -1, 0
			ok := true
			for j := 1; j <= m; j++ {
				tj := t - o.Dt + float64(j)*s.dt
				s.vcc = d.VCC * math.Min(tj/o.Ramp, 1)
				if e := s.newton(&y); e != nil {
					ok = false
					break
				}
				_, B, _, _, hp := s.halves(&y, s.hp)
				subs = append(subs, sub{y, tj, s.dt, [2]float64{s.D(kB, B[0]), s.D(kB2, B[1])}, hp})
				s.h2, s.h1, s.hp = s.h1, s.hist(&y), hp
			}
			if ok {
				break
			}
			subs = nil
		}
		if subs == nil {
			return r, fmt.Errorf("t = %.4g s: %w", t, err)
		}
		s.h1, s.h2, s.hp = h1s, h2s, hps
		for j, sb := range subs {
			s.dt = sb.h
			commit(sb.y, sb.t, sb.h, sb.dB, sb.hp, sample && j == len(subs)-1)
		}
		r.Substeps += len(subs)
		nextBE = true
	}
	r.Whole.Stored[1] = prev.stored
	r.Whole.StoredEnd = sum(prev.stored)
	r.Window.Stored[1] = prev.stored
	r.Window.StoredEnd = sum(prev.stored)
	mean := sVc / nW
	r.VcAC = math.Sqrt(math.Max(sVc2/nW-mean*mean, 0))
	rms := func(h [3]float64) float64 {
		m := h[0] / h[2]
		return math.Sqrt(math.Max(h[1]/h[2]-m*m, 0))
	}
	r1, r2 := rms(vcHalf[0]), rms(vcHalf[1])
	r.Steady = math.Abs(r1-r2) <= 0.05*math.Max(math.Max(r1, r2), 1e-12)
	if crossings >= 2 {
		r.Freq = float64(crossings-1) / (lastCross - firstCross)
		r.FluxLoopArea = loop / float64(crossings)
	}
	r.BDC, r.HDC, r.HmDC = sB/nW, sH/nW, sHm/nW
	r.EpsAC, r.LamAC = (epsMax-epsMin)/2, (lamMax-lamMin)/2
	for hh := range 2 {
		if mMax[hh] >= mMin[hh] {
			r.MSwing = math.Max(r.MSwing, (mMax[hh]-mMin[hh])/d.Mat.Ms)
		}
	}
	if r.LamAC > 0 {
		r.MechGain = r.EpsAC / r.LamAC
	}
	tw2 := o.Stop - tw
	r.IcRMS, r.IeMean, r.IeNegFrac = math.Sqrt(icSq/nW), ieSum/nW, ieNeg/nW
	r.PIn = (r.Window.Source + r.Window.Earth + r.Window.EarthE + r.Window.Magnets) / tw2
	r.POut = r.Window.Load / tw2
	r.PQ = pqW / tw2
	if r.PIn > 0 {
		r.Eff = r.POut / r.PIn
	}
	return r, nil
}
