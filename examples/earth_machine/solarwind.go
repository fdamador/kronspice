// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Layer 2 with the solar wind: the magnetospheric generator of the global
// circuit (Rycroft, Israelsson & Price 2000, Fig. 1; B. A. Tinsley,
// "Influence of solar wind on the global electric circuit," Space Sci. Rev.
// 94, 231, 2000).
//
// The solar wind is a conducting plasma flowing past the Earth through the
// interplanetary magnetic field (IMF). Like the copper of a homopolar disk,
// the flow sees a motional field −v×B and drives current through the
// magnetosphere; the field lines that the Earth's dipole opens to the wind
// map that potential down onto the two polar caps as a dawn–dusk drop, the
// polar-cap potential Φ. Its energy is the wind's kinetic energy: the field
// only sets how much of the flow couples in (the reasoning of layer 9's
// magnets and of the speed tensor G in kron_tensor.go). The ledger therefore
// books the generator on the Mechanical channel (plasma flow), not on the
// Magnetic one.
//
// The two magnetic fields enter as follows.
//
//   - Earth's dipole sets the obstacle. The magnetopause stands where the
//     compressed dipole pressure balances the wind's ram pressure,
//     R_mp/R_E = (2·B0²/(μ0·k·ρ·v²))^(1/6) (S. Chapman, V. C. A. Ferraro,
//     Terr. Magn. 36, 77, 1931; k = 0.88 for a gas-dynamic flow, J. R.
//     Spreiter, A. L. Summers, A. Y. Alksne, Planet. Space Sci. 14, 223,
//     1966). The polar cap is the field that leaves the dipole beyond the
//     magnetopause, sin²θ_c = R_E/R_mp (dipole field line L = R_mp; an
//     approximation, declared: the open flux also grows with southward IMF).
//   - The IMF sets the coupling. Φ follows the empirical fit of C. B. Boyle,
//     P. H. Reiff, M. R. Hairston, J. Geophys. Res. 102, 111, 1997:
//     Φ = 1e-4·v² + 11.7·B·sin³(θ/2) kV (v in km/s, B in nT, θ the IMF clock
//     angle; θ = 180° is due southward). The first term is viscous
//     interaction, the second reconnection.
//
// In the circuit each hemisphere's polar cap is split into a dawn half and a
// dusk half, each a fair-weather column (the layer-2 profile) whose top is
// held at V_I ∓ u by a source of the magnetospheric generator. For a uniform
// cap with the linear dawn–dusk potential (Φ/2)·(x/a), the area average over
// a half is u = 2Φ/(3π). The ionospheric Pedersen sheet across the caps is a
// resistor between the two half-cap tops. A uniform cap of Pedersen
// conductance Σ_P dissipates Σ_P·∫|∇V|²dA = (π/4)·Σ_P·Φ² per hemisphere.
// With the voltage 2u between the tops, the two hemispheres in parallel
// equal R_P = (2u)²/((π/2)·Σ_P·Φ²) = 32/(9π³·Σ_P), the same Joule heat.

package main

import (
	"fmt"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/exchange"
)

const (
	mProton  = 1.67262192e-27 // kg
	bDipole0 = 3.12e-5        // T, Earth's equatorial surface dipole field today (IGRF, ≈ 30 µT)
	kGasDyn  = 0.88           // Spreiter et al. 1966
	akasofuL = 7.0            // l0 in Earth radii (P. Perreault, S.-I. Akasofu, Geophys. J. R. Astr. Soc. 54, 547, 1978)
)

// SolarWind is the declared upstream state and the coupling parameters.
type SolarWind struct {
	Name   string
	V      float64 // bulk speed [m/s]
	N      float64 // proton density [m⁻³]
	B      float64 // IMF magnitude in the GSM y–z plane [T]
	Clock  float64 // IMF clock angle [rad]; π = due southward
	Dipole float64 // Earth's dipole relative to today's (1 = today; layer 1's field)
	SigmaP float64 // height-integrated Pedersen conductance of the caps [S] (declared)
}

// Magnetopause returns the subsolar standoff distance in Earth radii.
func (w SolarWind) Magnetopause() float64 {
	b0 := bDipole0 * w.Dipole
	rho := w.N * mProton
	return math.Pow(2*b0*b0/(mu0*kGasDyn*rho*w.V*w.V), 1.0/6)
}

// CapColatitude returns the polar-cap boundary θ_c [rad], sin²θ_c = R_E/R_mp.
func (w SolarWind) CapColatitude() float64 {
	return math.Asin(math.Sqrt(math.Min(1, 1/w.Magnetopause())))
}

// CapFraction is the area of both polar caps as a fraction of the Earth's
// surface: 2 × (1 − cos θ_c)/2.
func (w SolarWind) CapFraction() float64 { return 1 - math.Cos(w.CapColatitude()) }

// Potential returns the polar-cap potential Φ [V] by Boyle et al. 1997. For a
// dipole other than today's, both terms are scaled by R_mp/R_mp(today): the
// width of the wind that couples in grows with the obstacle (declared).
func (w SolarWind) Potential() float64 {
	vk, bn := w.V/1e3, w.B/1e-9
	phi := (1e-4*vk*vk + 11.7*bn*math.Pow(math.Sin(w.Clock/2), 3)) * 1e3
	if w.Dipole != 1 {
		today := w
		today.Dipole = 1
		phi *= w.Magnetopause() / today.Magnetopause()
	}
	return phi
}

// JouleAnalytic is the Pedersen heat of both caps, (π/2)·Σ_P·Φ² [W].
func (w SolarWind) JouleAnalytic() float64 {
	phi := w.Potential()
	return math.Pi / 2 * w.SigmaP * phi * phi
}

// Epsilon is Akasofu's coupling function, the Poynting flux the wind brings
// to the magnetosphere: (4π/μ0)·v·B²·sin⁴(θ/2)·l0² [W] (Perreault & Akasofu
// 1978, converted from cgs).
func (w SolarWind) Epsilon() float64 {
	l0 := akasofuL * rEarth
	return 4 * math.Pi / mu0 * w.V * w.B * w.B * math.Pow(math.Sin(w.Clock/2), 4) * l0 * l0
}

// KineticPower is the wind's kinetic power through the magnetopause's
// cross-section, ½ρv³·π(R_mp·R_E)² [W].
func (w SolarWind) KineticPower() float64 {
	r := w.Magnetopause() * rEarth
	return 0.5 * w.N * mProton * w.V * w.V * w.V * math.Pi * r * r
}

// addColumn stacks one column's shells from the ground to top.
func (a Atmosphere) addColumn(b *circuit.Builder, col Column, top string) {
	for k, s := range a.columnShells(col) {
		lo, hi := col.Name+fmt.Sprint(k), col.Name+fmt.Sprint(k+1)
		if k == 0 {
			lo = "0"
		}
		if k == a.Layers-1 {
			hi = top
		}
		b.Resistor(fmt.Sprintf("R%s%d", col.Name, k), hi, lo, s.R)
		b.Capacitor(fmt.Sprintf("C%s%d", col.Name, k), hi, lo, s.C)
	}
}

// SolarWindCircuit is the layer-2 ladder (calibrated one-scale profile)
// split into the low-latitude column and the two half-caps, with the storms
// and the magnetospheric generator. With w == nil there is no generator: the
// caps' tops are tied to the ionosphere (the standard layer 2).
func (a Atmosphere) SolarWindCircuit(w *SolarWind, capFrac float64) (*circuit.Circuit, error) {
	s0, H := a.Calibrate()
	sigma := func(z float64) float64 { return s0 * math.Exp(z/H) }
	b := circuit.NewBuilder("Global circuit with the magnetospheric generator")
	a.addColumn(b, Column{Name: "low", Frac: 1 - capFrac, Sigma: sigma}, "ion")
	a.addColumn(b, Column{Name: "dawn", Frac: capFrac / 2, Sigma: sigma}, "dawntop")
	a.addColumn(b, Column{Name: "dusk", Frac: capFrac / 2, Sigma: sigma}, "dusktop")
	b.Add(circuit.Element{Name: "ISTORM", Kind: circuit.CurrentSource, Value: a.GlobalCurrent(), HasDC: true,
		Channel: exchange.Thermal, ChannelNote: "thunderstorms (latent heat)"}, "0", "ion")
	var u float64
	if w != nil {
		u = 2 * w.Potential() / (3 * math.Pi)
	}
	note := "solar-wind plasma flow (magnetospheric generator)"
	b.Add(circuit.Element{Name: "VDUSK", Kind: circuit.VoltageSource, Value: u, HasDC: true,
		Channel: exchange.Mechanical, ChannelNote: note}, "dusktop", "ion")
	b.Add(circuit.Element{Name: "VDAWN", Kind: circuit.VoltageSource, Value: -u, HasDC: true,
		Channel: exchange.Mechanical, ChannelNote: note}, "dawntop", "ion")
	if w != nil {
		b.Resistor("RPED", "dusktop", "dawntop", 32/(9*math.Pi*math.Pi*math.Pi*w.SigmaP))
	}
	return b.Build()
}

// SolarWindState is the operating point with the generator.
type SolarWindState struct {
	Wind            SolarWind
	RMP, ThetaC     float64 // standoff [R_E], cap boundary colatitude [rad]
	CapFrac         float64
	Phi, U          float64 // polar-cap potential, half-cap average [V]
	VI, VI0         float64 // ionospheric potential with and without the wind [V]
	JDawn, JDusk    float64 // half-cap air–earth current density / the no-wind value
	Joule, JouleAn  float64 // Pedersen heat from the circuit and (π/2)Σ_PΦ² [W]
	FairExtra       float64 // extra fair-weather heat in the caps from the wind [W]
	FairExtraAn     float64 // 2u²/R_half, R_half the resistance of one half-cap column
	FairCap0        float64 // fair-weather heat of the caps without the wind [W] (scale of FairExtra's round-off)
	InStorm, InWind float64 // inflow booked on the Thermal and Mechanical channels [W]
	Heat            float64 // all resistive heat [W]
	Ledger          float64 // engine OP ledger, relative residual
	Epsilon, Kin    float64 // Akasofu ε and the intercepted kinetic power [W]
}

// SolveSolarWind runs the operating points with and without the wind.
func (a Atmosphere) SolveSolarWind(w SolarWind) (SolarWindState, error) {
	s := SolarWindState{Wind: w, RMP: w.Magnetopause(), ThetaC: w.CapColatitude(), CapFrac: w.CapFraction(),
		Phi: w.Potential(), JouleAn: w.JouleAnalytic(), Epsilon: w.Epsilon(), Kin: w.KineticPower()}
	s.U = 2 * s.Phi / (3 * math.Pi)
	c0, err := a.SolarWindCircuit(nil, s.CapFrac)
	if err != nil {
		return s, err
	}
	op0, err := analysis.OP(c0, analysis.Options{})
	if err != nil {
		return s, err
	}
	c, err := a.SolarWindCircuit(&w, s.CapFrac)
	if err != nil {
		return s, err
	}
	op, err := analysis.OP(c, analysis.Options{})
	if err != nil {
		return s, err
	}
	s.VI0, _ = op0.Voltage("ion")
	s.VI, _ = op.Voltage("ion")
	i0, _ := op0.Element("Rdawn0")
	id, _ := op.Element("Rdawn0")
	ik, _ := op.Element("Rdusk0")
	s.JDawn = id.Current / i0.Current
	s.JDusk = ik.Current / i0.Current
	ped, _ := op.Element("RPED")
	s.Joule = ped.PowerAbsorbed
	var fair, fair0, rHalf float64
	for _, name := range []string{"dawn", "dusk"} {
		for k := 0; k < a.Layers; k++ {
			e, _ := op.Element(fmt.Sprintf("R%s%d", name, k))
			e0, _ := op0.Element(fmt.Sprintf("R%s%d", name, k))
			fair += e.PowerAbsorbed
			fair0 += e0.PowerAbsorbed
		}
	}
	s0, H := a.Calibrate()
	for _, sh := range a.columnShells(Column{Name: "dawn", Frac: s.CapFrac / 2,
		Sigma: func(z float64) float64 { return s0 * math.Exp(z/H) }}) {
		rHalf += sh.R
	}
	s.FairExtra = fair - fair0
	s.FairCap0 = fair0
	s.FairExtraAn = 2 * s.U * s.U / rHalf
	for _, row := range op.Ledger.Rows {
		if row.PowerW <= 0 {
			continue
		}
		switch row.Channel {
		case exchange.Thermal:
			s.InStorm += row.PowerW
		case exchange.Mechanical:
			s.InWind += row.PowerW
		}
	}
	s.Heat = op.Ledger.Dissipation
	s.Ledger = op.Ledger.RelativeResidual()
	return s, nil
}

// StandardWinds are the declared upstream states (typical values: quiet wind
// at 1 AU, a southward IMF interval, a strong storm; northward IMF for the
// contrast). Σ_P = 5 S, a sunlit-average cap conductance (declared).
func StandardWinds() []SolarWind {
	deg := math.Pi / 180
	return []SolarWind{
		{Name: "quiet, IMF dawn–dusk", V: 400e3, N: 5e6, B: 5e-9, Clock: 90 * deg, Dipole: 1, SigmaP: 5},
		{Name: "quiet, IMF northward", V: 400e3, N: 5e6, B: 5e-9, Clock: 0, Dipole: 1, SigmaP: 5},
		{Name: "IMF southward", V: 450e3, N: 5e6, B: 10e-9, Clock: 180 * deg, Dipole: 1, SigmaP: 5},
		{Name: "storm (CME)", V: 700e3, N: 20e6, B: 20e-9, Clock: 180 * deg, Dipole: 1, SigmaP: 10},
	}
}

func runSolarWind() error {
	a := StandardAtmosphere()
	fmt.Println("Layer 2 with the solar wind: the magnetospheric generator across the polar caps")
	fmt.Println("  dipole → magnetopause (Chapman–Ferraro, k 0.88) → cap sin²θc = R_E/R_mp; IMF → Φ (Boyle et al. 1997);")
	fmt.Println("  generator booked on the Mechanical channel (plasma flow), storms on Thermal; Pedersen sheet R_P = 32/(9π³Σ_P)")
	fmt.Println("  case                     v[km/s] n[cm⁻³] B[nT] clock  R_mp[R_E] θc[°] Φ[kV]  V_I[kV] (no wind)  J dawn/dusk    Joule[GW] (analytic)  storms[MW]  wind[GW]  ε[GW]  kinetic[GW]  ledger")
	report := func(w SolarWind) error {
		s, err := a.SolveSolarWind(w)
		if err != nil {
			return err
		}
		fmt.Printf("  %-24s %6.0f %6.1f %6.1f %5.0f°   %6.2f  %5.1f %6.1f  %7.2f (%6.2f)  %5.3f / %5.3f  %8.3f (%8.3f)   %7.1f  %8.3f %7.1f %9.0f  %.1g\n",
			w.Name, w.V/1e3, w.N/1e6, w.B/1e-9, w.Clock*180/math.Pi, s.RMP, s.ThetaC*180/math.Pi, s.Phi/1e3,
			s.VI/1e3, s.VI0/1e3, s.JDawn, s.JDusk, s.Joule/1e9, s.JouleAn/1e9, s.InStorm/1e6, s.InWind/1e9,
			s.Epsilon/1e9, s.Kin/1e9, s.Ledger)
		return nil
	}
	for _, w := range StandardWinds() {
		if err := report(w); err != nil {
			return err
		}
	}
	fmt.Println("  Earth's dipole weakened (layer 1: a reversal), southward IMF case; Φ scaled with R_mp (declared):")
	base := StandardWinds()[2]
	for _, m := range []float64{1, 0.5, 0.2, 0.05} {
		w := base
		w.Dipole = m
		w.Name = fmt.Sprintf("  dipole ×%g", m)
		if err := report(w); err != nil {
			return err
		}
	}
	s, err := a.SolveSolarWind(base)
	if err != nil {
		return err
	}
	fmt.Printf("  checks (IMF southward): V_I with − without wind %.1g V; extra cap fair-weather heat circuit %.4g W vs 2u²/R %.4g W;\n",
		s.VI-s.VI0, s.FairExtra, s.FairExtraAn)
	fmt.Printf("  wind inflow %.6g W = Pedersen %.6g W + extra fair-weather %.4g W (rel. %.1g); storms %.4g MW = V_I·I\n",
		s.InWind, s.Joule, s.FairExtra, math.Abs(s.InWind-s.Joule-s.FairExtra)/s.InWind, s.InStorm/1e6)
	fmt.Println("  standard prediction: the wind's flow pays for every joule (Joule < kinetic power; with a southward IMF component")
	fmt.Println("  Joule is 0.17–0.23 of Akasofu's ε, which counts reconnection only and is 0 for northward IMF, where the viscous")
	fmt.Println("  term still gives 2 GW); the IMF and the dipole only set the coupling; the dawn–dusk drop leaves the global V_I")
	fmt.Println("  unchanged and tilts the polar air–earth current by ±u/V_I")
	fmt.Println()
	return nil
}
