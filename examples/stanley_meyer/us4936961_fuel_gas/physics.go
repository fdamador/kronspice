// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"math/cmplx"
	"os"
	"path/filepath"
	"strings"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
	"github.com/fdamador/kronspice/netlist"
)

// Resonance is one of the circuit's natural frequencies.
type Resonance struct {
	Name string
	Hz   float64
}

// Resonances are the Fig. 1 circuit's lumped resonances for the cell's
// series capacitance: the chokes alone (Meyer's "resonant charging
// choke") and the chokes plus the toroid secondary's leakage and its
// whole inductance.
func Resonances(f common.FuelCell) []Resonance {
	c := f.Cell.WaterC()
	if f.Cell.Coat != nil {
		c = 1 / (1/c + 1/f.Cell.CoatC())
	}
	lc := f.L1 + f.L2
	leak := (1 - f.K*f.K) * f.Ls
	r := func(l float64) float64 { return 1 / (2 * math.Pi * math.Sqrt(l*c)) }
	return []Resonance{
		{"chokes L1 + L2 with the cell", r(lc)},
		{"chokes + secondary leakage (1 − k²)Ls", r(lc + leak)},
		{"chokes + whole secondary Ls", r(lc + f.Ls)},
	}
}

// HoldTime is how long the water itself keeps a field once the pulses
// stop (the diode blocks discharge back into the circuit): every layer of
// the stack relaxes on its own, the water in ε/σ whatever coats it, so the
// water's field cannot outlast ε/σ. A coat holds its own charge for
// ε_c·ρ_c, which keeps the paint charged, not the water.
func HoldTime(c common.Cell) float64 { return c.WaterR() * c.WaterC() }

// CoatHold is the coat's own relaxation time ε_c·ρ_c [s] (0 if bare).
func CoatHold(c common.Cell) float64 {
	if c.Coat == nil {
		return 0
	}
	return c.CoatR() * c.CoatC()
}

// MoleculeSpec chooses the netlist and charge for Part 6.
type MoleculeSpec struct {
	Path    string  // h2o.cir; default examples/water_vibration/netlists/h2o.cir
	ChargeH float64 // partial charge on each H [e]; default 0.41 (declared, SPC-type)
}

// MoleculeResult is the Kron network's quasi-static response.
type MoleculeResult struct {
	BendCm, BendHz float64
	StretchPerVm   float64 // O–H bond stretch per V/m along the dipole [Å]
	Flatness       float64 // max/min of the stretch from 1e-3 to 100 cm⁻¹
	Kr             float64 // stretch force constant [N/m]
}

// Kron's water network units (examples/water_vibration): C in u, L in
// Å/mdyn, so voltage is velocity [Å per time unit] and current force
// [mdyn]; the time unit is √(u·Å/mdyn).
const (
	amu     = 1.66053906660e-27
	mdyn    = 1e-8
	angst   = 1e-10
	wavenum = 8185.679725 // circuit Hz → cm⁻¹ (water_vibration)
	cLight  = 2.99792458e10
	eCharge = 1.602176634e-19
)

// Molecule drives Kron's H2O network with the force of a uniform field
// along the molecule's dipole axis (+q on each H, −2q on O, so no net
// force and no torque) and reads the O–H stretch r1 from the network's
// own bond node: its voltage is the stretch rate.
func Molecule(s MoleculeSpec) (MoleculeResult, error) {
	var m MoleculeResult
	if s.Path == "" {
		s.Path = filepath.Join(repoRoot(), "examples", "water_vibration", "netlists", "h2o.cir")
	}
	if s.ChargeH == 0 {
		s.ChargeH = 0.41
	}
	src, err := os.ReadFile(s.Path)
	if err != nil {
		return m, err
	}
	var b strings.Builder
	for _, ln := range strings.Split(string(src), "\n") {
		l := strings.ToLower(strings.TrimSpace(ln))
		if strings.HasPrefix(l, ".ac") || strings.HasPrefix(l, ".end") {
			continue
		}
		b.WriteString(ln + "\n")
	}
	// 1 mdyn per unit charge: the field enters as the force q·E.
	b.WriteString("IF_h1 0 h1y AC 1\nIF_h2 0 h2y AC 1\nIF_o 0 oy AC -2\n.end\n")
	d, err := netlist.ParseString(b.String())
	if err != nil {
		return m, err
	}
	c, err := circuit.FromDeck(d)
	if err != nil {
		return m, err
	}
	k := wavenum // circuit Hz × 8185.68 = cm⁻¹ (netlist header)
	// The bend, from the network's lowest peak in the bond's response.
	r, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 4001, FStart: 500 / k, FStop: 4500 / k}, analysis.Options{})
	if err != nil {
		return m, err
	}
	v, ok := r.NodeVoltage("r1_s3")
	if !ok {
		return m, fmt.Errorf("bond node r1_s3 missing in %s", s.Path)
	}
	// Kinetic response Σ m|v|² (as water_vibration's Spectrum): the
	// symmetric field excites the A1 modes, bend and symmetric stretch.
	mass := map[string]float64{"ox": 15.9949146196, "oy": 15.9949146196, "h1x": 1.00782503223, "h1y": 1.00782503223, "h2x": 1.00782503223, "h2y": 1.00782503223}
	kin := make([]float64, len(r.Freq))
	for nd, mm := range mass {
		vv, ok := r.NodeVoltage(nd)
		if !ok {
			return m, fmt.Errorf("node %s missing in %s", nd, s.Path)
		}
		for i := range vv {
			a := cmplx.Abs(vv[i])
			kin[i] += mm * a * a
		}
	}
	_ = v
	j := -1
	for i := 1; i+1 < len(kin); i++ {
		if kin[i] > kin[i-1] && kin[i] >= kin[i+1] {
			j = i
			break
		}
	}
	if j < 0 {
		return m, fmt.Errorf("no resonance found in %s", s.Path)
	}
	m.BendCm = r.Freq[j] * k
	m.BendHz = m.BendCm * cLight
	// Quasi-static stretch: displacement = velocity/(jω).
	lo, hi := math.Inf(1), 0.0
	var st float64
	for _, cm := range []float64{0.1, 1, 10, 100} {
		fc := cm / k
		r, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 1, FStart: fc, FStop: fc}, analysis.Options{})
		if err != nil {
			return m, err
		}
		v, _ := r.NodeVoltage("r1_s3")
		x := cmplx.Abs(v[0] / complex(0, 2*math.Pi*fc)) // Å per mdyn per unit charge
		lo, hi = math.Min(lo, x), math.Max(hi, x)
		if cm == 1 {
			st = x
		}
	}
	m.Flatness = hi / lo
	m.StretchPerVm = st * s.ChargeH * eCharge / mdyn // Å per V/m
	m.Kr = 7.671151 * mdyn / angst                   // f_r of the netlist's force field
	return m, nil
}

// Field is one electric field the molecule might see.
type Field struct {
	Name string
	E    float64 // [V/m]
}

// Fields are the fields of the Example I cell: the bulk water at the
// patent's drive, at the diode's 600 V, and the electrode double layer
// (≈ 1 V across a 0.3 nm compact layer, declared), where electrolysis
// actually takes place.
func Fields() []Field {
	gap := common.MeyerExampleI().Gap()
	return []Field{
		{"bulk water, 78 V across the gap", 78 / gap},
		{"bulk water, 600 V across the gap", 600 / gap},
		{"compact double layer, 1 V / 0.3 nm", 1 / 0.3e-9},
		{"water breakdown (~70 MV/m, µs pulses)", 7e7},
	}
}

// repoRoot finds the module root from the working directory.
func repoRoot() string {
	d, _ := os.Getwd()
	for i := 0; i < 8; i++ {
		if _, err := os.Stat(filepath.Join(d, "go.mod")); err == nil {
			return d
		}
		d = filepath.Dir(d)
	}
	return "."
}
