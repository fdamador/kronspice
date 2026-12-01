// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command us5149407_enhanced_release simulates S. A. Meyer, "Process and
// apparatus for the production of fuel gas and the enhanced release of
// thermal energy from such gas", US 5,149,407 (1992). The patent keeps the
// circuit and Example I of US 4,936,961 and adds three claims, each
// computed here beside the standard prediction:
//
//  1. Step charging: "an increasing voltage ... step-like charging effect"
//     on the water capacitor, pulse by pulse (col. 5–6).
//
//  2. The gated pulse train (Fig. 7): bursts of pulses with gaps, the gas
//     rate set by the number of pulses.
//
//  3. Enhanced thermal release: the gas, primed by laser and ionized in a
//     resonant cavity, releases "thermal explosive energy" beyond the
//     ordinary (col. 3). The books of the whole loop, electrical input to
//     the cell, laser and ionizer input, heat out of the flame.
//
//     go run ./examples/stanley_meyer/us5149407_enhanced_release [-quick]
package main

import (
	"flag"
	"fmt"
	"io"
	"math"
	"os"
	"path/filepath"
	"strings"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

func main() {
	quick := flag.Bool("quick", false, "short runs")
	out := flag.String("out", filepath.Join("examples", "stanley_meyer", "us5149407_enhanced_release", "data"), "CSV directory")
	flag.Parse()
	if err := os.MkdirAll(*out, 0o755); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
	if err := report(os.Stdout, *out, *quick); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}

func sizes(quick bool) (int, int, int) {
	if quick {
		return 40, 10, 60
	}
	return 200, 40, 100
}

// Step runs the first n pulses into a cell from rest (the whole run is
// the window, so Pgen covers every pulse).
func Step(c common.Cell, n int, quick bool) (common.Result, error) {
	_, _, per := sizes(quick)
	r := common.Run{FuelCell: common.MeyerFig1(c), Cycles: n, Window: n, PerCycle: per}
	return r.Measure(analysis.Options{})
}

// Thermal is the books of the whole US 5,149,407 loop per mole of H2.
type Thermal struct {
	ElectricJ  float64 // electrical input to the cell per mole H2 (from the run)
	IonizeFrac float64 // fraction of H and O atoms ionized in the "resonant cavity"
	LaserEff   float64 // wall-plug efficiency of the priming laser / ionizer
	HeatOutJ   float64 // heat out of the flame per mole H2
	InputJ     float64 // all energy in per mole H2
	COP        float64 // heat out / energy in
}

const (
	ionH  = 13.598 * 96485.33212 // first ionization energy of H, J/mol
	ionO  = 13.618 * 96485.33212 // of O
	dissH = 435.78e3             // H2 → 2H, J/mol (bond enthalpy, 298 K)
	dissO = 498.36e3             // O2 → 2O
)

// Loop is the thermal ledger. Ionizing a fraction x of the atoms of 1 mol
// H2 + ½ mol O2 takes, beyond splitting the molecules, x·(2·ion_H +
// ion_O) from the laser (at efficiency η); all of it returns as heat when
// the ions recombine and the atoms combine to water, so the flame gives
// ΔH_HHV + that ionization energy (+ dissociation, likewise returned).
// Energy is conserved through every step: the heat out can never exceed
// what went in through the cell and the laser.
func Loop(electricJ, x, eta float64) Thermal {
	t := Thermal{ElectricJ: electricJ, IonizeFrac: x, LaserEff: eta}
	excite := x * (dissH + 0.5*dissO + 2*ionH + ionO)
	t.InputJ = electricJ + excite/eta
	t.HeatOutJ = common.EnthalpyH2O + excite
	t.COP = t.HeatOutJ / t.InputJ
	return t
}

func report(w io.Writer, dir string, quick bool) error {
	cy, win, per := sizes(quick)
	fmt.Fprintf(w, "US 5,149,407 — fuel gas with enhanced release of thermal energy (kronspice)\n")

	// 1. Step charging.
	n := 30
	if quick {
		n = 10
	}
	ep := common.EpoxyPaint(50e-6)
	cells := []struct {
		name string
		c    common.Cell
	}{
		{"epoxy, ultrapure", common.Cell{Geom: common.MeyerExampleI(), Water: common.Ultrapure, Coat: &ep}},
		{"bare, ultrapure", common.Cell{Geom: common.MeyerExampleI(), Water: common.Ultrapure, Iface: common.StainlessDefault()}},
	}
	fmt.Fprintf(w, "\nPart 1. Step charging: the cell's peak voltage pulse by pulse from rest (26 V, 10 kHz)\n")
	rows := [][]string{{"cell", "pulse", "vcell_peak_V"}}
	for _, x := range cells {
		r, err := Step(x.c, n, quick)
		if err != nil {
			return err
		}
		fmt.Fprintf(w, "  %-18s", x.name)
		for k, v := range r.PeakPerPeriod {
			if k < 12 || k == len(r.PeakPerPeriod)-1 {
				fmt.Fprintf(w, " %6.1f", v)
			}
			rows = append(rows, []string{x.name, fmt.Sprint(k + 1), g(v)})
		}
		cs := x.c.WaterC()
		if x.c.Coat != nil {
			cs = 1 / (1/cs + 1/x.c.CoatC())
		}
		vEnd := r.PeakPerPeriod[len(r.PeakPerPeriod)-1]
		fmt.Fprintf(w, " V\n  %-18s stored ½CV² %.4g µJ after %d pulses; generator energy %.4g µJ\n", "", 0.5*cs*vEnd*vEnd*1e6, n, r.Pgen*float64(n)/1e4*1e6)
	}
	fmt.Fprintf(w, "  Standard prediction: the chokes and the cell are a resonant charging circuit, so the first pulse rings the cell\n  up to about twice the secondary's step; the diode's recovery charge and junction capacitance then let it settle to\n  the level each pulse restores. Charge is held only as long as the cell's own leakage allows (ε/σ for the water).\n")
	if err := writeCSV(filepath.Join(dir, "step_charging.csv"), rows); err != nil {
		return err
	}

	// 2. Gated pulse train.
	gates := [][2]int{{0, 0}, {10, 10}, {5, 15}, {2, 18}, {1, 19}}
	if quick {
		gates = gates[:2]
	}
	var runs []common.Run
	for _, gt := range gates {
		c := common.Cell{Geom: common.MeyerExampleI(), Water: common.Distilled, Iface: common.StainlessDefault()}
		f := common.MeyerFig1(c)
		f.GateOn, f.GateOff = gt[0], gt[1]
		runs = append(runs, common.Run{FuelCell: f, Cycles: cy, Window: win, PerCycle: per})
	}
	res, errs := common.SteadyAll(runs, analysis.Options{})
	fmt.Fprintf(w, "\nPart 2. Gated pulse train, bare cell, distilled water\n")
	fmt.Fprintf(w, "  %-12s %8s %11s %10s %9s %10s %9s\n", "gate on/off", "duty", "I gas [A]", "gas L/h", "Pin [W]", "L/kJ", "V/e⁻")
	rows = [][]string{{"gate_on", "gate_off", "mean_duty", "ifaradaic_A", "gas_L_per_h", "pin_W", "litres_per_kJ", "volts_per_electron"}}
	best := 0.0
	for i, gt := range gates {
		if errs[i] != nil {
			fmt.Fprintf(w, "  %3d/%-8d error: %v\n", gt[0], gt[1], errs[i])
			continue
		}
		r := res[i]
		name := "continuous"
		if gt[0] > 0 {
			name = fmt.Sprintf("%d/%d", gt[0], gt[1])
		}
		fmt.Fprintf(w, "  %-12s %8.3f %11.4g %10.4g %9.4g %10.4g %9.4g\n", name, runs[i].DutyMean(), r.Ifaradaic, common.GasPerHour(r), r.Pin, r.Yield.LitresPerKJ, r.Yield.VoltsPerElectron)
		rows = append(rows, []string{fmt.Sprint(gt[0]), fmt.Sprint(gt[1]), g(runs[i].DutyMean()), g(r.Ifaradaic), g(common.GasPerHour(r)), g(r.Pin), g(r.Yield.LitresPerKJ), g(r.Yield.VoltsPerElectron)})
		if !math.IsNaN(r.Yield.LitresPerKJ) {
			best = math.Max(best, r.Yield.LitresPerKJ)
		}
	}
	if err := writeCSV(filepath.Join(dir, "gated.csv"), rows); err != nil {
		return err
	}

	// 3. Thermal ledger of the whole loop.
	eMol := 1e3 * common.GasLitresSTP(1) / best // J of electricity per mol H2 at the best yield
	fmt.Fprintf(w, "\nPart 3. Thermal release: the loop's books per mole of H2 (cell at its best Part 2 yield, %.4g L/kJ: %.4g kJ/mol)\n", best, eMol/1e3)
	fmt.Fprintf(w, "  Combustion to liquid water returns ΔH = %.2f kJ/mol (LHV %.2f); ionizing and splitting the gas first adds\n  energy that the flame returns, and no more.\n", common.EnthalpyH2O/1e3, common.LowerHeatingH2/1e3)
	fmt.Fprintf(w, "  %10s %10s %14s %14s %8s\n", "ionized", "laser η", "in [kJ/mol]", "heat [kJ/mol]", "COP")
	rows = [][]string{{"ionized_fraction", "laser_eff", "input_J_per_mol", "heat_J_per_mol", "cop"}}
	for _, x := range []float64{0, 0.01, 0.1, 1} {
		for _, eta := range []float64{0.01, 0.3, 1} {
			if x == 0 && eta != 1 {
				continue
			}
			t := Loop(eMol, x, eta)
			fmt.Fprintf(w, "  %10.2f %10.2f %14.4g %14.4g %8.4f\n", x, eta, t.InputJ/1e3, t.HeatOutJ/1e3, t.COP)
			rows = append(rows, []string{g(x), g(eta), g(t.InputJ), g(t.HeatOutJ), g(t.COP)})
		}
	}
	ideal := 2 * common.Faraday * common.ThermoneutralVoltage()
	for _, x := range []float64{0, 1} {
		t := Loop(ideal, x, 1)
		fmt.Fprintf(w, "  ideal cell (1.481 V per electron), lossless laser, ionized %.0f: in %.4g kJ/mol, heat %.4g kJ/mol, COP %.6f\n", x, t.InputJ/1e3, t.HeatOutJ/1e3, t.COP)
	}
	fmt.Fprintf(w, "  The heat out is the energy put in, at best: the flame returns the ionization and dissociation energy, never more.\n")
	return writeCSV(filepath.Join(dir, "thermal.csv"), rows)
}

func g(x float64) string { return fmt.Sprintf("%.6g", x) }

func writeCSV(path string, rows [][]string) error {
	var b strings.Builder
	for _, r := range rows {
		b.WriteString(strings.Join(r, ",") + "\n")
	}
	return os.WriteFile(path, []byte(b.String()), 0o644)
}
