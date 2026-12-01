// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command us4798661_voltage_control simulates S. A. Meyer, "Gas generator
// voltage control circuit", US 4,798,661 (1989). The patent controls the
// gas rate "by varying the amplitude of the voltage and/or the pulse
// repetition rate" (abstract), with the current restricted, and calls the
// process "voltage dependant/current restricted", against Faraday's law,
// which it quotes: the yield is "dependant on current and independant of
// voltage" (col. 2). It also states that the plate spacing sets the rate
// (more spacing, less gas, col. 2).
//
// Each knob (amplitude, pulse rate, duty, spacing) is turned on the Fig. 1
// circuit of US 4,936,961 with a current restriction, and every run's
// input is split into where it goes: the Gibbs energy carried by the gas,
// the electrodes' overpotential, the water's ohmic heat and the circuit.
//
//	go run ./examples/stanley_meyer/us4798661_voltage_control [-quick]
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
	out := flag.String("out", filepath.Join("examples", "stanley_meyer", "us4798661_voltage_control", "data"), "CSV directory")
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

// Knob is one control setting.
type Knob struct {
	Name  string
	Value float64
	Run   common.Run
}

// Rlim is the declared current restriction: 1 kΩ in series with the cell.
const Rlim = 1e3

func base(w common.Water, gapIn float64, quick bool) common.Run {
	g := common.MeyerExampleI()
	g.B = g.A + gapIn*common.Inch
	c := common.Cell{Geom: g, Water: w, Iface: common.StainlessDefault()}
	f := common.MeyerFig1(c)
	f.Rlim = Rlim
	cy, win, per := 200, 40, 100
	if quick {
		cy, win, per = 40, 10, 60
	}
	return common.Run{FuelCell: f, Cycles: cy, Window: win, PerCycle: per}
}

// Knobs turns one knob at a time about the patent's drive (26 V, 10 kHz,
// 50 %, Example I gap 1/16 in).
func Knobs(w common.Water, quick bool) []Knob {
	var ks []Knob
	amps := []float64{6.5, 13, 26, 52, 104}
	rates := []float64{2.5e3, 5e3, 1e4, 2e4, 4e4}
	duties := []float64{0.1, 0.3, 0.5, 0.7, 0.9}
	gaps := []float64{1.0 / 32, 1.0 / 16, 1.0 / 8, 1.0 / 4}
	if quick {
		amps, rates, duties, gaps = []float64{13, 52}, []float64{1e4}, []float64{0.5}, []float64{1.0 / 16, 1.0 / 4}
	}
	for _, v := range amps {
		r := base(w, 1.0/16, quick)
		r.V = v
		ks = append(ks, Knob{"amplitude [V]", v, r})
	}
	for _, f := range rates {
		r := base(w, 1.0/16, quick)
		r.F = f
		ks = append(ks, Knob{"pulse rate [Hz]", f, r})
	}
	for _, d := range duties {
		r := base(w, 1.0/16, quick)
		r.D = d
		r.Tr = math.Min(1e-6, 0.05*math.Min(d, 1-d)/r.F)
		ks = append(ks, Knob{"duty", d, r})
	}
	for _, g := range gaps {
		ks = append(ks, Knob{"plate gap [in]", g, base(w, g, quick)})
	}
	return ks
}

func report(w io.Writer, dir string, quick bool) error {
	fmt.Fprintf(w, "US 4,798,661 — gas generator voltage control (kronspice)\n")
	fmt.Fprintf(w, "Fig. 1 circuit of US 4,936,961, bare stainless cell, %g Ω current restriction; one knob at a time about 26 V, 10 kHz, 50 %%, 1/16 in.\n", Rlim)
	fmt.Fprintf(w, "Faraday: 0.6272 L of H2 + O2 per A·h; ceiling %.4f L/kJ.\n", common.FaradayCeiling())
	rows := [][]string{{"water", "knob", "value", "vcell_peak_V", "ifaradaic_A", "gas_L_per_h", "pin_W", "litres_per_kJ", "volts_per_electron", "chemical_W", "overpotential_W", "water_W", "limiter_W", "circuit_W", "mismatch"}}
	waters := []common.Water{common.Distilled, common.Tap}
	if quick {
		waters = waters[1:]
	}
	for _, wa := range waters {
		ks := Knobs(wa, quick)
		runs := make([]common.Run, len(ks))
		for i, k := range ks {
			runs[i] = k.Run
		}
		res, errs := common.SteadyAll(runs, analysis.Options{})
		fmt.Fprintf(w, "\n%s\n", wa.Name)
		fmt.Fprintf(w, "  %-16s %9s %9s %11s %10s %9s %9s %8s | %8s %8s %8s %8s %8s\n", "knob", "value", "Vcell pk", "I gas [A]", "gas L/h", "Pin [W]", "L/kJ", "V/e⁻", "chem %", "η %", "water %", "Rlim %", "circ %")
		for i, k := range ks {
			if errs[i] != nil {
				fmt.Fprintf(w, "  %-16s %9.4g error: %v\n", k.Name, k.Value, errs[i])
				continue
			}
			r := res[i]
			s := common.EnergySplit(r)
			pc := func(x float64) float64 { return 100 * x / r.Pin }
			fmt.Fprintf(w, "  %-16s %9.4g %9.4g %11.4g %10.4g %9.4g %9.4g %8.4g | %8.2f %8.2f %8.2f %8.2f %8.2f\n", k.Name, k.Value, r.VcellPeak, r.Ifaradaic, common.GasPerHour(r), r.Pin, r.Yield.LitresPerKJ, r.Yield.VoltsPerElectron, pc(s.Chemical), pc(s.Overpotential), pc(s.Water), pc(s.Limiter), pc(s.Circuit))
			rows = append(rows, []string{wa.Name, k.Name, g(k.Value), g(r.VcellPeak), g(r.Ifaradaic), g(common.GasPerHour(r)), g(r.Pin), g(r.Yield.LitresPerKJ), g(r.Yield.VoltsPerElectron), g(s.Chemical), g(s.Overpotential), g(s.Water), g(s.Limiter), g(s.Circuit), g(r.Mismatch)})
		}
	}
	fmt.Fprintf(w, "\nEvery knob changes the gas rate only through the Faradaic current it drives (gas = 0.6272 L/A·h × I_F), and\n")
	fmt.Fprintf(w, "every rise in voltage raises the volts paid per electron: the Gibbs share (chem %%) is the gas's part of the input.\n")
	return writeCSV(filepath.Join(dir, "knobs.csv"), rows)
}

func g(x float64) string { return fmt.Sprintf("%.6g", x) }

func writeCSV(path string, rows [][]string) error {
	var b strings.Builder
	for _, r := range rows {
		b.WriteString(strings.Join(r, ",") + "\n")
	}
	return os.WriteFile(path, []byte(b.String()), 0o644)
}
