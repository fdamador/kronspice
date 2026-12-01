// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command us4936961_fuel_gas simulates S. A. Meyer, "Method for the
// production of a fuel gas", US 4,936,961 (1990): the Fig. 1 circuit
// driving the Example I water capacitor, as a bare-electrode cell and as a
// cell with insulating paint, and asks the patent's question, whether high
// voltage at low current makes more gas per joule than Faraday's law
// allows. Every number is printed beside the Faraday ceiling.
//
//	go run ./examples/stanley_meyer/us4936961_fuel_gas [-quick] [-out DIR]
package main

import (
	"flag"
	"fmt"
	"io"
	"math"
	"os"
	"path/filepath"
	"runtime"
	"strings"
	"sync"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

var evolveGA bool

func main() {
	quick := flag.Bool("quick", false, "short runs (tests, smoke checks)")
	flag.BoolVar(&evolveGA, "evolve", false, "also run the genetic search (Part 8)")
	out := flag.String("out", filepath.Join("examples", "stanley_meyer", "us4936961_fuel_gas", "data"), "CSV directory")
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

// Case is one cell construction.
type Case struct {
	Name string
	Cell common.Cell
}

// Cases are the user's two capacitor cells, with a third: (1) bare
// stainless electrodes, (2) two coats of 50 µm epoxy paint, and the
// repo's water-cell varactor plate (an aluminium inner electrode formed at
// 140 V, sparkgap_diodebridge part E). The water is part of the
// dielectric in all three.
func Cases(w common.Water, varactor bool) []Case {
	g := common.MeyerExampleI()
	ep := common.EpoxyPaint(50e-6)
	ox := common.AnodicOxide(140)
	return []Case{
		{"bare", common.Cell{Geom: g, Water: w, Iface: common.StainlessDefault(), Varactor: varactor}},
		{"epoxy", common.Cell{Geom: g, Water: w, Coat: &ep, Varactor: varactor}},
		{"Al oxide", common.Cell{Geom: g, Water: w, Coat: &ox, Varactor: varactor}},
	}
}

// Job is one run of a sweep, with its labels.
type Job struct {
	Label []string
	Run   common.Run
	Res   common.Result
	Err   error
}

// runAll runs the jobs on every CPU; results stay in job order.
func runAll(jobs []*Job) {
	n := runtime.NumCPU()
	ch := make(chan *Job)
	var wg sync.WaitGroup
	for i := 0; i < n; i++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			for j := range ch {
				j.Res, j.Err = j.Run.Steady(analysis.Options{})
			}
		}()
	}
	for _, j := range jobs {
		ch <- j
	}
	close(ch)
	wg.Wait()
}

func sizes(quick bool) (cycles, window, per int) {
	if quick {
		return 40, 10, 60
	}
	return 200, 40, 100
}

func report(w io.Writer, dir string, quick bool) error {
	cy, win, per := sizes(quick)
	fmt.Fprintf(w, "US 4,936,961 Fig. 1 — water fuel cell circuit (kronspice)\n")
	fmt.Fprintf(w, "Faraday ceilings: %.4f L/kJ at 1.481 V (no heat in), %.4f L/kJ at 1.229 V (absolute)\n\n", common.FaradayCeiling(), common.GibbsCeiling())

	// Part 1: the cells.
	c0 := common.MeyerFig1(common.Cell{Geom: common.MeyerExampleI(), Water: common.Tap})
	fmt.Fprintf(w, "Part 1. The cell as a capacitor (Example I: 0.5 in rod in 0.625 in tube, 4 in)\n")
	fmt.Fprintf(w, "  toroid Lp %.3g H, Ls %.3g H, k %.2f; chokes L1 = L2 = %.3g H (%.3g Ω)\n", c0.Lp, c0.Ls, c0.K, c0.L1, c0.R1)
	fmt.Fprintf(w, "  %-9s %-10s %10s %10s %10s %10s %12s\n", "cell", "water", "C_water", "R_water", "C_coat", "C_series", "RC water")
	for _, wa := range common.Grades() {
		for _, cs := range Cases(wa, false) {
			c := cs.Cell
			cc, cs2 := math.NaN(), c.WaterC()
			if c.Coat != nil {
				cc = c.CoatC()
				cs2 = 1 / (1/cc + 1/c.WaterC())
			}
			fmt.Fprintf(w, "  %-9s %-10.10s %10.4g %10.4g %10.4g %10.4g %12.4g\n", cs.Name, wa.Name, c.WaterC(), c.WaterR(), cc, cs2, c.WaterR()*c.WaterC())
		}
	}

	// Part 2: baseline, linear and with the varactors.
	var base []*Job
	for _, wa := range common.Grades() {
		for _, vr := range []bool{false, true} {
			for _, cs := range Cases(wa, vr) {
				base = append(base, &Job{Label: []string{cs.Name, wa.Name, fmt.Sprint(vr)},
					Run: common.Run{FuelCell: common.MeyerFig1(cs.Cell), Cycles: cy, Window: win, PerCycle: per}})
			}
		}
	}
	runAll(base)
	fmt.Fprintf(w, "\nPart 2. Patent drive (26 V, 10 kHz, 50 %%), each cell, linear and varactor\n")
	fmt.Fprintf(w, "  (Pin: generator power less the window's change of stored energy, i.e. the steady-state draw; drift = that change / generator energy)\n")
	hdr := "  %-9s %-10s %-5s %9s %9s %11s %11s %9s %10s %9s %9s %8s\n"
	fmt.Fprintf(w, hdr, "cell", "water", "var", "Vcell pk", "Vcell avg", "I cell [A]", "I gas [A]", "Pin [W]", "L/kJ", "V/e⁻", "ledger", "drift")
	rows := [][]string{{"cell", "water", "varactor", "vcell_peak_V", "vcell_mean_V", "icell_A", "ifaradaic_A", "pin_W", "litres_per_kJ", "volts_per_electron", "gas_L_per_h", "mismatch", "pgen_W", "storage_drift"}}
	for _, j := range base {
		rows = append(rows, row(w, j))
	}
	if err := writeCSV(filepath.Join(dir, "baseline.csv"), rows); err != nil {
		return err
	}

	// Part 3: high voltage, low current.
	volts := []float64{13, 26, 52, 104}
	rlims := []float64{0, 100, 1e3, 1e4, 1e5}
	waters := []common.Water{common.Distilled, common.Tap}
	if quick {
		volts, rlims, waters = []float64{26, 104}, []float64{0, 1e4}, []common.Water{common.Tap}
	}
	var hv []*Job
	for _, wa := range waters {
		for _, v := range volts {
			for _, rl := range rlims {
				f := common.MeyerFig1(Cases(wa, false)[0].Cell)
				f.V, f.Rlim = v, rl
				hv = append(hv, &Job{Label: []string{wa.Name, fmt.Sprint(v), fmt.Sprint(rl)}, Run: common.Run{FuelCell: f, Cycles: cy, Window: win, PerCycle: per}})
			}
		}
	}
	runAll(hv)
	fmt.Fprintf(w, "\nPart 3. High voltage, low current: bare cell, drive V × series limiter Rlim (US 4,798,661)\n")
	fmt.Fprintf(w, "  %-10s %6s %8s %9s %11s %9s %10s %9s %10s %10s\n", "water", "V", "Rlim", "Vcell pk", "I gas [A]", "Pin [W]", "L/kJ", "V/e⁻", "of ceiling", "gas L/h")
	rows = [][]string{{"water", "drive_V", "rlim_ohm", "vcell_peak_V", "ifaradaic_A", "pin_W", "litres_per_kJ", "volts_per_electron", "fraction_of_ceiling", "gas_L_per_h", "mismatch"}}
	best := 0.0
	for _, j := range hv {
		if j.Err != nil {
			fmt.Fprintf(w, "  %-10s %6s %8s  error: %v\n", j.Label[0], j.Label[1], j.Label[2], j.Err)
			continue
		}
		r := j.Res
		fr := r.Yield.LitresPerKJ / common.FaradayCeiling()
		best = math.Max(best, fr)
		fmt.Fprintf(w, "  %-10.10s %6s %8s %9.4g %11.4g %9.4g %10.4g %9.4g %10.4f %10.4g\n", j.Label[0], j.Label[1], j.Label[2], r.VcellPeak, r.Ifaradaic, r.Pin, r.Yield.LitresPerKJ, r.Yield.VoltsPerElectron, fr, common.GasPerHour(r))
		rows = append(rows, []string{j.Label[0], j.Label[1], j.Label[2], g(r.VcellPeak), g(r.Ifaradaic), g(r.Pin), g(r.Yield.LitresPerKJ), g(r.Yield.VoltsPerElectron), g(fr), g(common.GasPerHour(r)), g(r.Mismatch)})
	}
	fmt.Fprintf(w, "  best fraction of the 1.481 V ceiling in the sweep: %.4f\n", best)
	if err := writeCSV(filepath.Join(dir, "hv_lc_sweep.csv"), rows); err != nil {
		return err
	}

	// Part 4: frequency, against the circuit's own resonances.
	freqs := []float64{1e3, 2e3, 5e3, 1e4, 2e4, 5e4, 1e5}
	if quick {
		freqs = []float64{5e3, 2e4}
	}
	var fj []*Job
	for _, cs := range []Case{Cases(common.Distilled, false)[0], Cases(common.Distilled, false)[1]} {
		for _, f := range freqs {
			fc := common.MeyerFig1(cs.Cell)
			fc.F = f
			fj = append(fj, &Job{Label: []string{cs.Name, fmt.Sprint(f)}, Run: common.Run{FuelCell: fc, Cycles: cy, Window: win, PerCycle: per}})
		}
	}
	runAll(fj)
	fmt.Fprintf(w, "\nPart 4. Frequency sweep, distilled water (circuit resonances below)\n")
	for _, cs := range []Case{Cases(common.Distilled, false)[0], Cases(common.Distilled, false)[1]} {
		for _, r := range Resonances(common.MeyerFig1(cs.Cell)) {
			fmt.Fprintf(w, "  %-6s %-44s %10.4g Hz\n", cs.Name, r.Name, r.Hz)
		}
	}
	fmt.Fprintf(w, "  %-6s %9s %9s %9s %11s %10s %9s\n", "cell", "f [Hz]", "Vcell pk", "Pin [W]", "I gas [A]", "L/kJ", "V/e⁻")
	rows = [][]string{{"cell", "f_Hz", "vcell_peak_V", "pin_W", "ifaradaic_A", "litres_per_kJ", "volts_per_electron", "mismatch"}}
	for _, j := range fj {
		if j.Err != nil {
			fmt.Fprintf(w, "  %-6s %9s error: %v\n", j.Label[0], j.Label[1], j.Err)
			continue
		}
		r := j.Res
		fmt.Fprintf(w, "  %-6s %9s %9.4g %9.4g %11.4g %10.4g %9.4g\n", j.Label[0], j.Label[1], r.VcellPeak, r.Pin, r.Ifaradaic, r.Yield.LitresPerKJ, r.Yield.VoltsPerElectron)
		rows = append(rows, []string{j.Label[0], j.Label[1], g(r.VcellPeak), g(r.Pin), g(r.Ifaradaic), g(r.Yield.LitresPerKJ), g(r.Yield.VoltsPerElectron), g(r.Mismatch)})
	}
	if err := writeCSV(filepath.Join(dir, "frequency_sweep.csv"), rows); err != nil {
		return err
	}

	// Part 5: does the charge stay? The diode blocks the way back; the
	// cell's own paths discharge it.
	fmt.Fprintf(w, "\nPart 5. Hold after the pulses stop (diode blocking): self-discharge time constants\n")
	for _, wa := range common.Grades() {
		for _, cs := range Cases(wa, false) {
			fmt.Fprintf(w, "  %-9s %-10.10s water field τ = ε/σ = %.4g s; coat's own charge %.4g s\n", cs.Name, wa.Name, HoldTime(cs.Cell), CoatHold(cs.Cell))
		}
	}

	// Part 6: the molecule (Kron's water network).
	m, err := Molecule(MoleculeSpec{})
	if err != nil {
		return err
	}
	fmt.Fprintf(w, "\nPart 6. Kron's H2O network (examples/water_vibration) driven by the cell field\n")
	fmt.Fprintf(w, "  lowest mode (bend) %.1f cm⁻¹ = %.4g Hz; Meyer's 10 kHz is %.3g of it\n", m.BendCm, m.BendHz, 1e4/m.BendHz)
	fmt.Fprintf(w, "  O–H stretch per V/m (field along the dipole, charge 0.41 e on H): %.4g Å (max/min over 0.1–100 cm⁻¹: %.6f, quasi-static)\n", m.StretchPerVm, m.Flatness)
	fmt.Fprintf(w, "  %-36s %12s %14s %14s %14s\n", "field", "E [V/m]", "stretch [Å]", "energy [eV]", "of 5.1 eV bond")
	for _, f := range Fields() {
		s := m.StretchPerVm * f.E
		e := 0.5 * m.Kr * (s * 1e-10) * (s * 1e-10) / 1.602176634e-19
		fmt.Fprintf(w, "  %-36s %12.4g %14.4g %14.4g %14.4g\n", f.Name, f.E, s, e, e/5.1)
	}

	// Part 7: cavitation.
	if err := cavitationReport(w, dir, base, quick); err != nil {
		return err
	}

	// Part 8: genetic search (only when asked: it takes a while).
	if evolveGA {
		if err := evolveReport(w, dir, quick); err != nil {
			return err
		}
	}

	fmt.Fprintf(w, "\nStandard prediction: gas follows Faraday's law, %.4f L/kJ at most without heat from outside; every run above is below it.\n", common.FaradayCeiling())
	return nil
}

func row(w io.Writer, j *Job) []string {
	if j.Err != nil {
		fmt.Fprintf(w, "  %-9s %-10s %-5s error: %v\n", j.Label[0], j.Label[1], j.Label[2], j.Err)
		return append(append([]string{}, j.Label...), "error", strings.ReplaceAll(j.Err.Error(), ",", ";"))
	}
	r := j.Res
	vr := "no"
	if j.Label[2] == "true" {
		vr = "yes"
	}
	fmt.Fprintf(w, "  %-9s %-10.10s %-5s %9.4g %9.4g %11.4g %11.4g %9.4g %10.4g %9.4g %9.1e %8.2g\n", j.Label[0], j.Label[1], vr, r.VcellPeak, r.VcellMean, r.Icell, r.Ifaradaic, r.Pin, r.Yield.LitresPerKJ, r.Yield.VoltsPerElectron, r.Mismatch, r.Drift)
	return []string{j.Label[0], j.Label[1], j.Label[2], g(r.VcellPeak), g(r.VcellMean), g(r.Icell), g(r.Ifaradaic), g(r.Pin), g(r.Yield.LitresPerKJ), g(r.Yield.VoltsPerElectron), g(common.GasPerHour(r)), g(r.Mismatch), g(r.Pgen), g(r.Drift)}
}

func g(x float64) string { return fmt.Sprintf("%.6g", x) }

func writeCSV(path string, rows [][]string) error {
	var b strings.Builder
	for _, r := range rows {
		b.WriteString(strings.Join(r, ","))
		b.WriteByte('\n')
	}
	return os.WriteFile(path, []byte(b.String()), 0o644)
}
