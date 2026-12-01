// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command wo9207861_driver_circuits simulates S. A. Meyer, "Control and
// driver circuits for a hydrogen gas fuel producing cell", WO 92/07861
// (1992). The application describes, beside the cell of US 4,936,961:
//
//   - the voltage intensifier circuit (VIC): primary TX1, secondary TX2, a
//     blocking diode and the resonant charging chokes TX4 and TX5, with a
//     12 V primary and a 30:1 turns ratio giving about 360 V;
//   - an example cell 3.0 in long, a 0.5 in rod in a 0.75 in ID tube;
//   - a resonant scanning circuit with a phase-locked loop that holds the
//     cell at resonance, where "current draw is minimized" while the
//     voltage "tends to infinity";
//   - gas feedback that sets the gas rate by gating the pulse train.
//
// Each is computed here beside the standard prediction. Text read from the
// scanned application by OCR (README); page references are to that copy.
//
//	go run ./examples/stanley_meyer/wo9207861_driver_circuits [-quick]
package main

import (
	"flag"
	"fmt"
	"math"
	"os"
	"path/filepath"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

func main() {
	quick := flag.Bool("quick", false, "short runs")
	out := flag.String("out", filepath.Join("examples", "stanley_meyer", "wo9207861_driver_circuits", "data"), "CSV directory")
	flag.Parse()
	if err := os.MkdirAll(*out, 0o755); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
	if err := report(*out, *quick); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}

// WOCell is the application's example cell: 0.5 in rod, 0.75 in ID tube,
// 3.0 in long (1/8 in gap).
func WOCell() common.Coaxial {
	return common.Coaxial{A: 0.25 * common.Inch, B: 0.375 * common.Inch, L: 3 * common.Inch}
}

// VIC is the voltage intensifier circuit: the Fig. 1 circuit of
// US 4,936,961 (common.FuelCell) with the 12 V primary and the 30:1
// toroid of the application (secondary inductance 900 × the primary's).
func VIC(cell common.Cell) common.FuelCell {
	f := common.MeyerFig1(cell)
	f.V = 12
	f.Ls = 900 * f.Lp
	f.Rs *= 10 // 30:1 needs 10× the secondary turns of 3:1 on the same core (declared)
	return f
}

// Cells: the coated cell (the capacitor the VIC charges) and a bare one.
func Cells() []struct {
	Name string
	Cell common.Cell
} {
	ep := common.EpoxyPaint(50e-6)
	return []struct {
		Name string
		Cell common.Cell
	}{
		{"epoxy, distilled", common.Cell{Geom: WOCell(), Water: common.Distilled, Coat: &ep}},
		{"bare, tap", common.Cell{Geom: WOCell(), Water: common.Tap, Iface: common.StainlessDefault()}},
	}
}

func sizes(quick bool) (cycles, window, per int) {
	if quick {
		return 40, 10, 80
	}
	return 160, 40, 120
}

// Point is one frequency of the scan.
type Point struct {
	F                       float64
	VcellPeak, IgenRMS      float64
	Icell, Pin, LPerKJ      float64
	Ifaradaic, VPerElectron float64
}

func at(cell common.Cell, f float64, quick bool) (Point, error) {
	cy, win, per := sizes(quick)
	v := VIC(cell)
	v.F = f
	v.Tr = math.Min(1e-6, 0.02/f)
	r, err := common.Run{FuelCell: v, Cycles: cy, Window: win, PerCycle: per}.Steady(analysis.Options{})
	if err != nil {
		return Point{F: f}, err
	}
	return Point{F: f, VcellPeak: r.VcellPeak, IgenRMS: r.IgenRMS, Icell: r.Icell, Pin: r.Pin,
		LPerKJ: r.Yield.LitresPerKJ, Ifaradaic: r.Ifaradaic, VPerElectron: r.Yield.VoltsPerElectron}, nil
}

// Scan sweeps the drive frequency on a log grid.
func Scan(cell common.Cell, lo, hi float64, n int, quick bool) ([]Point, error) {
	pts := make([]Point, n)
	errs := make([]error, n)
	done := make(chan int)
	for i := 0; i < n; i++ {
		go func(i int) {
			f := lo * math.Pow(hi/lo, float64(i)/float64(n-1))
			pts[i], errs[i] = at(cell, f, quick)
			done <- i
		}(i)
	}
	for i := 0; i < n; i++ {
		<-done
	}
	for _, e := range errs {
		if e != nil {
			return pts, e
		}
	}
	return pts, nil
}

// Lock is the phase-locked loop's job done as a hill climb on the cell's
// peak voltage (the application's PLL holds the drive where the cell
// voltage peaks): start at f0, step by ratio, halve the step on each
// reversal.
func Lock(cell common.Cell, f0 float64, quick bool) (f float64, steps int, err error) {
	ratio := 1.5
	f = f0
	cur, err := at(cell, f, quick)
	if err != nil {
		return f, 0, err
	}
	dir := 1.0
	for steps = 0; steps < 40 && ratio > 1.005; steps++ {
		nf := f * math.Pow(ratio, dir)
		p, err := at(cell, nf, quick)
		if err != nil {
			return f, steps, err
		}
		if p.VcellPeak > cur.VcellPeak {
			f, cur = nf, p
			continue
		}
		dir = -dir
		ratio = math.Sqrt(ratio)
	}
	return f, steps, nil
}

func report(dir string, quick bool) error {
	fmt.Println("WO 92/07861 — control and driver circuits (kronspice)")
	fmt.Printf("Faraday ceiling %.4f L/kJ at 1.481 V\n\n", common.FaradayCeiling())
	n := 25
	if quick {
		n = 11
	}
	fmt.Println("Part 1. The VIC (12 V primary, 30:1, diode, chokes) on the 3 in cell: frequency scan 1 kHz – 1 MHz")
	rows := [][]string{{"cell", "f_Hz", "vcell_peak_V", "igen_rms_A", "icell_A", "pin_W", "i_far_A", "L_per_kJ"}}
	for _, c := range Cells() {
		fmt.Printf("  %s (water C %.3g pF, cell C %.3g pF)\n", c.Name, c.Cell.WaterC()*1e12, -1e12/(2*math.Pi*1e3*imag(c.Cell.Impedance(1e3))))
		v := VIC(c.Cell)
		cc := -1 / (2 * math.Pi * 1e3 * imag(c.Cell.Impedance(1e3)))
		leak := v.Ls*(1-v.K*v.K) + v.L1 + v.L2
		fmt.Printf("    natural tanks: coupling capacitor with the primary %.4g Hz; secondary with the cell %.4g Hz; leakage + chokes with the cell %.4g Hz\n",
			1/(2*math.Pi*math.Sqrt(10e-6*v.Lp)), 1/(2*math.Pi*math.Sqrt(v.Ls*cc)), 1/(2*math.Pi*math.Sqrt(leak*cc)))
		pts, err := Scan(c.Cell, 1e3, 1e6, n, quick)
		if err != nil {
			return err
		}
		fmt.Printf("    %10s %10s %10s %10s %10s %10s\n", "f [Hz]", "Vcell pk", "Igen rms", "Pin [W]", "L/kJ", "V/e")
		kv, ki := 0, 0
		for i, p := range pts {
			fmt.Printf("    %10.4g %10.4g %10.4g %10.4g %10.4g %10.4g\n", p.F, p.VcellPeak, p.IgenRMS, p.Pin, p.LPerKJ, p.VPerElectron)
			rows = append(rows, []string{c.Name, g(p.F), g(p.VcellPeak), g(p.IgenRMS), g(p.Icell), g(p.Pin), g(p.Ifaradaic), g(p.LPerKJ)})
			if p.VcellPeak > pts[kv].VcellPeak {
				kv = i
			}
			if p.IgenRMS < pts[ki].IgenRMS {
				ki = i
			}
		}
		fmt.Printf("    cell voltage peaks at %.4g Hz (%.4g V); generator current is least at %.4g Hz (%.4g A rms; %.4g A at the voltage peak)\n",
			pts[kv].F, pts[kv].VcellPeak, pts[ki].F, pts[ki].IgenRMS, pts[kv].IgenRMS)
		f, steps, err := Lock(c.Cell, 2e3, quick)
		if err != nil {
			return err
		}
		fmt.Printf("    PLL (hill climb on the cell voltage from 2 kHz): locks at %.4g Hz in %d steps\n", f, steps)
	}
	fmt.Println("  Standard prediction: a series LC driven through a transformer peaks in voltage at its resonance,")
	fmt.Println("  bounded by Q (losses) and by the diode, never infinite; the generator current there is set by the")
	fmt.Println("  losses the drive replaces each cycle, and the gas by the Faradaic current alone.")
	if err := writeCSV(filepath.Join(dir, "scan.csv"), rows); err != nil {
		return err
	}

	fmt.Println("\nPart 2. Gas feedback by gating (bare cell, tap water, 10 kHz): gas rate against the gate fraction")
	rows = [][]string{{"gate_on", "gate_off", "fraction", "i_far_A", "gas_mL_per_h", "L_per_kJ"}}
	cy, win, per := sizes(quick)
	c := Cells()[1].Cell
	var base float64
	for _, gt := range [][2]int{{0, 0}, {16, 4}, {10, 10}, {5, 15}, {2, 18}} {
		v := VIC(c)
		v.GateOn, v.GateOff = gt[0], gt[1]
		r, err := common.Run{FuelCell: v, Cycles: cy, Window: cy / 2, PerCycle: per}.Steady(analysis.Options{})
		if err != nil {
			return err
		}
		_ = win
		frac := 1.0
		if gt[0] > 0 {
			frac = float64(gt[0]) / float64(gt[0]+gt[1])
		} else {
			base = r.Ifaradaic
		}
		fmt.Printf("  gate %2d on / %2d off (%.2f): I_F %.4g A (%.3f of continuous), %.4g mL/h, %.4g L/kJ\n",
			gt[0], gt[1], frac, r.Ifaradaic, r.Ifaradaic/base, 1e3*common.GasPerHour(r), r.Yield.LitresPerKJ)
		rows = append(rows, []string{fmt.Sprint(gt[0]), fmt.Sprint(gt[1]), g(frac), g(r.Ifaradaic), g(1e3 * common.GasPerHour(r)), g(r.Yield.LitresPerKJ)})
	}
	fmt.Println("  Gating throttles the gas, as the application says, but not in proportion: behind the diode the double layers")
	fmt.Println("  (about 0.3 mF) keep electrolysing through the off-time from their own charge. Gas per joule rises as the gate")
	fmt.Println("  closes because the drive's losses (windings, diode, the cell's water) are paid only while pulses run; the")
	fmt.Println("  best gated point is still a few per cent of Faraday's ceiling, and every joule of it came from the generator.")
	return writeCSV(filepath.Join(dir, "gating.csv"), rows)
}

func g(x float64) string { return fmt.Sprintf("%.6g", x) }

func writeCSV(path string, rows [][]string) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	for _, r := range rows {
		for i, c := range r {
			if i > 0 {
				fmt.Fprint(f, ",")
			}
			fmt.Fprintf(f, "%q", c)
		}
		fmt.Fprintln(f)
	}
	return f.Close()
}
