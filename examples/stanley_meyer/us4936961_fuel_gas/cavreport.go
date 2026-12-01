// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"io"
	"math"
	"path/filepath"

	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

// CavitationField is the uniform water field whose declared
// electrostrictive pressure reaches Shneider & Pekker's −30 MPa [V/m].
func CavitationField(w common.Water) float64 {
	return math.Sqrt(2 * common.CavitationTension / (common.Eps0 * common.EstrictFactor * w.EpsR))
}

func cavitationReport(w io.Writer, dir string, base []*Job, quick bool) error {
	g := common.MeyerExampleI()
	fmt.Fprintf(w, "\nPart 7. Cavitation: electrostriction, the cell's acoustic modes, bubble resonance\n")
	for _, m := range common.AcousticModes(g) {
		fmt.Fprintf(w, "  acoustic %-40s %10.4g Hz\n", m.Name, m.Hz)
	}
	for _, r := range []float64{20e-6, 50e-6, 100e-6, 1e-3} {
		fmt.Fprintf(w, "  common.Minnaert, bubble R0 = %-8.3g m  %10.4g Hz\n", r, common.Minnaert(r))
	}
	fmt.Fprintf(w, "  bubble that rings at Meyer's 10 kHz: R0 = %.3g mm\n", common.MinnaertRadius(1e4)*1e3)
	ec := CavitationField(common.Tap)
	fmt.Fprintf(w, "  field for −30 MPa electrostriction (Shneider & Pekker): %.3g V/m = %.3g V across the water\n", ec, ec*g.Gap())

	vol := common.WaterVolume(g)
	fmt.Fprintf(w, "  %-9s %-10s %10s %10s %10s %10s %9s %9s %12s %12s\n", "cell", "water", "E [V/m]", "p_es [Pa]", "p_CM [Pa]", "of 30 MPa", "Rmax/R0", "Rmin/R0", "bubble W [J]", "E_el/cycle")
	rows := [][]string{{"cell", "water", "E_V_per_m", "p_es_Pa", "p_cm_Pa", "fraction_of_threshold", "rmax_ratio", "rmin_ratio", "bubble_work_J", "elastic_J", "electrical_J_per_cycle"}}
	cycles := 50.0
	if quick {
		cycles = 10
	}
	for _, j := range base {
		if j.Err != nil || j.Label[2] != "false" {
			continue
		}
		f := j.Run.FuelCell
		wa := f.Cell.Water
		d := g.Gap()
		if f.Cell.Coat != nil {
			d -= f.Cell.Coat.T
			if !f.Cell.Coat.OneSide {
				d -= f.Cell.Coat.T
			}
		}
		e := j.Res.VwaterPeak / d
		pes, pcm := common.Electrostriction(wa, e)
		// The bubble that rings at the drive (the most favourable one).
		b := common.Bubble{R0: common.MinnaertRadius(f.F), Pext: common.PulsePressure(pes, f.F, f.D), T: cycles / f.F}
		br, err := b.Run()
		if err != nil {
			return err
		}
		eel := j.Res.Pin / f.F
		fmt.Fprintf(w, "  %-9s %-10.10s %10.4g %10.4g %10.4g %10.3g %9.6f %9.6f %12.4g %12.4g\n", j.Label[0], wa.Name, e, pes, pcm, pes/common.CavitationTension, br.RmaxRatio, br.RminRatio, br.WorkJ, eel)
		rows = append(rows, []string{j.Label[0], wa.Name, g6(e), g6(pes), g6(pcm), g6(pes / common.CavitationTension), g6(br.RmaxRatio), g6(br.RminRatio), g6(br.WorkJ), g6(common.ElasticEnergy(pes, vol)), g6(eel)})
	}
	fmt.Fprintf(w, "  (bubble: R0 resonant at the drive frequency, driven by the electrostriction train for %.0f periods; Flynn's inertial cavitation needs Rmax/R0 ≥ 2)\n", cycles)

	// The most favourable case: the strongest water field of the
	// baseline, swept over frequency with a bubble resonant at each.
	var emax float64
	for _, j := range base {
		if j.Err == nil && j.Label[2] == "false" {
			emax = math.Max(emax, j.Res.VwaterPeak/g.Gap())
		}
	}
	pes, _ := common.Electrostriction(common.Tap, emax)
	fmt.Fprintf(w, "  frequency sweep at the strongest water field %.4g V/m (p_es %.4g Pa), bubble resonant at f:\n", emax, pes)
	fmt.Fprintf(w, "  %10s %10s %10s %12s\n", "f [Hz]", "R0 [mm]", "Rmax/R0", "collapse [J]")
	sw := [][]string{{"f_Hz", "r0_m", "rmax_ratio", "collapse_J"}}
	freqs := []float64{1e3, 3e3, 7.37e3, 1e4, 3e4, 1e5, 4.71e5}
	if quick {
		freqs = []float64{1e4}
	}
	for _, f := range freqs {
		b := common.Bubble{R0: common.MinnaertRadius(f), Pext: common.PulsePressure(pes, f, 0.5), T: cycles / f}
		br, err := b.Run()
		if err != nil {
			return err
		}
		fmt.Fprintf(w, "  %10.4g %10.4g %10.6f %12.4g\n", f, b.R0*1e3, br.RmaxRatio, br.CollapseJ)
		sw = append(sw, []string{g6(f), g6(b.R0), g6(br.RmaxRatio), g6(br.CollapseJ)})
	}
	if err := writeCSV(filepath.Join(dir, "cavitation_frequency.csv"), sw); err != nil {
		return err
	}
	return writeCSV(filepath.Join(dir, "cavitation.csv"), rows)
}

func g6(x float64) string { return fmt.Sprintf("%.6g", x) }
