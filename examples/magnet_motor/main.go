// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command magnet_motor runs FDA's magnet motor experiment (2026-12-16):
// a drive motor, a 12-magnet / 12-coil generator A and a repelling-magnet
// stage B on one axle, as one Kron system (doc/magnet-motor-kron.md).
//
//	go run ./examples/magnet_motor -sweep          # FDA's question: B size × spacing, phase, cam, load
//	go run ./examples/magnet_motor -evolve         # NSGA-II: least input W, most coil W
package main

import (
	"context"
	"encoding/csv"
	"flag"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"runtime"
	"sort"
	"strconv"
	"sync"

	"github.com/fdamador/kronspice/evo"
)

// Case is one named design run.
type Case struct {
	Group, Name string
	D           Design
	R           Result
	Err         error
}

// runAll runs the cases in parallel (each owns its simulator).
func runAll(cs []Case, rs RunSpec) {
	var wg sync.WaitGroup
	sem := make(chan struct{}, runtime.NumCPU())
	for i := range cs {
		wg.Add(1)
		go func(c *Case) {
			defer wg.Done()
			sem <- struct{}{}
			defer func() { <-sem }()
			c.R, c.Err = c.D.Run(context.Background(), rs)
		}(&cs[i])
	}
	wg.Wait()
}

// B sizes (ring radius, length, magnet thickness) [m].
var sizes = []struct {
	Name    string
	R, L, T float64
}{
	{"small (as A)", 0.04, 0.03, 0.005},
	{"medium", 0.05, 0.04, 0.008},
	{"large", 0.06, 0.05, 0.012},
}

var gaps = []float64{1e-3, 2e-3, 4e-3, 8e-3, 16e-3, 30e-3}

func sweepCases() []Case {
	var cs []Case
	off := Default()
	off.BOn = false
	cs = append(cs, Case{Group: "size_gap", Name: "B off", D: off})
	for _, s := range sizes {
		for _, g := range gaps {
			d := Default()
			d.RB, d.LB, d.TB, d.GB = s.R, s.L, s.T, g
			cs = append(cs, Case{Group: "size_gap", Name: fmt.Sprintf("%s, %.0f mm", s.Name, g*1e3), D: d})
		}
	}
	for _, ph := range []float64{0, 10, 20, 30, 40, 50} {
		d := Default()
		d.RB, d.LB, d.TB, d.GB = 0.05, 0.04, 0.008, 4e-3
		d.PhiB = ph * math.Pi / 180
		cs = append(cs, Case{Group: "phase", Name: fmt.Sprintf("medium 4 mm, φB %.0f°", ph), D: d})
	}
	for _, cam := range []float64{0, 1e-3, 2e-3, 3e-3} {
		d := Default()
		d.RB, d.LB, d.TB, d.GB = 0.06, 0.05, 0.012, 4e-3
		d.CamDg, d.CamPsi = cam, d.PhiB
		cs = append(cs, Case{Group: "cam", Name: fmt.Sprintf("large 4 mm, cam ±%.0f mm", cam*1e3), D: d})
	}
	for _, rl := range []float64{300, 1000, 3000, 1e9} {
		for _, on := range []bool{false, true} {
			d := Default()
			d.RL = rl
			d.BOn = on
			d.RB, d.LB, d.TB, d.GB = 0.06, 0.05, 0.012, 4e-3
			nm := "B off"
			if on {
				nm = "B large 4 mm"
			}
			load := fmt.Sprintf("%.0f Ω", rl)
			if rl > 1e8 {
				load = "open"
			}
			cs = append(cs, Case{Group: "load", Name: fmt.Sprintf("load %s, %s", load, nm), D: d})
		}
	}
	return cs
}

var header = []string{"group", "case", "RB_mm", "LB_mm", "TB_mm", "GB_mm", "phiB_deg", "cam_mm", "GA_mm", "Nc", "RL_ohm", "Crun_uF", "J_kgm2",
	"WB_J", "Vin_V", "Iin_A", "Pin_W", "kVA", "PF", "rpm", "speed_ripple", "TMotor_Nm", "TA_Nm", "TB_turns_Nm", "TB_peak_Nm",
	"PshaftA_W", "PshaftB_turns_W", "PshaftB_rel_peak", "Vout_V", "Iout_A", "Pout_W", "eff", "Pmag_turns_W", "Pmotor_cu_W", "Pcoil_cu_W",
	"Pfriction_W", "Pstorage_W", "drift_W", "residual_W", "ledger_rel", "error"}

func row(c Case) []string {
	d, m := c.D, c.R.Meters
	f := func(x float64) string { return strconv.FormatFloat(x, 'g', 6, 64) }
	e := ""
	if c.Err != nil {
		e = c.Err.Error()
	}
	rb, lb, tb, gb := d.RB*1e3, d.LB*1e3, d.TB*1e3, d.GB*1e3
	if !d.BOn {
		rb, lb, tb, gb = 0, 0, 0, 0
	}
	rel := 0.0
	if m.TBPeak > 0 {
		rel = m.PShaftB / (m.TBPeak * m.Omega)
	}
	return []string{c.Group, c.Name, f(rb), f(lb), f(tb), f(gb), f(d.PhiB * 180 / math.Pi), f(d.CamDg * 1e3), f(d.GA * 1e3), f(d.Nc), f(d.RL), f(d.Crun * 1e6), f(d.J()),
		f(d.WB()), f(m.Vin), f(m.Iin), f(m.Pin), f(m.KVA), f(m.PF), f(m.RPM), f(m.Ripple), f(m.TMotor), f(m.TA), f(m.TB), f(m.TBPeak),
		f(m.PShaftA), f(m.PShaftB), f(rel), f(m.Vout), f(m.Iout), f(m.Pout), f(m.Eff), f(m.PMagTurns), f(m.PMotorCu), f(m.PCoilCu),
		f(m.PFriction), f(m.PStorage), f(m.Drift), f(m.Residual), f(m.Ledger), e}
}

func writeCSV(path string, cs []Case) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	defer f.Close()
	w := csv.NewWriter(f)
	_ = w.Write(header)
	for _, c := range cs {
		_ = w.Write(row(c))
	}
	w.Flush()
	return w.Error()
}

func printCases(cs []Case) {
	fmt.Printf("%-34s %8s %8s %6s %6s %8s %9s %9s %10s %8s %7s %9s\n",
		"case", "Pin W", "kVA", "PF", "rpm", "Pout W", "TB avg", "TB peak", "⟨ωT_B⟩ W", "ripple", "eff", "books W")
	for _, c := range cs {
		m := c.R.Meters
		if c.Err != nil {
			fmt.Printf("%-34s  error: %v\n", c.Name, c.Err)
			continue
		}
		fmt.Printf("%-34s %8.2f %8.4f %6.3f %6.0f %8.2f %9.5f %9.2f %10.3f %8.4f %7.4f %9.4f\n",
			c.Name, m.Pin, m.KVA, m.PF, m.RPM, m.Pout, m.TB, m.TBPeak, m.PShaftB, m.Ripple, m.Eff, m.Residual)
	}
}

func main() {
	sweep := flag.Bool("sweep", false, "run the B size × spacing, phase, cam and load sweeps")
	evolve := flag.Bool("evolve", false, "run NSGA-II (least input W, most coil W)")
	match := flag.Bool("match", false, "B set per load to repel as hard as A drags (FDA), torque against angle")
	pop := flag.Int("pop", 24, "population")
	gens := flag.Int("gens", 12, "generations")
	seed := flag.Uint64("seed", 1, "seed")
	out := flag.String("out", "examples/magnet_motor/results", "output directory")
	flag.Parse()
	if err := os.MkdirAll(*out, 0o755); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
	if *match {
		if err := runMatch(*out); err != nil {
			fmt.Fprintln(os.Stderr, err)
			os.Exit(1)
		}
		return
	}
	if !*sweep && !*evolve {
		d := Default()
		r, err := d.Run(context.Background(), DefaultRun())
		printCases([]Case{{Name: "default design (diagram)", D: d, R: r, Err: err}})
		return
	}
	if *sweep {
		cs := sweepCases()
		runAll(cs, DefaultRun())
		for _, g := range []string{"size_gap", "phase", "cam", "load"} {
			fmt.Printf("\n== %s ==\n", g)
			var sub []Case
			for _, c := range cs {
				if c.Group == g {
					sub = append(sub, c)
				}
			}
			printCases(sub)
		}
		if err := writeCSV(filepath.Join(*out, "sweeps.csv"), cs); err != nil {
			fmt.Fprintln(os.Stderr, err)
		}
	}
	if *evolve {
		front, st, err := Evolve(*pop, *gens, *seed, func(st *evo.State) {
			h := st.History[len(st.History)-1]
			fmt.Printf("gen %2d  evals %4d  front %2d  failed %2d\n", h.Generation, h.Evaluations, h.FrontSize, h.Failed)
		})
		if err != nil {
			fmt.Fprintln(os.Stderr, err)
			os.Exit(1)
		}
		_ = st
		// re-run the front with the report's finer stepping
		var cs []Case
		for i, ind := range front {
			cs = append(cs, Case{Group: "front", Name: fmt.Sprintf("front %d", i+1), D: FromGenes(ind.Values)})
		}
		runAll(cs, DefaultRun())
		sort.Slice(cs, func(a, b int) bool { return cs[a].R.Pin < cs[b].R.Pin })
		for i := range cs {
			cs[i].Name = fmt.Sprintf("front %d", i+1)
		}
		// each front design again without stage B: what B changes
		var nb []Case
		for _, c := range cs {
			d := c.D
			d.BOn = false
			nb = append(nb, Case{Group: "front_noB", Name: c.Name + " without B", D: d})
		}
		runAll(nb, DefaultRun())
		fmt.Println("\n== Pareto front (re-run at 400 points per cycle) ==")
		printCases(cs)
		fmt.Println("\n== the same designs with stage B removed ==")
		printCases(nb)
		if err := writeCSV(filepath.Join(*out, "front.csv"), append(cs, nb...)); err != nil {
			fmt.Fprintln(os.Stderr, err)
		}
	}
}
