// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command expansion is the expansion analysis of the Stanley Meyer
// examples: after the patent-by-patent evaluation (the us* and wo*
// folders, which keep to what each patent states), it merges the user's
// further ideas, each beside the standard prediction:
//
//	E1. A circuit as a catalyst: electrode catalysts lower the
//	    overpotential; which drive circuits lower the remaining losses
//	    toward 1.229 V and 1.481 V per electron?
//	E2. The cell as the repo's varactor (examples/sparkgap_diodebridge
//	    part E, examples/al_cell_pump): Al-oxide tuning with Meyer's
//	    chokes, and the parametric threshold for each of the cell's
//	    nonlinear capacitances; E2c sweeps the bias for the steepest
//	    dC/dV and pumps the film at 2f0 through the chokes in kronspice,
//	    gain and growth against Mathieu, with the books and simulator
//	    checks.
//	E3. Sonoluminescence and cavitation (examples/bubble_collapse): what
//	    driving the SL bubble from the cell's own field would take;
//	    ultrasound as a bubble remover; sonolysis per joule.
//	E4. The ladder: every route against Faraday's ceilings.
//
//	go run ./examples/stanley_meyer/expansion [-quick]
package main

import (
	"flag"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"runtime"
	"sort"
	"sync"

	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

func main() {
	quick := flag.Bool("quick", false, "short runs")
	out := flag.String("out", filepath.Join("examples", "stanley_meyer", "expansion", "data"), "CSV directory")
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

// Study is the set of kronspice catalyst runs: two waters, two electrode
// pairs, every candidate, at one current density per water.
type Study struct {
	Water common.Water
	J     float64 // target current density on the inner rod [A/m²]
}

// Studies: KOH at the 10 mA/cm² benchmark; Meyer's tap water at a tenth
// of it (its resistance would otherwise dominate everything).
var Studies = []Study{{KOH30, 100}, {common.Tap, 10}}

// RunCatalysts runs every candidate for each study and electrode (stainless
// and precious) on all CPUs.
func RunCatalysts(quick bool) ([]CatalystRun, []error) {
	type job struct {
		c Candidate
		e Electrode
		s Study
	}
	var jobs []job
	for _, s := range Studies {
		for _, e := range []Electrode{Electrodes[0], Electrodes[3]} {
			for _, c := range Candidates {
				jobs = append(jobs, job{c, e, s})
			}
		}
	}
	res := make([]CatalystRun, len(jobs))
	errs := make([]error, len(jobs))
	idx := make(chan int)
	var wg sync.WaitGroup
	for w := 0; w < runtime.NumCPU(); w++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			for i := range idx {
				j := jobs[i]
				res[i], errs[i] = AtCurrent(j.c, j.e, j.s.Water, j.s.J, quick)
				res[i].Cand, res[i].Electrode, res[i].Water = j.c.Name, j.e.Name, j.s.Water.Name
			}
		}()
	}
	for i := range jobs {
		idx <- i
	}
	close(idx)
	wg.Wait()
	return res, errs
}

func report(dir string, quick bool) error {
	vr, vtn := common.ReversibleVoltage(), common.ThermoneutralVoltage()
	fmt.Println("Expansion analysis of the Stanley Meyer cell (separate from the patent evaluation)")
	fmt.Printf("floors: ΔG/2F = %.4f V per electron (absolute), ΔH/2F = %.4f V (no heat from outside)\n", vr, vtn)
	fmt.Printf("Faraday: %.4f L/kJ of H2 + O2 at 1.481 V, %.4f L/kJ at 1.229 V\n\n", common.FaradayCeiling(), common.GibbsCeiling())

	// E1a. electrode catalysts, analytic
	fmt.Println("E1a. Chemical catalysts: DC cell voltage per electron on the Meyer Example I cell (Butler–Volmer, declared η10 and Tafel slopes)")
	csv := [][]string{{"electrode", "water", "j_A_per_m2", "eta_V", "ir_V", "v_per_e", "gibbs_fraction", "hhv_fraction"}}
	for _, s := range Studies {
		fmt.Printf("  %s, j = %g A/m² (%.3g mA/cm²)\n", s.Water.Name, s.J, s.J/10)
		fmt.Printf("    %-42s %8s %8s %8s %8s %8s\n", "electrodes", "η [V]", "IR [V]", "V/e", "1.229/V", "1.481/V")
		for _, e := range Electrodes {
			f := DCFloor(e, s.Water, s.J)
			fmt.Printf("    %-42s %8.4f %8.4f %8.4f %8.4f %8.4f\n", e.Name, f.Eta, f.IR, f.Total, vr/f.Total, vtn/f.Total)
			csv = append(csv, []string{e.Name, s.Water.Name, g(s.J), g(f.Eta), g(f.IR), g(f.Total), g(vr / f.Total), g(vtn / f.Total)})
		}
	}
	fmt.Println("  A catalyst removes η; it cannot go below 1.229 V. Between 1.229 and 1.481 V the cell cools and takes the")
	fmt.Println("  difference as heat from its surroundings (a thermal inflow on the ledger, not a gain).")
	if err := writeCSV(filepath.Join(dir, "electrodes.csv"), csv); err != nil {
		return err
	}

	// E1b. circuit candidates in kronspice
	fmt.Println("\nE1b. Circuit \"catalysts\" in kronspice: each drive tuned (bisection on amplitude) to the same mean electrolysis current")
	runs, errs := RunCatalysts(quick)
	csv = [][]string{{"candidate", "electrode", "water", "drive_V", "i_far_A", "pin_W", "v_per_e", "chem_W", "eta_W", "water_W", "drive_loss_W", "gibbs_fraction", "hhv_fraction", "dc_floor_V", "ledger_mismatch"}}
	last := ""
	for i, r := range runs {
		head := r.Water + " / " + r.Electrode
		if head != last {
			fmt.Printf("  %s\n    %-42s %8s %9s %8s  %-30s %8s %8s\n", head, "drive", "V", "Pin [W]", "V/e", "split: chem/η/water/drive %", "1.229/V", "1.481/V")
			last = head
		}
		if errs[i] != nil {
			fmt.Printf("    %-42s failed: %v\n", r.Cand, errs[i])
			continue
		}
		p := r.Pin / 100
		fmt.Printf("    %-42s %8.4g %9.4g %8.4f  %5.1f/%5.1f/%5.1f/%5.1f           %8.4f %8.4f\n", r.Cand, r.V, r.Pin, r.VPerE,
			r.Chem/p, r.Eta/p, r.WaterR/p, r.Drv/p, r.Gibbs, r.HHV)
		csv = append(csv, []string{r.Cand, r.Electrode, r.Water, g(r.V), g(r.If), g(r.Pin), g(r.VPerE), g(r.Chem), g(r.Eta), g(r.WaterR), g(r.Drv), g(r.Gibbs), g(r.HHV), g(r.Floor.Total), g(r.Mismatch)})
	}
	fmt.Println("  Reading: every pulsed drive passes its charge at a higher peak current than DC, so it pays more η (convex)")
	fmt.Println("  and more I²R (rms > mean), and a source that shorts the cell in its off-time drains the double layer back")
	fmt.Println("  through the water every period. Meyer's blocking diode stops that drain (B → E: 4–20× better) but costs its")
	fmt.Println("  forward drop. The inductor turns pulses into near-DC current and returns the charging energy, so F lands")
	fmt.Println("  within 0.5 % of DC. No drive goes below the DC floor at the same current: the best circuit catalyst is the one")
	fmt.Println("  that makes the current as steady as DC, and the chemical catalyst then sets how close DC is to 1.229 V.")
	if err := writeCSV(filepath.Join(dir, "circuit_catalysts.csv"), csv); err != nil {
		return err
	}

	// E1c. bubbles
	fmt.Println("\nE1c. Pulsed current and bubble coverage (declared coverage θ = 0.6·j/(j + 3000 A/m²), Bruggeman gap void)")
	csv = [][]string{{"electrode", "j_mean", "duty", "v_dc", "v_pulsed_fast", "v_pulsed_slow", "theta_dc", "theta_needed"}}
	e := Electrodes[3]
	for _, j := range []float64{100, 1000, 5000} {
		fmt.Printf("  KOH, %s, mean j = %g A/m² (θ_DC = %.3f)\n", e.Name, j, Coverage(j))
		for _, d := range []float64{0.9, 0.5, 0.2, 0.1} {
			dc, fast, slow, need := PulsedBubbles(e, KOH30, j, d)
			be := "none: a bubble-free electrode still loses"
			if !math.IsNaN(need) {
				be = fmt.Sprintf("%.3f", need)
			}
			fmt.Printf("    duty %.1f: DC %.4f V, pulsed %.4f V (bubbles at the mean) / %.4f V (bubbles leave each gap); break-even coverage %s\n", d, dc, fast, slow, be)
			csv = append(csv, []string{e.Name, g(j), g(d), g(dc), g(fast), g(slow), g(Coverage(j)), g(need)})
		}
	}
	fmt.Println("  Pulsing beats DC only if the off-time lowers the coverage below the break-even value during the pulse;")
	fmt.Println("  with this model it never does, because the pulse's own current makes more gas. Measured data on the actual")
	fmt.Println("  cell (coverage against duty) would decide; the books stay with the drive either way.")
	if err := writeCSV(filepath.Join(dir, "bubbles.csv"), csv); err != nil {
		return err
	}

	// E2. varactor
	fmt.Println("\nE2a. The Al-oxide Meyer cell as the varactor of sparkgap_diodebridge part E, tuned by Meyer's chokes L1 + L2 (kronspice AC)")
	csv = [][]string{{"water", "vform_V", "cell_C_F", "f0_Hz", "f0_formula_Hz", "Q_ac", "Q_formula"}}
	tuned := map[string]TunePoint{}
	for _, w := range []common.Water{common.Distilled, common.Tap, KOH30} {
		fmt.Printf("  %s\n", w.Name)
		var f0s []float64
		for _, vf := range []float64{20, 50, 140, 400, 700} {
			tp, err := Tune(vf, w)
			if err != nil {
				return err
			}
			if vf == 140 {
				tuned[w.Name] = tp
			}
			f0s = append(f0s, tp.F0)
			q := "overdamped"
			if tp.Q > 0 {
				q = fmt.Sprintf("%.3g", tp.Q)
			}
			fmt.Printf("    V_form %4.0f V: film %8.4g nF, AC peak %9.4g Hz (1/2π√LC %9.4g), Q %-10s (√(L/C)/R %.3g)\n", vf, tp.CellC*1e9, tp.F0, tp.F0Formula, q, tp.QFormula)
			csv = append(csv, []string{w.Name, g(vf), g(tp.CellC), g(tp.F0), g(tp.F0Formula), g(tp.Q), g(tp.QFormula)})
		}
		fmt.Printf("    700 V / 20 V: f0 ×%.3f (√35 = %.3f for a film-only tank)\n", f0s[len(f0s)-1]/f0s[0], math.Sqrt(35))
	}
	fmt.Println("  In KOH (and in tap water above ~140 V) the film is the capacitor and f0 follows 1/2π√LC, rising as √V_form:")
	fmt.Println("  the varactor-with-memory law of part E at Meyer's frequencies. In distilled water the water's resistance (kΩ) sits in series with the film and")
	fmt.Println("  hides it: the tank is overdamped and its only peak is the water's own ~2 nF with the chokes. The tuning is")
	fmt.Println("  set when the film is formed, not by the drive.")
	if err := writeCSV(filepath.Join(dir, "varactor_tuning.csv"), csv); err != nil {
		return err
	}
	fmt.Println("\nE2b. Parametric pumping (al_cell_pump): a tank grows from its own varactor only if the swing m = ΔC/C > 2/Q")
	var sw []Swing
	for _, w := range []common.Water{common.Distilled, common.Tap, KOH30} {
		q := BareTankQ(w)
		sw = append(sw, Swing{"GCS double layer, bare cell, 0.6 ± 0.5 V, " + w.Name, DoubleLayerSwing(w, 0.6, 0.5), q, 2 / q})
	}
	for _, w := range []common.Water{common.Tap, KOH30} {
		q := tuned[w.Name].QFormula
		sw = append(sw, Swing{"Al oxide formed at 140 V (al_cell_pump κ = 2 %), " + w.Name, 0.02, q, 2 / q})
	}
	qd := tuned[common.Tap.Name].QFormula
	sw = append(sw, Swing{"water, Booth saturation at 1e6 V/m (Meyer's field), tap tank", WaterSwing(common.Distilled, 1e6), qd, 2 / qd})
	sw = append(sw, Swing{"water, Booth saturation at 2e9 V/m (ε halves), tap tank", WaterSwing(common.Distilled, 2e9), qd, 2 / qd})
	csv = [][]string{{"varactor", "m", "Q", "threshold"}}
	for _, s := range sw {
		verdict := "below threshold"
		if s.M > s.Threshold {
			verdict = "ABOVE: grows, paid by the pump"
		}
		fmt.Printf("  %-66s m %9.3g  Q %9.3g  2/Q %9.3g  %s\n", s.What, s.M, s.Q, s.Threshold, verdict)
		csv = append(csv, []string{s.What, g(s.M), g(s.Q), g(s.Threshold)})
	}
	fmt.Println("  Even above threshold the Manley–Rowe relations put the pump's power into the signal: a varactor converts")
	fmt.Println("  frequency, it never supplies energy (K&V §4.4; parametric_lcr, H16).")
	if err := writeCSV(filepath.Join(dir, "parametric.csv"), csv); err != nil {
		return err
	}

	if err := reportPumping(dir, quick); err != nil {
		return err
	}

	// E3. sonoluminescence: the ultrasonic device first, then the cell's own field
	fmt.Println("\nE3. Sonoluminescence (bubble_collapse's argon bubble, R0 4.5 µm, 1.3 atm at 25.02 kHz)")
	fmt.Println("E3a. Ultrasonic device: 50 Ω generator, tuning inductor, piezo ring, 3 cm water flask, bubble at the centre")
	fmt.Printf("  (one kronspice netlist: electrical, mechanical, acoustic domains joined by gyrators; values as acoustic_drive)\n")
	us, err := UltrasonicSL(1.3*101325, tranCycles(quick))
	if err != nil {
		return err
	}
	fmt.Printf("  flask breathing mode %.4g kHz, loaded peak %.5g kHz, %.4g kPa per generator volt\n", us.F0/1e3, us.FPeak/1e3, us.PerVolt/1e3)
	fmt.Printf("  generator setting for 1.3 atm at the centre: %.4g V amplitude, %.4g mW\n", us.EMF, us.Source*1e3)
	fmt.Println("  where the generator's power goes (AC, at the peak):")
	for _, k := range []string{"RBUBBLE", "RMODE", "RGEN", "RWIRE", "RLOSS"} {
		label := map[string]string{"RBUBBLE": "into the bubble (its collapse, light and sound bursts)", "RMODE": "flask mode (sound absorbed in the water and walls)",
			"RGEN": "generator's own 50 Ω", "RWIRE": "tuning-inductor wire", "RLOSS": "piezo mechanical loss"}[k]
		fmt.Printf("    %-58s %9.4g mW  (%5.2f %%)\n", label, us.Heat[k]*1e3, 100*us.Heat[k]/us.Source)
	}
	fmt.Printf("  AC ledger residual %.1e\n", us.Residual)
	if us.Tran.Steps > 0 {
		fmt.Printf("  switched on from rest at the peak (%d cycles, 256 steps per cycle): rings up with τ = %.3g ms,\n", tranCycles(quick), us.Tran.Tau*1e3)
		fmt.Printf("    after them: %.4g atm at the centre, generator %.4g mW, bubble %.4g µW; ledger mismatch %.1e of the %.3g mJ put in\n",
			us.Tran.PeakPa/101325, us.Tran.SourceW*1e3, us.Tran.BubbleW*1e6, us.Tran.Mismatch, us.Tran.EnergyIn*1e3)
	}
	sono, far := SonolysisPerJoule()
	acousticShare := (us.Heat["RBUBBLE"] + us.Heat["RMODE"]) / us.Source
	fmt.Printf("  sonochemistry through this device: ~%.0e mol per acoustic joule (Koda 2003, declared order) × %.2f acoustic share = %.1e mol per generator joule\n",
		sono, acousticShare, sono*acousticShare)
	fmt.Printf("  bench: hydrophone at the centre (1.3 atm), photomultiplier for the flash, power meter on the generator; same rig in D₂O\n")
	fmt.Printf("  the Meyer cell itself as the resonator (rigid-wall water annulus of Example I): half-wave across the 1/16 in gap %.4g kHz,\n", us.GapModeHz/1e3)
	fmt.Printf("    along the 4 in length %.4g kHz — the frequencies at which a transducer clamped to the cell would ring its water\n", us.LengthModeHz/1e3)

	fmt.Println("E3b. The same bubble from the cell's own electric field (electrostriction ∝ E², at twice the electrical frequency)")
	d, err := SLInCell()
	if err != nil {
		return err
	}
	fmt.Printf("  SL bubble: R_max/R0 = %.2f (bubble_collapse), %.2f in this example's reduced RP model\n", d.BubbleCollapseRatio, d.RmaxRatio)
	fmt.Printf("  1.3 atm by electrostriction: E = %.3g V/m in the water, %.3g V across the 1/16 in gap\n", d.Field, d.Volts)
	fmt.Printf("  water's pulsed breakdown over a half period (Stygar): %.3g V/m, %.2f× below that field: the gap sparks first\n", d.Breakdown, d.Field/d.Breakdown)
	names := make([]string, 0, len(d.JouleW))
	for k := range d.JouleW {
		names = append(names, k)
	}
	sort.Strings(names)
	for _, k := range names {
		fmt.Printf("  conduction current heats the water at that field, %-26s %.3g W\n", k+":", d.JouleW[k])
	}
	fmt.Printf("  the bubble itself takes %.3g W (14.29 nJ per cycle), as in E3a\n", d.AcousticW)
	fmt.Println("  A coated cell keeps the conduction out of the water; the coat then takes the voltage and the water's field")
	fmt.Println("  is ~1e2 V/m (us4936961 Part 7). E3a is the drive that reaches 1.3 atm.")
	saved, ac := UltrasoundBubbles(Electrodes[3], KOH30, 1000)
	fmt.Printf("  ultrasound to clear bubbles at 1000 A/m² (KOH, catalysed): saves %.3g W of electrolysis, uses %.3g W of sound (0.1 W/cm²)\n", saved, ac)
	fmt.Printf("  sonolysis ~%.0e mol/J (Koda 2003, declared order); electrolysis %.3g mol H2/J at 1.481 V\n", sono, far)
	if err := writeCSV(filepath.Join(dir, "sono.csv"), [][]string{{"quantity", "value"},
		{"us_f0_Hz", g(us.F0)}, {"us_fpeak_Hz", g(us.FPeak)}, {"us_Pa_per_V", g(us.PerVolt)}, {"us_emf_V", g(us.EMF)}, {"us_source_W", g(us.Source)},
		{"us_bubble_W", g(us.Heat["RBUBBLE"])}, {"us_mode_W", g(us.Heat["RMODE"])}, {"us_rgen_W", g(us.Heat["RGEN"])}, {"us_rwire_W", g(us.Heat["RWIRE"])}, {"us_rloss_W", g(us.Heat["RLOSS"])},
		{"us_tau_s", g(us.Tran.Tau)}, {"us_tran_peak_Pa", g(us.Tran.PeakPa)}, {"us_tran_source_W", g(us.Tran.SourceW)}, {"us_tran_bubble_W", g(us.Tran.BubbleW)}, {"us_tran_mismatch", g(us.Tran.Mismatch)},
		{"meyer_gap_mode_Hz", g(us.GapModeHz)}, {"meyer_length_mode_Hz", g(us.LengthModeHz)},
		{"field_for_1.3atm_V_per_m", g(d.Field)}, {"volts_across_gap", g(d.Volts)}, {"breakdown_V_per_m", g(d.Breakdown)},
		{"acoustic_W_per_bubble", g(d.AcousticW)}, {"rp_rmax_ratio", g(d.RmaxRatio)}, {"ultrasound_saved_W", g(saved)}, {"ultrasound_cost_W", g(ac)}}); err != nil {
		return err
	}

	// E4. ladder
	fmt.Println("\nE4. The ladder: gas per kilojoule of each route, as a fraction of Faraday at 1.481 V (above 1 only with heat from the surroundings)")
	type rung struct {
		name string
		v    float64
	}
	var rungs []rung
	pd := DCFloor(Electrodes[0], common.Tap, 10)
	rungs = append(rungs, rung{"Meyer cell, stainless, tap water, DC 1 mA/cm²", pd.Total})
	for _, r := range runs {
		if r.VPerE > 0 && r.Water == KOH30.Name {
			rungs = append(rungs, rung{r.Cand + ", KOH, " + r.Electrode, r.VPerE})
		}
	}
	rungs = append(rungs, rung{"ideal catalyst, KOH, DC 10 mA/cm²", DCFloor(Electrodes[4], KOH30, 100).Total})
	rungs = append(rungs, rung{"thermoneutral (no heat from outside)", vtn}, rung{"reversible (heat from outside)", vr})
	sort.Slice(rungs, func(i, j int) bool { return rungs[i].v > rungs[j].v })
	fmt.Println("  US 4,936,961 patent drive (Part 2): 0.004–0.006 L/kJ, 0.03–0.05 of the ceiling; its GA front: at most 0.84, at 5.9 V")
	for _, r := range rungs {
		fmt.Printf("  %-70s %8.4f V/e  %8.4f L/kJ  %7.4f of ceiling\n", r.name, r.v, common.LitresPerKJAt(r.v), vtn/r.v)
	}
	// E5. bifilar windings
	fmt.Println("\nE5. Meyer's coils wound bifilar: Example I (26 V, 10 kHz) with the output coil plain, bifilar in series (Tesla)")
	fmt.Println("  or bifilar with both ends joined (strands in parallel), and the chokes separate or one bifilar pair (aiding, bucking)")
	{
		f0, _, _ := ApplyBifilar(common.MeyerFig1(BifCells()[0].Cell), "series", "aiding")
		_, s0, _ := ApplyBifilar(common.MeyerFig1(BifCells()[0].Cell), "series", "aiding")
		fmt.Printf("  declared: strand coupling %.2f, εr %.1f between strands; bifilar choke strands %.4g H each, strand-to-strand %.3g F,\n", kBif, epsBif, f0.L1, s0.CBif)
		fmt.Printf("  pair self-resonance %.4g kHz; series-bifilar output coil self-capacitance %.3g F; parallel output coil Rs %.4g Ω (plain %.4g Ω)\n",
			s0.SRF/1e3, s0.CSec, common.MeyerFig1(BifCells()[0].Cell).Rs/2, common.MeyerFig1(BifCells()[0].Cell).Rs)
	}
	csv = [][]string{{"cell", "output_coil", "chokes", "L_loop_H", "Vcell_peak_V", "Vwater_peak_V", "I_faradaic_A", "Pin_W", "L_per_kJ", "ceiling_fraction", "Igen_rms_A", "mismatch", "start"}}
	fmt.Printf("  %-17s %-9s %-9s %9s %9s %9s %9s %9s %9s %9s %9s\n", "cell", "output", "chokes", "L loop", "Vcell pk", "Vwater", "I_F [A]", "Pin [W]", "L/kJ", "of ceil.", "ledger")
	for _, j := range RunBifilar(quick) {
		if j.Err != nil {
			fmt.Printf("  %-17s %-9s %-9s error: %v\n", j.Cell, j.Setup.Sec, j.Setup.Choke, j.Err)
			continue
		}
		r := j.Res
		mark := ""
		if j.Start != "UIC" {
			mark = " (" + j.Start + ")"
		}
		fmt.Printf("  %-17s %-9s %-9s %9.3g %9.4g %9.4g %9.4g %9.4g %9.4g %9.4f %9.1e%s\n", j.Cell, j.Setup.Sec, j.Setup.Choke, j.Setup.LLoop,
			r.VcellPeak, r.VwaterPeak, r.Ifaradaic, r.Pin, r.Yield.LitresPerKJ, r.Yield.LitresPerKJ/common.FaradayCeiling(), r.Mismatch, mark)
		csv = append(csv, []string{j.Cell, j.Setup.Sec, j.Setup.Choke, g(j.Setup.LLoop), g(r.VcellPeak), g(r.VwaterPeak), g(r.Ifaradaic), g(r.Pin),
			g(r.Yield.LitresPerKJ), g(r.Yield.LitresPerKJ / common.FaradayCeiling()), g(r.IgenRMS), g(r.Mismatch), j.Start})
	}
	fmt.Println("  (OP): started from the operating point, the UIC start failing with the strand capacitance; (UIC, 128/period): 128 steps")
	fmt.Println("  per period, 100 stalling at the first pulse (one step = the rise time; README). Starts agree within 0.1 % where both run.")
	if err := writeCSV(filepath.Join(dir, "bifilar.csv"), csv); err != nil {
		return err
	}

	fmt.Println("\nStandard prediction: every route is bounded by 1.229 V per electron; a catalyst (chemical or circuit) can")
	fmt.Println("only remove loss. Everything above that floor is heat in a named element of the ledger.")
	return nil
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

// tranCycles is the length of the ultrasonic switch-on run: about 8 ring-up
// time constants in the full run.
func tranCycles(quick bool) int {
	if quick {
		return 300
	}
	return 1000
}
