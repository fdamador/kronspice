// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"fmt"
	"io"
	"math"
	"path/filepath"
	"sort"
	"time"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/evo"
	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

// The genetic search (the user's question: would evolution find a
// nonlinear configuration that gives excess energy?). The genes are the
// drive, the limiter, the water, the electrodes and the varactors; the
// objectives are gas per joule against Faraday's ceiling, the gas rate,
// and the cavitation of a drive-resonant bubble. Any candidate above the
// ceiling is re-run at a finer step and reported as a model or numerical
// error to find, never as a result (CLAUDE.md §1, rule 4).
var fuelSpace = evo.Space{
	{Name: "drive_V", Min: 2, Max: 190}, // secondary ≈ 3×: below the 1N1198's 600 V
	{Name: "drive_Hz", Min: 1e3, Max: 2e5},
	{Name: "duty", Min: 0.1, Max: 0.9},
	{Name: "rlim_ohm", Min: 0.1, Max: 1e6},
	{Name: "water_S_per_m", Min: 5.5e-6, Max: 5},
	{Name: "electrode", Min: 1, Max: 3, Integer: true}, // 1 bare, 2 epoxy, 3 Al oxide
	{Name: "varactor", Min: 1, Max: 2, Integer: true},  // 1 linear, 2 GCS + Booth
	{Name: "form_V", Min: 20, Max: 700},                // Al oxide forming voltage
	{Name: "epoxy_um", Min: 5, Max: 300},               // paint thickness
}

// gaSizes keep a candidate to a few seconds; the front is re-measured at
// the report's full size.
func gaSizes(quick bool) (int, int, int) {
	if quick {
		return 30, 8, 50
	}
	return 120, 20, 60
}

// FuelFrom decodes genes into a run.
func FuelFrom(x []float64, quick bool) common.Run {
	w := common.Water{Name: fmt.Sprintf("σ %.3g S/m", x[4]), EpsR: 78.4, Sigma: x[4]}
	g := common.MeyerExampleI()
	c := common.Cell{Geom: g, Water: w, Iface: common.StainlessDefault(), Varactor: math.Round(x[6]) == 2}
	switch int(math.Round(x[5])) {
	case 2:
		k := common.EpoxyPaint(x[8] * 1e-6)
		c.Coat = &k
	case 3:
		k := common.AnodicOxide(x[7])
		c.Coat = &k
	}
	f := common.MeyerFig1(c)
	f.V, f.F, f.D, f.Rlim = x[0], x[1], x[2], x[3]
	f.Tr = math.Min(1e-6, 0.05*math.Min(f.D, 1-f.D)/f.F)
	cy, win, per := gaSizes(quick)
	return common.Run{FuelCell: f, Cycles: cy, Window: win, PerCycle: per}
}

// Candidate is one measured design.
type Candidate struct {
	Run    common.Run
	Res    common.Result
	Bubble common.BubbleResult
	Pes    float64
}

// Fraction is the candidate's gas per joule over the 1.481 V ceiling (0
// when it makes no gas or takes no net power).
func (c Candidate) Fraction() float64 {
	y := c.Res.Yield.LitresPerKJ
	if math.IsNaN(y) || math.IsInf(y, 0) || c.Res.Pin <= 0 {
		return 0
	}
	return y / common.FaradayCeiling()
}

// Measure runs the circuit and the drive-resonant bubble.
func measureCandidate(r common.Run, opt analysis.Options) (Candidate, error) {
	c := Candidate{Run: r}
	res, err := r.Steady(opt)
	if err != nil {
		return c, err
	}
	c.Res = res
	d := r.Cell.Geom.Gap()
	if r.Cell.Coat != nil {
		d -= r.Cell.Coat.T
		if !r.Cell.Coat.OneSide {
			d -= r.Cell.Coat.T
		}
	}
	c.Pes, _ = common.Electrostriction(r.Cell.Water, res.VwaterPeak/d)
	b := common.Bubble{R0: common.MinnaertRadius(r.F), Pext: common.PulsePressure(c.Pes, r.F, r.D), T: 20 / r.F}
	c.Bubble, err = b.Run()
	return c, err
}

func fuelProblem(quick bool) evo.Problem {
	get := func(e *evo.Eval) (Candidate, error) {
		v, err := e.Memo("cell", func() (any, error) { return measureCandidate(FuelFrom(e.Values, quick), e.AnalysisOptions()) })
		if err != nil {
			return Candidate{}, err
		}
		return v.(Candidate), nil
	}
	return evo.Problem{
		Space: fuelSpace,
		Build: func(x []float64) (*circuit.Circuit, error) {
			c, _, err := FuelFrom(x, quick).Build()
			return c, err
		},
		Objectives: []evo.Objective{
			{Name: "1 − gas per joule / Faraday ceiling", Weight: 1, Eval: func(e *evo.Eval) (float64, error) {
				c, err := get(e)
				if err != nil {
					return 0, err
				}
				return 1 - c.Fraction(), nil // may go negative: that is the error the search hunts
			}},
			{Name: "1 mL/h / gas rate", Weight: 1, Eval: func(e *evo.Eval) (float64, error) {
				c, err := get(e)
				if err != nil {
					return 0, err
				}
				return 1e-3 / (common.GasPerHour(c.Res) + 1e-9), nil
			}},
			{Name: "2 R0 / R_max (cavitation of a drive-resonant bubble)", Weight: 1, Eval: func(e *evo.Eval) (float64, error) {
				c, err := get(e)
				if err != nil {
					return 0, err
				}
				return 2 / c.Bubble.RmaxRatio, nil
			}},
			{Name: "ledger mismatch over 1 %", Weight: 1, Constraint: true, Eval: func(e *evo.Eval) (float64, error) {
				c, err := get(e)
				if err != nil {
					return 0, err
				}
				return math.Max(0, c.Res.Mismatch-0.01), nil
			}},
			{Name: "cell voltage over the diode's 600 V", Weight: 1, Constraint: true, Eval: func(e *evo.Eval) (float64, error) {
				c, err := get(e)
				if err != nil {
					return 0, err
				}
				return math.Max(0, c.Res.VcellPeak/600-1), nil
			}},
		},
	}
}

// Evolve runs NSGA-II over fuelSpace and re-measures the front at full
// size.
func Evolve(pop, gens int, seed uint64, quick bool, log func(string)) ([]Candidate, error) {
	opt := evo.Options{Population: pop, Generations: gens, Seed: seed, Algorithm: evo.NSGA2, Sigma: 0.25, Timeout: 300 * time.Second}
	st, err := evo.Run(context.Background(), fuelProblem(quick), opt, nil, func(st *evo.State) error {
		if log != nil {
			b := st.History[len(st.History)-1]
			log(fmt.Sprintf("generation %d: front %d, failed %d, timed out %d", b.Generation, b.FrontSize, b.Failed, b.TimedOut))
		}
		return nil
	})
	if err != nil {
		return nil, err
	}
	front := evo.ParetoFront(st.Population)
	jobs := make([]*Job, len(front))
	cy, win, per := sizes(quick)
	for i, ind := range front {
		r := FuelFrom(ind.Values, quick)
		r.Cycles, r.Window, r.PerCycle = cy, win, per
		jobs[i] = &Job{Run: r}
	}
	runAll(jobs)
	var out []Candidate
	for _, j := range jobs {
		if j.Err != nil {
			continue
		}
		c, err := measureCandidate(j.Run, analysis.Options{})
		if err != nil {
			continue
		}
		out = append(out, c)
	}
	sort.Slice(out, func(i, j int) bool { return out[i].Fraction() > out[j].Fraction() })
	return out, nil
}

func evolveReport(w io.Writer, dir string, quick bool) error {
	pop, gens := 24, 12
	if quick {
		pop, gens = 8, 2
	}
	fmt.Fprintf(w, "\nPart 8. Genetic search (NSGA-II, %d × %d): gas per joule, gas rate, cavitation\n", pop, gens)
	front, err := Evolve(pop, gens, 4936961, quick, func(s string) { fmt.Fprintln(w, "  "+s) })
	if err != nil {
		return err
	}
	names := []string{"bare", "epoxy", "Al oxide"}
	fmt.Fprintf(w, "  %7s %9s %5s %9s %9s %-8s %4s %9s %9s %9s %10s %9s %9s\n", "V", "f [Hz]", "D", "Rlim", "σ [S/m]", "cell", "var", "Vcell pk", "Pin [W]", "L/kJ", "of ceiling", "gas L/h", "Rmax/R0")
	rows := [][]string{{"drive_V", "f_Hz", "duty", "rlim_ohm", "sigma_S_per_m", "electrode", "varactor", "vcell_peak_V", "pin_W", "litres_per_kJ", "fraction_of_ceiling", "gas_L_per_h", "rmax_ratio", "mismatch", "verdict"}}
	for _, c := range front {
		f := c.Run.FuelCell
		el := 0
		if f.Cell.Coat != nil {
			el = 1
			if f.Cell.Coat.OneSide {
				el = 2
			}
		}
		verdict := "below Faraday"
		if c.Fraction() > 1 {
			// Hunt the error: re-run at four times the resolution.
			r := c.Run
			r.PerCycle *= 4
			if fine, err := measureCandidate(r, analysis.Options{}); err == nil && fine.Fraction() <= 1 {
				verdict = fmt.Sprintf("numerical: %.4f at 4× resolution", fine.Fraction())
			} else {
				verdict = "ABOVE CEILING: model error to find"
			}
		}
		fmt.Fprintf(w, "  %7.4g %9.4g %5.2f %9.4g %9.3g %-8s %4v %9.4g %9.4g %9.4g %10.4f %9.4g %9.4g  %s\n", f.V, f.F, f.D, f.Rlim, f.Cell.Water.Sigma, names[el], f.Cell.Varactor, c.Res.VcellPeak, c.Res.Pin, c.Res.Yield.LitresPerKJ, c.Fraction(), common.GasPerHour(c.Res), c.Bubble.RmaxRatio, verdict)
		rows = append(rows, []string{g6(f.V), g6(f.F), g6(f.D), g6(f.Rlim), g6(f.Cell.Water.Sigma), names[el], fmt.Sprint(f.Cell.Varactor), g6(c.Res.VcellPeak), g6(c.Res.Pin), g6(c.Res.Yield.LitresPerKJ), g6(c.Fraction()), g6(common.GasPerHour(c.Res)), g6(c.Bubble.RmaxRatio), g6(c.Res.Mismatch), verdict})
	}
	return writeCSV(filepath.Join(dir, "evolved_front.csv"), rows)
}
