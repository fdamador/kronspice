// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command don_smith_mrd simulates Donald L. Smith's "Magnetic Resonance
// Power System for Water Systems" with a magnetostrictive rod of
// Terfenol-D or Samfenol (SmFe2), evolves every component so the circuit
// runs in a nonlinear regime, and books the energy ledger. See README.md.
package main

import (
	"encoding/gob"
	"encoding/json"
	"flag"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"sort"
	"strings"
	"time"

	"github.com/fdamador/kronspice/evo"
)

// Study is one material and variant: the evolved design and its runs.
type Study struct {
	Material, Variant string
	Design            Design
	History           []evo.GenStats
	Res               *Result
	Scores            Scores
	Fitness           float64
	NoEarth           *Result // the same design without the Earth (no magnetic field, no electric link)
	MagOnly           *Result // the same design with the Earth's magnetic field only
	NoMagnets         *Result // variant M: the same design with the end magnets removed (Earth on)
	Aiding            *Result // variant S: the same design with the magnets aiding instead of bucking
	Half              *Result // the same design at dt/2 (convergence)
	KE2, FB           float64 // k² at the window's mean field and the constant-B rod frequency
}

func fitness(s Scores) float64 {
	f := SatWeight*(s.Osc+s.Sat) + s.Mech + s.Out
	for _, v := range s.Viol {
		f += 10 * v
	}
	return f
}

// study evolves one material and variant and runs the comparisons. With
// ckdir set, the search checkpoints every generation and a finished study
// is cached, so a rerun after an interruption continues where it stopped.
func study(m Material, variant string, pop, gens int, seed uint64, ckdir string, log func(string)) (*Study, error) {
	var ck, cache string
	if ckdir != "" {
		if err := os.MkdirAll(ckdir, 0o755); err != nil {
			return nil, err
		}
		base := filepath.Join(ckdir, fmt.Sprintf("%s_%s_p%d_g%d_s%d", strings.ToLower(strings.Fields(m.Name)[0]), variant, pop, gens, seed))
		ck, cache = base+".json", base+".study.gob"
		if f, err := os.Open(cache); err == nil {
			var st Study
			err = gob.NewDecoder(f).Decode(&st)
			f.Close()
			if err == nil {
				return &st, nil
			}
		}
	}
	space := Space
	var mod func(*Design)
	switch variant {
	case "B":
		space = SpaceB
	case "M":
		space = SpaceM
	case "S": // two-half rod, bucking end magnets
		space = SpaceM
		mod = func(d *Design) { d.Split, d.MagSign = true, -1 }
	case "C": // blocking oscillator, optional (aiding) end magnets
		space = SpaceM
		mod = func(d *Design) { d.Blocking, d.RE = true, 0 }
	}
	var seeds [][]float64
	if variant != "A" {
		seeds = Seeds(variant, len(space))
	}
	d, hist, err := Evolve(m, space, mod, seeds, pop, gens, seed, ck, log)
	if err != nil {
		return nil, err
	}
	st := &Study{Material: m.Name, Variant: variant, Design: d, History: hist}
	if st.Res, err = Run(d, Options{Earth: true, EarthE: true, Stop: StopGA, Keep: 20000}); err != nil {
		return nil, err
	}
	st.Scores = Score(st.Res)
	st.Fitness = fitness(st.Scores)
	if st.NoEarth, err = Run(d, Options{Stop: StopGA, Keep: 10}); err != nil {
		return nil, err
	}
	if st.MagOnly, err = Run(d, Options{Earth: true, Stop: StopGA, Keep: 10}); err != nil {
		return nil, err
	}
	if d.TMag > 0 {
		dd := d
		dd.TMag = 0
		if st.NoMagnets, err = Run(dd, Options{Earth: true, EarthE: true, Stop: StopGA, Keep: 10}); err != nil {
			return nil, err
		}
		if d.MagSign < 0 {
			dd = d
			dd.MagSign = 1
			if st.Aiding, err = Run(dd, Options{Earth: true, EarthE: true, Stop: StopGA, Keep: 10}); err != nil {
				return nil, err
			}
		}
	}
	if st.Half, err = Run(d, Options{Earth: true, EarthE: true, Stop: StopGA, Dt: st.Res.P.FMode0Dt() / 2, Keep: 10}); err != nil {
		return nil, err
	}
	// ΔE: k² at the mean magnetization field of the window.
	hm := st.Res.HmDC
	_, _, k2 := m.Small(hm)
	st.KE2 = k2
	st.FB = st.Res.P.FMode / math.Sqrt(math.Max(1-k2, 1e-9))
	if cache != "" {
		f, err := os.Create(cache + ".tmp")
		if err != nil {
			return nil, err
		}
		err = gob.NewEncoder(f).Encode(st)
		if cerr := f.Close(); err == nil {
			err = cerr
		}
		if err == nil {
			err = os.Rename(cache+".tmp", cache)
		}
		if err != nil {
			return nil, err
		}
	}
	return st, nil
}

// FMode0Dt is the default step of Run for these derived values.
func (p Derived) FMode0Dt() float64 { return math.Min(1/(200*p.FMode), 0.5e-6) }

func main() {
	pop := flag.Int("pop", 32, "GA population")
	gens := flag.Int("gens", 20, "GA generations")
	seed := flag.Uint64("seed", 1, "GA seed")
	data := flag.String("data", "", "directory for the figure data (JSON and CSV)")
	quick := flag.Bool("quick", false, "small searches (for a smoke test)")
	ckdir := flag.String("ckpt", "", "directory for per-generation checkpoints and finished studies (resume after an interruption)")
	crossFile := flag.String("cross", "", "only rerun section 6 (rods swapped) from a summary.json of an earlier run")
	flag.Parse()
	if *crossFile != "" {
		ds, err := readDesigns(*crossFile)
		if err == nil {
			err = cross(ds, func(f string, a ...any) { fmt.Printf(f+"\n", a...) })
		}
		if err != nil {
			fmt.Fprintln(os.Stderr, err)
			os.Exit(1)
		}
		return
	}
	if *quick {
		*pop, *gens = 12, 3
	}
	t0 := time.Now()
	logf := func(f string, a ...any) { fmt.Printf(f+"\n", a...) }

	logf("Donald L. Smith, Magnetic Resonance Power System — magnetostrictive rod, evolved")
	logf("Earth's field along the rod: %.1f A/m (50 µT), an MMF source ℓ·H_E in every run unless stated", HEarth)
	logf("Earth electric link: fair-weather field %.0f V/m and air–earth current %.0f pA/m² (Rycroft et al. 2000) on an elevated collector (height, area and node evolved)", EFair, JAir*1e12)
	logf("")
	logf("Materials (declared; README):")
	for _, m := range []Material{Terfenol, Samfenol, Nickel, CobaltFerrite} {
		mur, d, k2 := m.Small(0.66 * m.A)
		logf("  %-18s λm %+6.0f ppm  μr(bias 0.66a) %5.1f  d %6.2f nm/A  k %.2f  E %3.0f GPa  c %4.0f m/s  Q %3.0f  Hc %5.0f A/m  ρe %.1e Ω·m",
			m.Name, m.LambdaM*1e6, mur, d*1e9, math.Sqrt(k2), m.E/1e9, math.Sqrt(m.E/m.Rho), m.Q, (1-m.C)*m.Hc, m.Resist)
	}

	// 1. Twin: this program against kronspice, core linear, rod clamped.
	logf("")
	logf("1. Electrical twin (core linear, rod clamped) — this program vs kronspice, 2 ms from rest:")
	demo := DesignFrom([]float64{24, 1e3, 1e3, 10e-6, 0.22e-6, 100, 300, 100, 1e-3, 1e-3, 0.1, 0.012, 0.5e-3, 2, 2, 10, 1, 4, 100}, Terfenol)
	for _, v := range []struct {
		name string
		re   float64
	}{{"A (as drawn)", 0}, {"B (RE = 100 Ω)", 100}} {
		d := demo
		d.RE = v.re
		tc, err := Twin(d, 2e-3, 0.05e-6)
		if err != nil {
			logf("   %s: %v", v.name, err)
			continue
		}
		logf("   %-16s max |Δv_c| %.4f V of a %.2f V swing (%.2f %%); source energy %.6g J vs %.6g J; residuals %.1e, %.1e",
			v.name, tc.MaxDiff, tc.Swing, 100*tc.MaxDiff/tc.Swing, tc.OwnSource, tc.KronSource, tc.OwnResidual, tc.KronResid)
	}

	var studies []*Study
	run := func(m Material, variant string, pop, gens int) {
		logf("")
		logf("Evolving %s, variant %s (population %d, %d generations, seed %d)…", m.Name, variant, pop, gens, *seed)
		ts := time.Now()
		st, err := study(m, variant, pop, gens, *seed, *ckdir, func(s string) { fmt.Println(s) })
		if err != nil {
			logf("   failed: %v", err)
			return
		}
		studies = append(studies, st)
		report(st, logf)
		logf("   (search and runs took %s)", time.Since(ts).Round(time.Second))
	}
	logf("")
	logf("2. Variant A — the circuit as drawn, every component evolved")
	run(Terfenol, "A", *pop/2, *gens/3)
	run(Samfenol, "A", *pop/2, *gens/3)
	logf("")
	logf("3. Variant B — the same with an emitter return RE (coil 9 / item 5 to ground)")
	run(Terfenol, "B", *pop, *gens)
	run(Samfenol, "B", *pop, *gens)
	logf("")
	logf("4. Secondary materials, variant B (smaller searches)")
	run(Nickel, "B", *pop*2/3, *gens*2/3)
	run(CobaltFerrite, "B", *pop*2/3, *gens*2/3)

	logf("")
	logf("5. Variant B with NdFeB end magnets (thickness evolved), each also run with the magnets removed")
	run(Terfenol, "M", *pop, *gens)
	run(Samfenol, "M", *pop, *gens)

	logf("")
	logf("6. Two-half rod (coil 2 upper, coil 9 lower, flux free to leave at the middle) with bucking NdFeB end magnets;")
	logf("   each design also run with the magnets turned to aiding and with them removed")
	run(Terfenol, "S", *pop, *gens)
	run(Samfenol, "S", *pop, *gens)

	logf("")
	logf("7. Variant C — blocking oscillator (\"Joule thief\": base winding L1 + R1, collector winding L2, emitter grounded,")
	logf("   flyback rectified into item 10 and RL) on the same rod; end magnets optional, also run removed")
	run(Terfenol, "C", *pop, *gens)
	run(Samfenol, "C", *pop, *gens)

	logf("")
	logf("8. Comparison (B: Smith + RE; M: + end magnets; S: two-half rod, bucking magnets; C: blocking oscillator; ΔP_out⊕ = P_out with the Earth − P_out without it):")
	logf("   %-18s %8s %8s %7s %7s %7s %9s %8s %8s %8s %8s %9s %9s", "material", "f [Hz]", "f_rod", "|M|/Ms", "ε ppm", "gain", "P_in [W]", "P_out", "η", "Earth J", "resid", "EarthE W", "ΔP_out⊕")
	for _, st := range studies {
		if st.Variant == "A" {
			continue
		}
		r := st.Res
		logf("   %-18s %8.0f %8.0f %7.3f %7.1f %7.2f %9.3g %8.3g %8.3f %8.1e %8.1e %9.2e %+9.2e", st.Material+" "+st.Variant, r.Freq, r.P.FMode, r.MpkOverMs,
			r.EpsAC*1e6, r.MechGain, r.PIn, r.POut, r.Eff, r.Whole.Earth, r.Whole.Residual()/r.Whole.Source,
			r.Window.EarthE/(StopGA/3), r.POut-st.NoEarth.POut)
	}
	var ds []Design
	for _, st := range studies {
		if st.Variant == "B" && (st.Material == Terfenol.Name || st.Material == Samfenol.Name) {
			ds = append(ds, st.Design)
		}
	}
	logf("")
	if err := cross(ds, logf); err != nil {
		logf("   %v", err)
	}
	logf("")
	logf("Run time %s.", time.Since(t0).Round(time.Second))
	if *data != "" {
		if err := writeData(*data, studies); err != nil {
			fmt.Fprintln(os.Stderr, err)
			os.Exit(1)
		}
	}
}

func report(st *Study, logf func(string, ...any)) {
	d, r, p := st.Design, st.Res, st.Res.P
	logf("   best fitness %.4f (10 × (oscillation %.3f + saturation %.3f) + resonance %.3f + output %.3f; constraints %s)", st.Fitness,
		st.Scores.Osc, st.Scores.Sat, st.Scores.Mech, st.Scores.Out, viol(st.Scores.Viol))
	logf("   design: VCC %.2f V, R4 %s, R6 %s, C5 %s, C10 %s, RL %s, N2 %.0f (Ø%.2f mm), N9 %.0f (Ø%.2f mm), coil 9 %s, %s",
		d.VCC, eng(d.R4, "Ω"), eng(d.R6, "Ω"), eng(d.C5, "F"), eng(d.C10, "F"), eng(d.RL, "Ω"), d.N2, d.D2*1e3, d.N9, d.D9*1e3,
		map[bool]string{true: "aiding", false: "opposing"}[d.S9 > 0], d.Q.Name)
	if d.RE > 0 {
		logf("           RE %s", eng(d.RE, "Ω"))
	}
	if d.Blocking {
		logf("           blocking oscillator: R4 is R1 (L1 → base), coil 9 is L1 (base winding), coil 2 is L2 (collector), output Schottky → item 10 + RL; R6, C5 unused")
	}
	if d.Split {
		rest := "rest B upper %.4g T, lower %.4g T"
		logf("           two-half rod: coil 2 on the upper half, coil 9 on the lower; "+rest, st.Res.B0, st.Res.B02)
	}
	if d.TMag > 0 {
		fm, _ := d.magnets()
		sense := "aiding"
		if d.MagSign < 0 {
			sense = "bucking (like poles facing into the rod)"
		}
		logf("           end magnets: two NdFeB N42 discs Ø%.1f mm × %.2f mm, %s, MMF %.0f A (Earth's ℓ·H_E: %.2f A)", d.Diam*1e3, d.TMag*1e3, sense, fm, d.Len*HEarth)
	}
	logf("           Earth electric collector: height %.1f m, area %.2f m² → node %s (open circuit %.0f V, short circuit %.3g A, at most %.3g W)",
		d.EH, d.EA, nodeName(d.ENode), EFair*d.EH, JAir*d.EA, EFair*d.EH*JAir*d.EA/4)
	logf("   rod: %.1f mm × Ø%.1f mm, laminations %.2f mm, Nd %.4f, f_rod %.0f Hz (constant H); coils R2 %.3g Ω, R9 %.3g Ω, build %.1f / %.1f mm",
		d.Len*1e3, d.Diam*1e3, math.Min(d.Lam, d.Diam)*1e3, p.Nd, p.FMode, p.R2, p.R9, p.Build2*1e3, p.Build9*1e3)
	logf("   window (last third of %.0f ms): collector AC %.3g V rms, f %.0f Hz (f/f_rod %.3f), steady %v, Ic rms %.3g A, peak |M|/Ms %.3f, swing %.3f Ms, peak |Hm|/a %.2f",
		StopGA*1e3, r.VcAC, r.Freq, r.Freq/p.FMode, r.Steady, r.IcRMS, r.MpkOverMs, r.MSwing, r.HmPkOverA)
	logf("           strain ±%.3g ppm, magnetostriction ±%.3g ppm, mechanical gain %.2f; Vce max %.1f V, Ic max %.3g A, P_Q %.3g W, item 5 min %.2f V, item 10 min %.2f V",
		r.EpsAC*1e6, r.LamAC*1e6, r.MechGain, r.VceMax, r.IcMax, r.PQ, r.VC5Min, r.VC10Min)
	logf("           ΔE: k² = %.3f at the mean field (Hm %.0f A/m) → rod %.0f Hz at constant H, %.0f Hz at constant B", st.KE2, r.HmDC, p.FMode, st.FB)
	logf("           ∮H dB per cycle %.4g J/m³ (> 0: the core absorbs)", r.FluxLoopArea)
	ledger("whole run", r.Whole, StopGA, logf)
	ledger(fmt.Sprintf("window %.1f–%.1f ms", r.Win[0]*1e3, r.Win[1]*1e3), r.Window, r.Win[1]-r.Win[0], logf)
	logf("   P_in %.4g W, P_out %.4g W, η %.4f", r.PIn, r.POut, r.Eff)
	earthReport(st, logf)
	h := st.Half
	logf("   at dt/2: collector AC %.4g V (%+.2f %%), f %.0f Hz, P_out %.4g W (%+.2f %%), residual %.1e",
		h.VcAC, 100*(h.VcAC/r.VcAC-1), h.Freq, h.POut, 100*(h.POut/math.Max(r.POut, 1e-30)-1), h.Whole.Residual()/h.Whole.Source)
}

func nodeName(k int) string {
	return [...]string{"?", "base", "collector", "coil 9 return", "output"}[min(max(k, 0), 4)]
}

// earthReport attributes the output to the Earth: the same design without
// the Earth, with its magnetic field only, and with both links. Window
// means; the Earth's inflow is what the ledger books through each link.
func earthReport(st *Study, logf func(string, ...any)) {
	tw := StopGA / 3
	logf("   output by Earth input (window means):")
	logf("      %-28s %12s %12s %12s %12s %12s", "run", "P_DC in [W]", "Earth B [W]", "Earth E [W]", "P_out [W]", "ΔP_out [W]")
	base := st.NoEarth.POut
	for _, c := range []struct {
		name string
		r    *Result
	}{{"no Earth", st.NoEarth}, {"Earth magnetic only", st.MagOnly}, {"Earth magnetic + electric", st.Res}} {
		w := c.r.Window
		logf("      %-28s %12.6g %12.4g %12.4g %12.6g %+12.4g", c.name, w.Source/tw, w.Earth/tw, w.EarthE/tw, c.r.POut, c.r.POut-base)
	}
	r := st.Res
	ein := (r.Window.Earth + r.Window.EarthE) / tw
	dp := r.POut - base
	ratio := math.NaN()
	if ein != 0 {
		ratio = dp / ein
	}
	if a := st.Aiding; a != nil {
		w := a.Window
		logf("      %-28s %12.6g %12.4g %12.4g %12.6g %+12.4g   peak |M|/Ms %.3f, swing %.3f Ms (bucking %.3f, %.3f)",
			"magnets turned to aiding", w.Source/tw, w.Earth/tw, w.EarthE/tw, a.POut, a.POut-base, a.MpkOverMs, a.MSwing, st.Res.MpkOverMs, st.Res.MSwing)
	}
	if nm := st.NoMagnets; nm != nil {
		w := nm.Window
		logf("      %-28s %12.6g %12.4g %12.4g %12.6g %+12.4g   peak |M|/Ms %.3f (with magnets %.3f); magnets' work in the window %+.4g W",
			"Earth on, magnets removed", w.Source/tw, w.Earth/tw, w.EarthE/tw, nm.POut, nm.POut-base, nm.MpkOverMs, st.Res.MpkOverMs, st.Res.Window.Magnets/tw)
	}
	logf("      ΔP_out / Earth inflow = %.4g (ΔP_out from the DC side: %+.4g W); whole run, Earth magnetic %+.4g J (A·ℓ·H_E·ΔB), electric %+.4g J",
		ratio, r.Window.Source/tw-st.NoEarth.Window.Source/tw, r.Whole.Earth, r.Whole.EarthE)
}

func viol(v map[string]float64) string {
	var out []string
	keys := make([]string, 0, len(v))
	for k := range v {
		keys = append(keys, k)
	}
	sort.Strings(keys)
	for _, k := range keys {
		if v[k] > 0 {
			out = append(out, fmt.Sprintf("%s %.3g", k, v[k]))
		}
	}
	if len(out) == 0 {
		return "all met"
	}
	return strings.Join(out, ", ")
}

func ledger(name string, l Ledger, dur float64, logf func(string, ...any)) {
	in := l.Source + l.Earth + l.EarthE + l.Magnets
	logf("   ledger, %s [J] (mean power over %.1f ms):", name, dur*1e3)
	row := func(k string, v float64) { logf("      %-34s %+.6e  (%+.4g W)", k, v, v/dur) }
	row("in: DC input (item 1)", l.Source)
	row("in: Earth's field (static 50 µT)", l.Earth)
	row("in: Earth electric link (collector)", l.EarthE)
	if l.Magnets != 0 {
		row("in: end magnets (static MMF)", l.Magnets)
	}
	row("out: load RL", -l.Load)
	row("loss: R4", -l.R4)
	row("loss: R6", -l.R6)
	if l.RE != 0 {
		row("loss: RE", -l.RE)
	}
	row("loss: coil 2 copper", -l.Coil2)
	row("loss: coil 9 copper", -l.Coil9)
	row("loss: transistor (incl. VEBO breakdown)", -l.Transistor)
	if l.Diode != 0 {
		row("loss: output Schottky (variant C)", -l.Diode)
	}
	row("loss: electrolytic leakage", -l.Leak)
	row("loss: core hysteresis ∫(H−Hm)dB", -l.Hyst)
	row("loss: core eddy currents", -l.Eddy)
	row("loss: rod mechanical (Q)", -l.Mech)
	row("stored: end − start", -(l.StoredEnd - l.StoredStart))
	row("residual (in − out − losses − Δstored)", l.Residual())
	logf("      residual / inflow %.2e", l.Residual()/math.Max(in, 1e-30))
}

func eng(v float64, unit string) string {
	pre := []struct {
		f float64
		s string
	}{{1e6, "M"}, {1e3, "k"}, {1, ""}, {1e-3, "m"}, {1e-6, "µ"}, {1e-9, "n"}, {1e-12, "p"}}
	for _, p := range pre {
		if math.Abs(v) >= p.f {
			return fmt.Sprintf("%.3g %s%s", v/p.f, p.s, unit)
		}
	}
	return fmt.Sprintf("%.3g %s", v, unit)
}

// writeData stores the summary (JSON) and each study's last cycles (CSV).
func writeData(dir string, studies []*Study) error {
	if err := os.MkdirAll(dir, 0o755); err != nil {
		return err
	}
	type js struct {
		Material, Variant string
		Fitness           float64
		Scores            Scores
		Design            map[string]any
		Metrics           map[string]float64
		Whole, Window     map[string]float64
		History           []evo.GenStats
	}
	var all []js
	led := func(l Ledger) map[string]float64 {
		return map[string]float64{"source": l.Source, "earth": l.Earth, "earthE": l.EarthE, "magnets": l.Magnets, "load": l.Load, "R4": l.R4, "R6": l.R6, "RE": l.RE,
			"coil2": l.Coil2, "coil9": l.Coil9, "transistor": l.Transistor, "diode": l.Diode, "leak": l.Leak, "hyst": l.Hyst, "eddy": l.Eddy,
			"mech": l.Mech, "dstored": l.StoredEnd - l.StoredStart, "residual": l.Residual()}
	}
	for _, st := range studies {
		d, r := st.Design, st.Res
		all = append(all, js{Material: st.Material, Variant: st.Variant, Fitness: st.Fitness, Scores: st.Scores,
			Design: map[string]any{"VCC": d.VCC, "R4": d.R4, "R6": d.R6, "C5": d.C5, "C10": d.C10, "RL": d.RL, "N2": d.N2, "N9": d.N9,
				"D2": d.D2, "D9": d.D9, "S9": d.S9, "Q": d.Q.Name, "Len": d.Len, "Diam": d.Diam, "Lam": d.Lam, "RE": d.RE,
				"EH": d.EH, "EA": d.EA, "ENode": float64(d.ENode), "TMag": d.TMag,
				"MagSign": d.MagSign, "Split": d.Split, "Blocking": d.Blocking},
			Metrics: map[string]float64{"VcAC": r.VcAC, "Freq": r.Freq, "FMode": r.P.FMode, "FB": st.FB, "K2": st.KE2, "Mpk": r.MpkOverMs,
				"EpsAC": r.EpsAC, "LamAC": r.LamAC, "Gain": r.MechGain, "PIn": r.PIn, "POut": r.POut, "Eff": r.Eff, "IcRMS": r.IcRMS,
				"Loop": r.FluxLoopArea, "NoEarthPOut": st.NoEarth.POut, "NoEarthPIn": st.NoEarth.PIn, "HalfPOut": st.Half.POut,
				"MagOnlyPOut": st.MagOnly.POut, "MSwing": r.MSwing, "MagOnlyPIn": st.MagOnly.PIn, "Sat": st.Scores.Sat, "Out": st.Scores.Out,
				"EarthBW": r.Window.Earth / (StopGA / 3), "EarthEW": r.Window.EarthE / (StopGA / 3),
				"MagOnlyEarthBW": st.MagOnly.Window.Earth / (StopGA / 3)},
			Whole: led(r.Whole), Window: led(r.Window), History: st.History})
		name := strings.ToLower(strings.Fields(st.Material)[0]) + "_" + st.Variant
		f, err := os.Create(filepath.Join(dir, name+".csv"))
		if err != nil {
			return err
		}
		fmt.Fprintln(f, "t,vc,vb,ve,vx,vo,i2,i9,H,Hm,B,eps,lam,B2")
		t0 := r.T[len(r.T)-1] - math.Max(4/math.Max(r.Freq, 1), 2e-3)
		for i, t := range r.T {
			if t < t0 {
				continue
			}
			fmt.Fprintf(f, "%.9g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g\n", t, r.Vc[i], r.Vb[i], r.Ve[i], r.Vx[i], r.Vo[i],
				r.I2[i], r.I9[i], r.H[i], r.Hm[i], r.B[i], r.Eps[i], r.Lam[i], r.B2[i])
		}
		f.Close()
	}
	b, err := json.MarshalIndent(all, "", " ")
	if err != nil {
		return err
	}
	return os.WriteFile(filepath.Join(dir, "summary.json"), b, 0o644)
}

// cross runs each evolved variant-B design with the other rod (Terfenol-D
// ↔ Samfenol), everything else unchanged: is the result the circuit's or
// the material's?
func cross(ds []Design, logf func(string, ...any)) error {
	logf("9. Rods swapped (each evolved variant-B design with the other material, all else unchanged):")
	logf("   %-18s %-18s %8s %8s %7s %7s %7s %9s %8s %8s %8s", "design of", "rod", "f [Hz]", "f_rod", "Vc rms", "|M|/Ms", "ε ppm", "P_in [W]", "P_out", "η", "fitness")
	for _, d := range ds {
		for _, m := range []Material{Terfenol, Samfenol} {
			dd := d
			dd.Mat = m
			r, err := Run(dd, Options{Earth: true, EarthE: true, Stop: StopGA, Keep: 10})
			if err != nil {
				return err
			}
			logf("   %-18s %-18s %8.0f %8.0f %7.2f %7.3f %7.3g %9.3g %8.3g %8.3f %8.3f", d.Mat.Name, m.Name, r.Freq, r.P.FMode, r.VcAC,
				r.MpkOverMs, r.EpsAC*1e6, r.PIn, r.POut, r.Eff, fitness(Score(r)))
		}
	}
	return nil
}

// readDesigns reads the Terfenol-D and Samfenol variant-B designs of a
// summary.json written by -data.
func readDesigns(file string) ([]Design, error) {
	b, err := os.ReadFile(file)
	if err != nil {
		return nil, err
	}
	var all []struct {
		Material, Variant string
		Design            map[string]any
	}
	if err := json.Unmarshal(b, &all); err != nil {
		return nil, err
	}
	var ds []Design
	for _, s := range all {
		m := Terfenol
		switch {
		case s.Variant != "B":
			continue
		case s.Material == Samfenol.Name:
			m = Samfenol
		case s.Material != Terfenol.Name:
			continue
		}
		f := func(k string) float64 { v, _ := s.Design[k].(float64); return v }
		q, s9 := 1.0, 1.0
		for i, t := range Transistors {
			if name, _ := s.Design["Q"].(string); name == t.Name {
				q = float64(i + 1)
			}
		}
		if f("S9") < 0 {
			s9 = 2
		}
		ds = append(ds, DesignFrom([]float64{f("VCC"), f("R4"), f("R6"), f("C5"), f("C10"), f("RL"), f("N2"), f("N9"), f("D2"), f("D9"),
			f("Len"), f("Diam"), f("Lam"), s9, q, f("EH"), f("EA"), f("ENode"), f("RE")}, m))
	}
	return ds, nil
}
