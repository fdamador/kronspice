// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"errors"
	"fmt"
	"math"
	"os"
	"sort"
	"sync"
	"time"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/evo"
)

// Evolution of the drawing for more power in its 3.6 Ω load: NSGA-II (evo)
// for the most load power from the least input. The source (3 kV, 1 A
// short-circuit), the choke, the five cores, one shot per mains cycle and
// the load stay fixed.

// Limits a design must keep. The first three are ratings; the last two keep
// evolution from being paid by integration error or by stored energy.
const (
	maxC1V   = 10e3               // V on C1 (declared)
	maxC2V   = 1000.0             // V on C2, printed on the drawing
	maxFlux  = 1.2 * 220 / 222.14 // V·s in the load transformer: 1.2 × its flux at 220 V, 50 Hz
	window   = 300.0              // mm² of copper in the cores' window (declared)
	wireP    = 1.5                // mm², primary wire
	wireS    = 10.0               // mm², heavy wire
	turnLen  = 0.3                // m a turn round five cores
	leak     = 0.1e-6             // H per turn², leakage of each winding (declared)
	rhoCu    = 0.0172             // Ω·mm²/m
	tolBooks = 0.005
	tolDrift = 0.01
)

// kilovolt is Simulate with Newton tolerances that suit kilovolts, storing
// only the measured cycles; the tighter ones stall on primaries of many turns.
func (d Design) kilovolt(ctx context.Context, cycles, last int) (*Run, error) {
	return d.simulate(ctx, cycles, last, float64(cycles-last)/mains, maxStep, 1e-3, 1e-6, 1e-3)
}

// quick is the search's transient: 6 cycles, the last 2 measured.
func (d Design) quick(ctx context.Context) (*Run, error) {
	return d.kilovolt(ctx, 6, 2)
}

// Tier is one search: how far from the drawing it may go.
type Tier struct {
	Key, Name string
	Parts     bool // C1, C2 and the tank frequency are free too
	Diode     bool
	Wire      bool
}

var tiers = []Tier{
	{"turns", "printed values kept; turns, ratio and firing time free", false, false, false},
	{"parts", "same connections; C1, C2 and tank frequency free too", true, false, false},
	{"diode", "all parts free, a diode in the heavy wire", true, true, false},
	{"diodewire", "all parts free, a diode and a wire in place of the earth", true, true, true},
	{"wire", "all parts free, a wire in place of the earth, no diode", true, false, true},
}

// Space is the tier's genes.
func (t Tier) Space() evo.Space {
	s := evo.Space{
		{Name: "NP", Min: 1, Max: 150, Integer: true},
		{Name: "NS", Min: 1, Max: 28, Integer: true},
		{Name: "ratio", Min: 0.3, Max: 30},
		{Name: "fire_s", Min: 2e-3, Max: 9.9e-3},
	}
	if t.Parts {
		s = append(s, evo.Gene{Name: "C1_F", Min: 0.02e-6, Max: 2e-6},
			evo.Gene{Name: "C2_F", Min: 0.05e-6, Max: 200e-6},
			evo.Gene{Name: "tank_Hz", Min: 50, Max: 5000})
	}
	return s
}

// Design decodes genes. Added turns bring their leakage and resistance.
func (t Tier) Design(x []float64) Design {
	d := Drawn(3000)
	d.NP, d.NS, d.Ratio, d.Fire = x[0], x[1], x[2], x[3]
	if t.Parts {
		d.C1, d.C2, d.TankHz = x[4], x[5], x[6]
	}
	d.LP += leak * (sq(d.NP) - 1)
	d.RP += rhoCu * turnLen / wireP * (d.NP - 1)
	d.LW = 14e-6 + leak*sq(d.NS)
	d.RSec = rhoCu * turnLen / wireS * d.NS
	d.OneWay = t.Diode
	if t.Wire {
		d.RodR = 0.05
	}
	return d
}

// Meters is what a run is judged on.
type Meters struct {
	Pin, Load, Books, Drift, C1V, C2V, Flux float64
}

// Meters reads them from the measured window.
func (r *Run) Meters() Meters {
	a, b := r.amps("L2A"), r.amps("L2B")
	l2 := r.D.L2()
	flux := make([]float64, len(a))
	for i := range a {
		flux[i] = l2 * (a[i] + r.D.K/r.D.Ratio*b[i])
	}
	in := -r.Power("VS")
	return Meters{in, r.Power("RL"), r.Residual(), math.Abs(r.stored()) / (r.To - r.From) / in,
		r.Peak(r.diff("h", "p")), r.Peak(r.tank()), r.Peak(flux)}
}

// Over is how far the design breaks a limit, 0 when it keeps them all.
func (d Design) Over(m Meters) float64 {
	o := 0.0
	for _, x := range [][2]float64{{m.C1V, maxC1V}, {m.C2V, maxC2V}, {m.Flux, maxFlux},
		{wireP*d.NP + wireS*d.NS, window}, {m.Books, tolBooks}, {m.Drift, tolDrift}} {
		if !(x[0] <= x[1]) {
			o += math.Min(x[0]/x[1]-1, 1e6)
		}
	}
	return o
}

func (t Tier) problem() evo.Problem {
	run := func(e *evo.Eval) (Meters, error) {
		v, err := e.Memo("run", func() (any, error) {
			r, err := t.Design(e.Values).quick(e.Ctx)
			if err != nil {
				return Meters{}, err
			}
			return r.Meters(), nil
		})
		if err != nil {
			return Meters{}, err
		}
		return v.(Meters), nil
	}
	return evo.Problem{
		Space: t.Space(),
		Build: func(x []float64) (*circuit.Circuit, error) { return t.Design(x).Circuit() },
		Objectives: []evo.Objective{
			{Name: "100 W / load power (most)", Weight: 1, Eval: func(e *evo.Eval) (float64, error) {
				m, err := run(e)
				return 100 / math.Max(m.Load, 1e-12), err
			}},
			{Name: "input power / 100 W (least)", Weight: 1, Eval: func(e *evo.Eval) (float64, error) {
				m, err := run(e)
				return m.Pin / 100, err
			}},
			{Name: "limits", Weight: 1, Constraint: true, Eval: func(e *evo.Eval) (float64, error) {
				m, err := run(e)
				return t.Design(e.Values).Over(m), err
			}},
		},
	}
}

// Evolve runs one search and returns its feasible front, most load power first.
func (t Tier) Evolve(ctx context.Context, pop, gens, workers int, seed uint64) ([]Design, []Meters, error) {
	st, err := evo.Run(ctx, t.problem(), evo.Options{Population: pop, Generations: gens, Seed: seed,
		Algorithm: evo.NSGA2, Sigma: 0.15, Workers: workers, Timeout: 40 * time.Second}, nil,
		func(st *evo.State) error {
			g := st.History[len(st.History)-1]
			fmt.Fprintf(os.Stderr, "%s generation %d: %d timed out\n", t.Key, g.Generation, g.TimedOut)
			return nil
		})
	if err != nil {
		return nil, nil, err
	}
	var ds []Design
	for _, ind := range evo.ParetoFront(st.Population) {
		ds = append(ds, t.Design(ind.Values))
	}
	ms, err := measure(ctx, ds, Design.quick, workers)
	if err != nil {
		return nil, nil, err
	}
	idx := make([]int, 0, len(ds))
	for i := range ds {
		if ds[i].Over(ms[i]) == 0 {
			idx = append(idx, i)
		}
	}
	if len(idx) == 0 {
		return nil, nil, errors.New("no design keeps the limits")
	}
	sort.SliceStable(idx, func(a, b int) bool { return ms[idx[a]].Load > ms[idx[b]].Load })
	var od []Design
	var om []Meters
	for _, i := range idx {
		if n := len(om); n > 0 && om[n-1] == ms[i] {
			continue
		}
		od, om = append(od, ds[i]), append(om, ms[i])
	}
	return od, om, nil
}

// measure simulates designs, a few at a time.
func measure(ctx context.Context, ds []Design, run func(Design, context.Context) (*Run, error), workers int) ([]Meters, error) {
	ms := make([]Meters, len(ds))
	for lo := 0; lo < len(ds); lo += workers {
		hi := min(lo+workers, len(ds))
		errs := make(chan error, hi-lo)
		for i := lo; i < hi; i++ {
			go func() {
				r, err := run(ds[i], ctx)
				if err == nil {
					ms[i] = r.Meters()
				}
				errs <- err
			}()
		}
		var err error
		for i := lo; i < hi; i++ {
			err = errors.Join(err, <-errs)
		}
		if err != nil {
			return nil, err
		}
	}
	return ms, nil
}

func (d Design) row(m Meters) []float64 {
	hz := d.TankHz
	if hz == 0 {
		hz = mains
	}
	return []float64{m.Load, m.Pin, m.Load / m.Pin, d.NP, d.NS, d.Ratio, d.Fire, d.C1, d.C2, hz, m.C1V, m.C2V, m.Flux, m.Books, m.Drift}
}

var rowHead = []string{"load", "in", "eta", "np", "ns", "ratio", "fire", "c1", "c2", "tank_hz", "c1v", "c2v", "flux", "books", "drift"}

func evolveAll(ctx context.Context, dir, only string, pop, gens, workers int, seed uint64) error {
	for _, t := range tiers {
		if only != "all" && only != t.Key {
			continue
		}
		start := time.Now()
		ds, ms, err := t.Evolve(ctx, pop, gens, workers, seed)
		if err != nil {
			return fmt.Errorf("%s: %w", t.Key, err)
		}
		fmt.Printf("== %s: %s (seed %d, %d × %d, %.0f s, %d designs on the front) ==\n", t.Key, t.Name, seed, pop, gens, time.Since(start).Seconds(), len(ds))
		best := 0
		for i, m := range ms {
			if m.Load/m.Pin > ms[best].Load/ms[best].Pin {
				best = i
			}
		}
		var rows [][]float64
		for i := range ds {
			rows = append(rows, ds[i].row(ms[i]))
		}
		if err := save(dir, fmt.Sprintf("evolved_%s", t.Key), rowHead, rows); err != nil {
			return err
		}
		for _, i := range []int{0, best} {
			d, m, r := ds[i], ms[i], rows[i]
			fmt.Printf("  load %.4g W of %.4g W in (%.1f %%)\n", m.Load, m.Pin, 100*m.Load/m.Pin)
			if !d.OneWay {
				load, in := d.Twin(cycles, last, twinStep)
				fmt.Printf("    separate solver: load %.4g W of %.4g W in\n", load, in)
			}
			fmt.Printf("    turns %g : %g, load transformer %.3g : 1, C1 %.3g µF, C2 %.3g µF, tank %.4g Hz, fires at %.2f ms; C1 %.2f kV, C2 %.0f V, flux %.2f V·s, books %.0e, drift %.0e\n",
				d.NP, d.NS, d.Ratio, 1e6*d.C1, 1e6*d.C2, r[9], 1e3*d.Fire, m.C1V/1e3, m.C2V, m.Flux, m.Books, m.Drift)
		}
	}
	return nil
}

// Evolved designs, rounded to values one could build.
var (
	EvolvedEarth    = tiers[1].Design([]float64{43, 21, 4.8, 9.9e-3, 0.54e-6, 0.127e-6, 4200})
	EvolvedMost     = tiers[4].Design([]float64{51, 21, 0.8, 9.9e-3, 1.26e-6, 5.4e-6, 4300})
	EvolvedBalanced = tiers[4].Design([]float64{69, 16, 1, 9.9e-3, 0.4e-6, 5.2e-6, 4850})
	EvolvedSmall    = tiers[4].Design([]float64{85, 11, 1.46, 9.9e-3, 0.054e-6, 1.8e-6, 3800})
	evolvedDiode    = tiers[3].Design([]float64{53, 15, 1.25, 8.5e-3, 0.64e-6, 2.9e-6, 4700})
)

// finalists prints the rounded designs' books, and what each change is worth.
func finalists(ctx context.Context) error {
	type row struct {
		n string
		d Design
	}
	with := func(d Design, f func(*Design)) Design { f(&d); return d }
	thin := func(d *Design) { d.RP *= 5; d.RSec *= 5 }
	rows := []row{
		{"earth rods kept", EvolvedEarth},
		{"  windings with 5× the resistance", with(EvolvedEarth, thin)},
		{"wire, most power", EvolvedMost},
		{"wire, balanced", EvolvedBalanced},
		{"  windings with 5× the resistance", with(EvolvedBalanced, thin)},
		{"  earth rods back", with(EvolvedBalanced, func(d *Design) { d.RodR = Drawn(0).RodR })},
		{"  printed 50 Hz, 20 µF tank back", with(EvolvedBalanced, func(d *Design) { d.TankHz, d.C2 = 0, 20e-6 })},
		{"  1 : 3 turns back", with(EvolvedBalanced, func(d *Design) {
			o := Drawn(0)
			d.NP, d.NS, d.LP, d.RP, d.LW, d.RSec = o.NP, o.NS, o.LP, o.RP, o.LW, 0
		})},
		{"wire, small", EvolvedSmall},
		{"best with diode and wire", evolvedDiode},
		{"  diode removed", with(evolvedDiode, func(d *Design) { d.OneWay = false })},
	}
	rs, errs := make([]*Run, len(rows)), make([]error, len(rows))
	var wg sync.WaitGroup
	for i := range rows {
		wg.Add(1)
		go func() {
			defer wg.Done()
			c, cancel := context.WithTimeout(ctx, 40*time.Second)
			defer cancel()
			rs[i], errs[i] = rows[i].d.quick(c)
		}()
	}
	wg.Wait()
	for i, r := range rs {
		if errs[i] != nil {
			fmt.Printf("  %-34s not solved: %v\n", rows[i].n, errs[i])
			continue
		}
		m := r.Meters()
		fmt.Printf("  %-34s load %8.3g W of %5.1f W in (%4.1f %%); arc %.0f, earth or wire %.1f, supply %.0f, windings %.1f, cores %.1f, diode %.1f, load transformer %.1f W; heavy wire %.0f A, load %.0f V peak, C1 %.1f kV, C2 %.0f V, books %.0e, over limits %.2g\n",
			rows[i].n, m.Load, m.Pin, 100*m.Load/m.Pin, r.Power("SGAP", "BARC"), r.Power("RE1", "RE2"), r.Power("RS", "RB", "D1"),
			r.Power("RP", "RSEC"), r.Power("UT"), r.Power("D2"), r.Power("RFE", "RW1", "RW2"), r.Peak(r.amps("LW")), r.Peak(r.diff("o", "0")), m.C1V/1e3, m.C2V, m.Books, rows[i].d.Over(m))
	}
	fmt.Print("  separate solver (twin.go):")
	for _, d := range []Design{EvolvedEarth, EvolvedMost, EvolvedBalanced, EvolvedSmall} {
		load, in := d.Twin(cycles, last, twinStep)
		fmt.Printf("  %.4g of %.4g W", load, in)
	}
	fmt.Println()
	return nil
}
