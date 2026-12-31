// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command Kapanadze simulates a circulated drawing of a Kapanadze generator:
// a spark-gap pulser couples through a stack of flyback cores into a heavy
// wire between two earth rods 10 m apart, with a 50 Hz tank and a load
// transformer in the wire. See README.md.
package main

import (
	"context"
	"encoding/csv"
	"errors"
	"flag"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"runtime"
	"strconv"
	"sync"
	"time"

	"github.com/fdamador/kronspice/output"
)

const (
	cycles, last = 10, 5 // run length and measured cycles
	maxStep      = 1e-4
)

func main() {
	dir := flag.String("data", "", "write CSV files to this directory")
	only := flag.String("evolve", "", "evolve for load power instead: turns, parts, diode, wire or all")
	pop, gens := flag.Int("pop", 64, "population"), flag.Int("gens", 40, "generations")
	workers, seed := flag.Int("workers", runtime.NumCPU(), "parallel simulations"), flag.Uint64("seed", 1, "random seed")
	flag.Parse()
	limit := 5 * time.Minute
	if *only != "" {
		limit = 6 * time.Hour
	}
	ctx, cancel := context.WithTimeout(context.Background(), limit)
	defer cancel()
	run := func() error { return study(ctx, *dir) }
	if *only != "" {
		run = func() error { return evolveAll(ctx, *dir, *only, *pop, *gens, *workers, *seed) }
	}
	if err := run(); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}

// runAll simulates designs in parallel, results in order.
func runAll(ctx context.Context, ds ...Design) ([]*Run, error) {
	return runEach(ds, func(d Design) (*Run, error) { return d.Simulate(ctx, cycles, last, maxStep) })
}

func runEach(ds []Design, run func(Design) (*Run, error)) ([]*Run, error) {
	rs, errs := make([]*Run, len(ds)), make([]error, len(ds))
	var wg sync.WaitGroup
	for i, d := range ds {
		wg.Add(1)
		go func() {
			defer wg.Done()
			rs[i], errs[i] = run(d)
		}()
	}
	wg.Wait()
	return rs, errors.Join(errs...)
}

func study(ctx context.Context, dir string) error {
	volts := []float64{1000, 2000, 3000}
	d3 := Drawn(3000)

	fmt.Println("== 1. The drawing as it stands: where the power goes (means over 5 cycles) ==")
	rs, err := runAll(ctx, Drawn(volts[0]), Drawn(volts[1]), Drawn(volts[2]))
	if err != nil {
		return err
	}
	fmt.Println("  source   C1 at firing  C1's energy × 50 Hz |  input   arc   earth rods  source+choke+diode  primary loop  cores  iron loss    load      books")
	var rows [][]float64
	for i, r := range rs {
		q := []float64{volts[i], -r.Charge(), r.Bank(), -r.Power("VS"), r.Power("SGAP", "BARC"), r.Power("RE1", "RE2"),
			r.Power("RS", "RB", "D1"), r.Power("RP"), r.Power("UT"), r.Power("RFE"), r.Power("RL")}
		fmt.Printf("  %.0f kV   %7.0f V     %6.1f W            | %6.1f  %5.1f  %6.1f      %6.1f              %6.2f        %5.2f  %.1e    %.1e W  %.0e\n",
			volts[i]/1e3, q[1], q[2], q[3], q[4], q[5], q[6], q[7], q[8], q[9], q[10], r.Residual())
		rows = append(rows, q)
	}
	if err := save(dir, "books", []string{"vs", "vc", "bank", "in", "arc", "earth", "supply", "primary", "cores", "iron", "load"}, rows); err != nil {
		return err
	}
	r3 := rs[2]
	fine, err := d3.Simulate(ctx, cycles, last, maxStep/10)
	if err != nil {
		return err
	}
	fmt.Printf("  check at 3 kV with 10× finer steps: input %.2f W (%.2f), load %.3g W (%.3g)\n",
		-fine.Power("VS"), -r3.Power("VS"), fine.Power("RL"), r3.Power("RL"))

	fmt.Println("\n== 2. Why the load gets nothing ==")
	for i, r := range rs {
		e, err := r.EMF50()
		if err != nil {
			return err
		}
		p, _, _, err := r.D.Linear(r.D.EMFBound() / math.Sqrt2)
		if err != nil {
			return err
		}
		fmt.Printf("  %.0f kV: heavy wire %.1f kV and %.0f A peak in the pulse; 50 Hz part of its EMF %.2g V peak, at most %.2f V with these cores (%.2g W in the load); tank peak %.2f V\n",
			volts[i]/1e3, r.Peak(r.diff("w0", "w1"))/1e3, r.Peak(r.amps("LW")), e, r.D.EMFBound(), p, r.Peak(r.tank()))
	}
	if err := waves(dir, r3); err != nil {
		return err
	}

	fmt.Println("\n== 3. Changing the pulse side (3 kV) ==")
	best, err := d3.BestLoad()
	if err != nil {
		return err
	}
	type variant struct {
		n string
		f func(*Design)
	}
	vs := []variant{
		{"as drawn", func(*Design) {}},
		{fmt.Sprintf("best load, %.1f Ω", best), func(d *Design) { d.RL = best }},
		{"10 : 30 turns", func(d *Design) { d.NP, d.NS = 10, 30 }},
		{"10 : 3 turns", func(d *Design) { d.NP, d.NS = 10, 3 }},
		{"wire instead of earth (0.1 Ω)", func(d *Design) { d.RodR = 0.05 }},
		{"diode in the heavy wire", func(d *Design) { d.OneWay = true }},
		{"diode and wire", func(d *Design) { d.OneWay, d.RodR = true, 0.05 }},
		{"diode, wire, 10 : 30 turns", func(d *Design) { d.OneWay, d.RodR, d.NP, d.NS = true, 0.05, 10, 30 }},
	}
	ds := make([]Design, len(vs))
	for i, v := range vs {
		ds[i] = d3
		v.f(&ds[i])
	}
	vr, err := runEach(ds, func(d Design) (*Run, error) { return d.kilovolt(ctx, cycles, last) })
	if err != nil {
		return err
	}
	for i, r := range vr {
		in, l := -r.Power("VS"), r.Power("RL")
		fmt.Printf("  %-31s input %6.1f W, earth or wire %6.2f W, tank peak %6.1f V, load %7.1e W, efficiency %.0e, books %.0e\n",
			vs[i].n, in, r.Power("RE1", "RE2"), r.Peak(r.tank()), l, l/in, r.Residual())
	}

	fmt.Println("\n== 4. What the 50 Hz tank does pick up: a 50 Hz voltage already between the rods (pulser off) ==")
	fmt.Println("  loop earth  best load | load power at 1 V      5 V     230 V | needed between the rods for 1 kW, with loop current and power taken")
	rows = nil
	for _, loop := range []float64{2 * d3.RodR, 50, 20, 10, 4, 1} {
		d := d3
		d.RodR = loop / 2
		if d.RL, err = d.BestLoad(); err != nil {
			return err
		}
		p1, t1, i1, err := d.Linear(1)
		if err != nil {
			return err
		}
		v := math.Sqrt(1000 / p1)
		fmt.Printf("  %6.1f Ω    %5.2f Ω   |    %8.3g W  %8.3g W %8.4g W | %5.0f V, %5.1f A, %6.0f W\n", loop, d.RL, p1, 25*p1, sq(230)*p1, v, v*i1, sq(v)*t1)
		rows = append(rows, []float64{loop, d.RL, p1, v, v * i1, sq(v) * t1})
	}
	if err := save(dir, "ground", []string{"loop", "rl", "p1", "v1kw", "i1kw", "taken"}, rows); err != nil {
		return err
	}

	fmt.Println("\n== 5. The bench test: 1 V between the rods, pulser on and off ==")
	on, off := d3, d3
	on.VG, off.VG, off.VS = 1, 1, 0
	br, err := runAll(ctx, on, off)
	if err != nil {
		return err
	}
	fmt.Printf("  load %.5g W with the 3 kV pulser on (%.0f W into it), %.5g W with it off\n", br[0].Power("RL"), -br[0].Power("VS"), br[1].Power("RL"))

	fmt.Println("\n== 6. Evolved designs, rounded (3 kV; -evolve all repeats the search) ==")
	return finalists(ctx)
}

// waves writes one cycle and one pulse of a run.
func waves(dir string, r *Run) error {
	if dir == "" {
		return nil
	}
	t, src, c1 := r.W.Time, r.diff("s", "a"), r.diff("p", "h")
	arc, sec, tank := r.amps("BARC"), r.amps("LW"), r.tank()
	head := []string{"t", "source", "c1", "arc", "secondary", "tank"}
	at := func(x, zero float64) []float64 {
		q := []float64{x - zero}
		for _, y := range [][]float64{src, c1, arc, sec, tank} {
			q = append(q, output.Interp(t, y, x))
		}
		return q
	}
	var cyc, pul [][]float64
	for i := 0; i <= 1000; i++ {
		cyc = append(cyc, at(r.To-0.02+0.02*float64(i)/1000, r.To-0.02))
	}
	fire := r.To - 0.02 + r.D.Fire
	for i := 0; i <= 1000; i++ {
		pul = append(pul, at(fire+20e-6*float64(i)/1000, fire))
	}
	return errors.Join(save(dir, "cycle", head, cyc), save(dir, "pulse", head, pul))
}

func save(dir, name string, head []string, rows [][]float64) error {
	if dir == "" {
		return nil
	}
	if err := os.MkdirAll(dir, 0o755); err != nil {
		return err
	}
	f, err := os.Create(filepath.Join(dir, name+".csv"))
	if err != nil {
		return err
	}
	w := csv.NewWriter(f)
	w.Write(head)
	for _, r := range rows {
		s := make([]string, len(r))
		for i, x := range r {
			s[i] = strconv.FormatFloat(x, 'g', 7, 64)
		}
		w.Write(s)
	}
	w.Flush()
	return errors.Join(w.Error(), f.Close())
}
