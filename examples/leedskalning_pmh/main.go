// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command leedskalning_pmh simulates the "perpetual motion holder" of Edward
// Leedskalnin's booklet Magnetic Current (Homestead, Florida, 1945): an iron
// U with two coils, magnetized by a car battery and closed by an iron bar.
// It keeps its magnetism with the battery gone, and lights a bulb when the
// bar is pulled off.
package main

import (
	"context"
	"encoding/csv"
	"errors"
	"flag"
	"fmt"
	"log"
	"math"
	"os"
	"strconv"
	"strings"
	"sync"
)

// Pull is one charge, hold and pull-off.
func Pull(hold float64) Script {
	t := 2 + hold
	return Script{Battery: [][2]float64{{0.01, 2}}, Bulb: [][2]float64{{t - 1, t + 2}},
		Moves: []Move{{t, true}}, Stop: t + 2}
}

// Whole is the full test: charge, pull, put the bar back with no battery and
// pull again (n pulls in all), then recharge and pull once more.
func Whole(n int) Script {
	s := Script{Battery: [][2]float64{{0.01, 2}}}
	t := 5.0
	s.Moves = append(s.Moves, Move{t, true})
	for k := 1; k < n; k++ {
		s.Moves = append(s.Moves, Move{t + 2, false}, Move{t + 5, true})
		t += 5
	}
	s.Bulb = append(s.Bulb, [2]float64{4, t + 1.5})
	s.Moves = append(s.Moves, Move{t + 2, false}, Move{t + 8, true})
	s.Battery = append(s.Battery, [2]float64{t + 3, t + 5})
	s.Bulb = append(s.Bulb, [2]float64{t + 7, t + 10})
	s.Stop = t + 10
	return s
}

func main() {
	csvPath := flag.String("csv", "", "write the whole test's waveforms to this file")
	flag.Parse()
	if err := run(*csvPath); err != nil {
		log.Fatal(err)
	}
}

func run(csvPath string) error {
	ctx := context.Background()
	h := AsBuilt()
	fmt.Printf("Two %g-turn coils in series in a closed loop, the end of each joined to the start of the other; %g V battery (%g Ω) across the two joints\n", h.N, h.VB, h.RB)
	fmt.Printf("Holder: U %.2f cm² × %.1f cm, bar %.2f cm² × %.1f cm, coils %.2f Ω each, gaps %g µm each\n",
		h.Au*1e4, h.Lu*100, h.Ak*1e4, h.Lk*100, h.RC, h.G0*1e6)

	const n = 5
	s := Whole(n)
	r, err := h.Simulate(ctx, s, 2e-3)
	if err != nil {
		return err
	}
	fmt.Printf("\n1. Charge and hold\n")
	fmt.Printf("   battery on:   B %.3f T, pull on the bar %5.0f N\n", r.At(r.B, 1.99), r.Force(1.99))
	fmt.Printf("   battery off:  B %.3f T, pull on the bar %5.0f N (at 3 s after)\n", r.At(r.B, 4.99), r.Force(4.99))
	k := r.Books(0, 5)
	fmt.Printf("   current %.2f A from the battery, %.2f A in each coil, %.0e A round the loop once it is removed\n", r.Peak("RB", 1.9, 1.99), r.Peak("RCOIL1", 1.9, 1.99), r.Loop(4.9))
	fmt.Printf("   battery gave %.2f J: coils %.2f, eddy currents %.2f, hysteresis %.2f J\n", k.Battery, k.Coil, k.Eddy, k.Iron)

	fmt.Printf("\n2. Pull the bar off, put it back without the battery, pull again (bulb %g Ω)\n", h.RL)
	fmt.Println("   pull        B before  B after  peak A  peak V   bulb J  coil J  eddy J  iron J  hand J  stored J  unbalanced J")
	row := func(name string, t float64) {
		k := r.Books(t, t+1.9)
		i := r.Peak("RBULB", t, t+1.9)
		fmt.Printf("   %-10s  %6.3f    %6.3f   %6.3f  %6.2f   %6.4f  %6.4f  %6.4f  %6.4f  %6.4f  %+7.4f  %+.4f\n", name,
			r.At(r.B, t), r.At(r.B, t+1.9), i, i*h.RL, k.Bulb, k.Coil, k.Eddy, k.Iron, k.Hand, k.Stored, k.Residual)
	}
	for j := 0; j < n; j++ {
		row(strconv.Itoa(j+1), 5+5*float64(j))
	}
	row("recharged", s.Stop-2)

	fmt.Printf("\n3. How long it holds (same step limits in every run)\n")
	holds := []struct {
		n string
		t float64
	}{{"10 s", 10}, {"1 hour", 3600}, {"1 day", 86400}, {"10 days", 864000}}
	err = parallel(len(holds), func(j int) (string, error) {
		c := holds[j]
		q, err := h.Simulate(ctx, Pull(c.t), math.Max(0.02, c.t/20000))
		if err != nil {
			return "", fmt.Errorf("%s: %w", c.n, err)
		}
		t := 2 + c.t
		p := 0.0
		for _, e := range []string{"RCOIL1", "RCOIL2", "REDDY"} {
			p += q.At(q.of(q.W.P, e), t-1.5)
		}
		// flux and stored energy over the second half of the wait
		a, b := 2+c.t/2, t-1.5
		k := q.Books(a, b)
		return fmt.Sprintf("   %-9s B %.4f T (changes by %+.0e in the second half), stored energy changes by %+.0e J, heat just before the pull %.0e W, bulb %.4f J\n",
			c.n, q.At(q.B, t-0.01), q.At(q.B, b)-q.At(q.B, a), k.Stored, p, q.Heat("RBULB", t, t+2)), nil
	})
	if err != nil {
		return err
	}

	fmt.Printf("\n4. Does the bulb light? (own solver, tungsten filament of a 6.3 V 0.25 A bulb)\n")
	f := RadioBulb()
	fmt.Printf("   filament: %.3g J to reach 2200 K, cold %.1f Ω, hot %.1f Ω\n", f.C*(f.THot-293), f.Ohms(293), f.Ohms(f.THot))
	fmt.Println("   pull speed   peak A   bulb J   filament K")
	speeds := []float64{0.001, 0.01, 0.03, 0.1, 0.3, 1, 3}
	err = parallel(len(speeds), func(j int) (string, error) {
		v, g := speeds[j], h
		g.Speed = v
		q := Pull(3)
		q.Bulb[0][1] += h.GOpen / v
		q.Stop += h.GOpen / v
		// the flux leaves while the gap opens the first millimetre
		w := g.Twin(q, math.Max(1e-4, 1e-4/v), &f)
		i, T := w.Peaks()
		return fmt.Sprintf("   %5.3f m/s    %6.3f   %6.4f   %5.0f  %s\n", v, i, w.Bulb, T, glow(T)), nil
	})
	if err != nil {
		return err
	}

	fmt.Printf("\n5. What the holding depends on (1 m/s pull, 3 s hold)\n")
	fmt.Println("   case                         B held   grip N   bulb J   hand J   filament K")
	cases := []struct {
		n string
		f func(*Holder)
	}{
		{"as built", func(*Holder) {}},
		{"6.3 V car battery (booklet)", func(h *Holder) { h.VB, h.RB = 6.3, 0.02 }},
		{"loop open at one joint", func(h *Holder) { h.Open = true }},
		{"joints 5 µm (lapped)", func(h *Holder) { h.G0 = 5e-6 }},
		{"joints 100 µm (paper)", func(h *Holder) { h.G0 = 100e-6 }},
		{"joints 0.5 mm", func(h *Holder) { h.G0 = 500e-6 }},
		{"softer iron, K = 100 A/m", func(h *Holder) { h.U.K, h.Bar.K = 100, 100 }},
		{"harder steel, K = 1000 A/m", func(h *Holder) { h.U.K, h.Bar.K = 1000, 1000 }},
		{"solid bar", func(h *Holder) { h.Solid = true }},
	}
	err = parallel(len(cases), func(j int) (string, error) {
		c := cases[j]
		g := h
		c.f(&g)
		q, err := g.Simulate(ctx, Pull(3), 2e-3)
		if err != nil {
			return "", fmt.Errorf("%s: %w", c.n, err)
		}
		k := q.Books(5, 7)
		T := "    -"
		if !g.Solid { // the twin has no eddy currents in the bar
			_, x := g.Twin(Pull(3), 2e-4, &f).Peaks()
			T = fmt.Sprintf("%5.0f", x)
		}
		return fmt.Sprintf("   %-28s %6.3f   %6.1f   %6.4f   %6.4f   %s\n", c.n, q.At(q.B, 4.99), q.Force(4.99), k.Bulb, k.Hand, T), nil
	})
	if err != nil {
		return err
	}

	w := h.Twin(Pull(3), 1e-4, nil)
	q, err := h.Simulate(ctx, Pull(3), 1e-3)
	if err != nil {
		return err
	}
	i, _ := w.Peaks()
	fmt.Printf("\n6. Check: kronspice against the separate solver, %g Ω bulb\n", h.RL)
	fmt.Printf("   bulb energy %.4f / %.4f J, peak current %.4f / %.4f A\n", q.Heat("RBULB", 4, 7), w.Bulb, q.Peak("RBULB", 4, 7), i)
	if csvPath != "" {
		return r.write(csvPath)
	}
	return nil
}

// parallel runs n independent cases, at most four at a time, and prints
// their lines in order.
func parallel(n int, f func(int) (string, error)) error {
	lines, errs := make([]string, n), make([]error, n)
	var wg sync.WaitGroup
	slot := make(chan struct{}, 4)
	for j := range n {
		wg.Add(1)
		go func() {
			defer wg.Done()
			slot <- struct{}{}
			defer func() { <-slot }()
			lines[j], errs[j] = f(j)
		}()
	}
	wg.Wait()
	fmt.Print(strings.Join(lines, ""))
	return errors.Join(errs...)
}

func glow(T float64) string {
	switch {
	case T < 800:
		return "dark"
	case T < 1300:
		return "red"
	case T < 1800:
		return "orange"
	}
	return "bright"
}

func (r *Run) write(path string) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	defer f.Close()
	w := csv.NewWriter(f)
	_ = w.Write([]string{"t_s", "gap_m", "B_T", "force_N", "i_bulb_A", "i_battery_A"})
	ib, _ := r.W.ElementCurrent("RBULB")
	iv, _ := r.W.ElementCurrent("RB")
	var last []float64
	for k, t := range r.W.Time {
		x := []float64{t, r.H.Gap(r.S, t), r.B[k], r.BBar[k] * r.BBar[k] * r.H.Au / mu0, ib[k], iv[k]}
		// Keep a point when something moved by 0.2 % of its scale, or 50 ms passed.
		if last != nil && k < len(r.W.Time)-1 {
			keep := false
			for j, sc := range []float64{25, 0.02, 1.6, 400, 0.4, 0.9} {
				keep = keep || math.Abs(x[j]-last[j]) > 0.002*sc
			}
			if !keep {
				continue
			}
		}
		last = x
		rec := make([]string, len(x))
		for j, y := range x {
			rec[j] = strconv.FormatFloat(y, 'g', 7, 64)
		}
		_ = w.Write(rec)
	}
	w.Flush()
	return w.Error()
}
