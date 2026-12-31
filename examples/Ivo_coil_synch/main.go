// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command Ivo_coil_synch simulates one output coil fed by two sources held
// in step: a Tesla secondary whose top load is a parallel bifilar coil
// (high voltage, low current) and series bifilar coils on half-bridges (high
// current, low voltage), all immersed in degassed oil. See README.md.
package main

import (
	"context"
	"encoding/csv"
	"errors"
	"flag"
	"fmt"
	"math"
	"math/cmplx"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"sync"
	"time"
)

func main() {
	part := flag.String("part", "study", "study | control | tune | frontier | bridge | panel | radiation | matched | evolve-matched | control-matched")
	dir := flag.String("data", "", "write CSV files to this directory")
	loads := flag.String("loads", "", "frontier: comma-separated loads (default all)")
	flag.IntVar(&bridgeCycles, "cycles", bridgeCycles, "bridge: cycles from switch-on")
	flag.IntVar(&bridgeSteps, "steps", bridgeSteps, "bridge: time steps per cycle")
	flag.Parse()
	f := map[string]func(string) error{"study": study, "control": control, "tune": tune, "bridge": bridge, "panel": panel, "radiation": radiation, "matched": matched, "evolve-matched": evolveMatched, "control-matched": controlMatched,
		"frontier": func(dir string) error { return frontier(dir, *loads) }}[*part]
	if f == nil {
		fmt.Fprintln(os.Stderr, "unknown part", *part)
		os.Exit(2)
	}
	if err := f(*dir); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}

var bridgeCycles, bridgeSteps = 80, 240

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
	if err := w.Error(); err != nil {
		f.Close()
		return err
	}
	return f.Close()
}

func describe(name string, d Design, s *State, p *Pair) {
	h, l := d, d
	h.VB, l.VH = 0, 0
	ph, pl := p.At(h), p.At(l)
	fmt.Printf("%s: output coil %d t, series bifilar 2 × %d t, HV coil 2 × %d t, gap %.1f mm, load %.0f Ω ∥ %.2f nF\n",
		name, d.NO, d.NS, d.NP, d.Gap*1e3, d.RL, d.CO*1e9)
	fmt.Printf("  tuned: f %.2f kHz, series capacitors %.1f nF, HV phase %.0f°\n", d.F/1e3, d.CS*1e9, d.Phase)
	fmt.Printf("  load: %.0f V × %.3f A = %.0f W;  inputs: HV %.0f W + half-bridges %.0f W, efficiency %.3f\n",
		s.Volts(), s.Amps(), s.Watts(), s.PH(), s.PL(), s.Watts()/(s.PH()+s.PL()))
	fmt.Printf("  HV coil %.1f kV peak, %.2f A rms in the Tesla secondary; series coils %.1f / %.1f A at %.1f V peak; output coil %.1f A; field %.2f kV/mm; over ratings %.3f\n",
		s.VTop()/1e3, cmplx.Abs(s.cur("LSEC"))/rt2, s.coilAmps("A"), s.coilAmps("B"), d.VB, s.coilAmps("O"), s.Field()/1e6, s.Over())
	fmt.Printf("  HV drive alone %.0f V, %.1f W (takes %.0f W);  half-bridges alone %.0f V, %.1f W (take %.0f W)\n",
		ph.Volts(), ph.Watts(), ph.PH(), pl.Volts(), pl.Watts(), pl.PL())
	fmt.Printf("  sum of powers %.0f W;  in step (√P1 + √P2)² = %.0f W;  both %.0f W\n",
		ph.Watts()+pl.Watts(), sq(math.Sqrt(ph.Watts())+math.Sqrt(pl.Watts())), s.Watts())
}

func sq(x float64) float64 { return x * x }

func study(dir string) error {
	fmt.Println("== 1. The question: 1000 V / 1 mA and 10 V / 100 A into coil 2 ==")
	qs, err := question()
	if err != nil {
		return err
	}
	for _, j := range qs {
		fmt.Printf("  %-56s %9.4g V  %9.4g A  %8.4g W  (sources can give %.0f W)\n", j.Name, j.V, j.I, j.P, j.PMax)
	}

	fmt.Println("\n== 2. The two designs ==")
	t := teslaCoil
	fmt.Printf("  Tesla transformer: Ls %.2f mH, self-C %.1f pF in oil, primary %.2f µH, k %.3f\n", t.Ls*1e3, t.Cs*EpsOil*1e12, t.Lp*1e6, t.M/math.Sqrt(t.Lp*t.Ls))
	d := KVA()
	st, p, s, err := d.Operate()
	if err != nil {
		return err
	}
	describe("KVA", d, s, p)
	x, err := d.solve(st, d.drives())
	if err != nil {
		return err
	}
	fmt.Printf("  kronspice AC on the same circuit: %.2f W at the load, inflow %.3f W, dissipation %.3f W, residual %.1e\n", x.Watts(), x.Inflow, x.Diss, x.Residual)
	b := Balanced()
	_, pb, sb, err := b.Operate()
	if err != nil {
		return err
	}
	describe("Balanced", b, sb, pb)

	fmt.Println("\n== 3. One source, as the load sees it ==")
	for _, q := range []struct {
		n string
		d Design
	}{{"KVA", d}, {"Balanced", b}} {
		th, err := q.d.Thevenin(NewStack(q.d))
		if err != nil {
			return err
		}
		v := q.d.drives()
		oc := th.VocH*v.h + th.VocL*v.a
		fmt.Printf("  %-9s open-circuit %.0f V (HV part %.0f, half-bridges %.0f, %.1f° apart), short-circuit %.2f A, impedance %.0f %+.0fj Ω\n", q.n,
			cmplx.Abs(oc)/rt2, cmplx.Abs(th.VocH*v.h)/rt2, cmplx.Abs(th.VocL*v.a)/rt2,
			math.Abs(cmplx.Phase(th.VocH*v.h/(th.VocL*v.a)))*180/math.Pi, cmplx.Abs(oc/th.Z)/rt2, real(th.Z), imag(th.Z))
	}
	fmt.Println("  same machine and drives, other loads (frequency and phase untouched):")
	n, err := d.Net(st)
	if err != nil {
		return err
	}
	var rows [][]float64
	for _, rl := range []float64{10, 50, 100, 250, 500, 1000, 2000, 5000, 10000} {
		q := d
		q.RL = rl
		pp, err := n.units(q)
		if err != nil {
			return err
		}
		u := pp.At(q)
		e := math.Remainder(pp.BestPhase()-d.Phase, 360)
		fmt.Printf("    %6.0f Ω  %6.0f V  %6.3f A  %6.0f W  over ratings %.2f  best phase moved %+.2f°\n", rl, u.Volts(), u.Amps(), u.Watts(), u.Over(), e)
		rows = append(rows, []float64{rl, u.Volts(), u.Amps(), u.Watts(), u.Over(), e})
	}
	if err := save(dir, "load", []string{"RL", "V", "I", "P", "over", "dphase"}, rows); err != nil {
		return err
	}

	fmt.Println("\n== 4. Which knob does what (KVA, fixed 1 kΩ load) ==")
	for _, k := range []struct {
		n    string
		h, l float64
	}{{"as designed", 1, 1}, {"HV drive off", 0, 1}, {"HV drive × 2", 2, 1}, {"half-bridges off", 1, 0}, {"half-bridges × 0.5", 1, .5}, {"both × 0.5", .5, .5}} {
		q := d
		q.VH, q.VB = k.h*d.VH, k.l*d.VB
		u := p.At(q)
		fmt.Printf("  %-19s %5.0f V  %.3f A  %5.0f W   inputs %5.0f + %5.0f W\n", k.n, u.Volts(), u.Amps(), u.Watts(), u.PH(), u.PL())
	}
	rows = nil
	for a := 0.0; a <= 360; a += 5 {
		q, r := d, b
		q.Phase += a
		r.Phase += a
		u, v := p.At(q), pb.At(r)
		rows = append(rows, []float64{a, u.Watts(), u.PH(), u.PL(), v.Watts(), v.PH(), v.PL()})
	}
	fmt.Printf("  HV phase off by 0 / 45 / 90 / 180°: KVA %.0f / %.0f / %.0f / %.0f W, Balanced %.0f / %.0f / %.0f / %.0f W\n",
		rows[0][1], rows[9][1], rows[18][1], rows[36][1], rows[0][4], rows[9][4], rows[18][4], rows[36][4])
	if err := save(dir, "phase", []string{"off", "Pkva", "PHkva", "PLkva", "Pbal", "PHbal", "PLbal"}, rows); err != nil {
		return err
	}

	if err := gapStudy(dir, d); err != nil {
		return err
	}
	if err := windings(d, st, s); err != nil {
		return err
	}

	fmt.Println("\n== 7. Coil 2 as a shield between the HV and the high-current coils (KVA) ==")
	h := s.Shield(st)
	fmt.Printf("  electric: screening factor %.0f; HV → series coil capacitance %.4f pF against %.1f pF with coil 2 taken away\n", h.Mu, h.CWith*1e12, h.CBare*1e12)
	fmt.Printf("            current it carries into the low-voltage coil %.3f mA rms against %.0f mA; coil 2's own voltage drives %.0f mA\n", h.IWith*1e3, h.IBare*1e3, h.IOut*1e3)
	fmt.Printf("  magnetic: not a shield: k(HV, series) %.3f, k(HV, output) %.3f, k(output, series) %.3f\n", h.KPS, h.KPO, h.KOS)

	fmt.Println("\n== 8. Degassed oil against air (KVA geometry, each retuned) ==")
	for _, air := range []bool{false, true} {
		q := d
		q.Air = air
		if _, _, _, err := q.Operate(); err != nil {
			return err
		}
		fmt.Printf("  %-4s f %.1f kHz, C_gap %.1f pF, HV coil rated %.0f kV peak, at most %.2f A peak across the gap (%.0f kVA)\n",
			map[bool]string{false: "oil", true: "air"}[air], q.F/1e3, q.CGap()*1e12, q.VRated()/1e3, q.MaxInjected(), q.MaxInjected()*q.VRated()/2e3)
	}
	return nil
}

// gapStudy moves the HV coil and accounts for every impedance that follows.
func gapStudy(dir string, d Design) error {
	fmt.Println("\n== 5. Distance between the HV coil and the output coil (KVA) ==")
	fmt.Println("  gap    C_gap  |X_gap|   HV coil Z      source Z at load   V rated |  fixed settings   | phase only | retuned          | retuned + matched load")
	fmt.Println("  mm      pF      kΩ        kΩ               Ω               kV     |  W    out of step |    W       |  f kHz  phase  W | Ω      V     A     W")
	var rows [][]float64
	for _, g := range []float64{5, 10, 15, 20, 30, 40, 50, 54, 57, 60, 70, 80} {
		x := d
		x.Gap = g * 1e-3
		st := NewStack(x)
		pf, err := x.units(st)
		if err != nil {
			return err
		}
		fix := pf.At(x)
		off := math.Remainder(pf.BestPhase()-x.Phase, 360)
		ph := x
		ph.Phase = pf.BestPhase()
		only := pf.At(ph)
		r := x
		if err := r.Tune(st); err != nil {
			return err
		}
		pr, err := r.units(st)
		if err != nil {
			return err
		}
		r.Phase = pr.BestPhase()
		re := pr.At(r)
		th, err := r.Thevenin(st)
		if err != nil {
			return err
		}
		m := r
		m.RL = cmplx.Abs(th.Z)
		pm, err := m.units(st)
		if err != nil {
			return err
		}
		mt := pm.At(m)
		h := r
		h.VB = 0
		zt := pr.At(h).ZTop() // what the Tesla secondary drives, on its own
		xg := 1 / (2 * math.Pi * r.F * r.CGap())
		fmt.Printf("  %3.0f  %6.1f  %6.1f  %5.2f%+7.1fj  %5.0f %+6.0fj  %7.0f    | %5.0f    %+4.0f°   | %5.0f      | %6.1f  %3.0f° %5.0f | %5.0f %5.0f %5.2f %5.0f\n",
			g, r.CGap()*1e12, xg/1e3, real(zt)/1e3, imag(zt)/1e3, real(th.Z), imag(th.Z), r.VRated()/1e3,
			fix.Watts(), off, only.Watts(), r.F/1e3, r.Phase, re.Watts(), m.RL, mt.Volts(), mt.Amps(), mt.Watts())
		rows = append(rows, []float64{g, r.CGap() * 1e12, xg, real(zt), imag(zt), real(th.Z), imag(th.Z), r.VRated(),
			fix.Watts(), off, only.Watts(), r.F, r.Phase, re.Watts(), m.RL, mt.Volts(), mt.Amps(), mt.Watts(), re.Over(), mt.Over(), r.MaxInjected()})
	}
	fmt.Printf("  largest current the oil lets across the gap: %.1f A peak at 5 mm, %.1f A at 80 mm (ω·ε·area·E: only the frequency changes it)\n",
		rows[0][20], rows[len(rows)-1][20])
	return save(dir, "gap", []string{"gap", "Cgap", "Xgap", "ZtopR", "ZtopX", "ZthR", "ZthX", "Vrated", "Pfixed", "off", "Pphase", "f", "phase", "Pretuned",
		"Rmatch", "Vm", "Im", "Pm", "overRetuned", "overMatched", "Imax"}, rows)
}

// windings tests the drawing's two captions.
func windings(d Design, st *Stack, s *State) error {
	fmt.Println("\n== 6. The captions: what each winding does to E and B (KVA geometry) ==")
	fmt.Println("  HV coil at 10 kV peak, half-bridges at 0 V; field energy stored by the coil, and its effect at the load:")
	for _, w := range []HVWinding{ParallelSame, ParallelOpposed, OpposedClosed} {
		q := d
		q.HV = w
		stw := NewStack(q)
		all, err := q.units(stw)
		if err != nil {
			return err
		}
		k := 10e3 / all.H.VTop()
		q.NoHVMagnetic = true
		e, err := q.units(stw)
		if err != nil {
			return err
		}
		q.NoHVMagnetic, q.NoHVElectric = false, true
		m, err := q.units(stw)
		if err != nil {
			return err
		}
		ue := 0.25 * (q.CGap() + q.eps()*coax(q.RP(), CanOver*q.RP(), Height)) * 1e8
		um := 0.0
		for i, a := range stw.Sec {
			for j, b := range stw.Sec {
				if a.coil == "P" && b.coil == "P" {
					um += 0.25 * stw.M[i][j] * real(all.H.I["L"+a.name()]*cmplx.Conj(all.H.I["L"+b.name()])) * k * k
				}
			}
		}
		fmt.Printf("    %-34s electric %.3g J, magnetic %.3g J (ratio %.0f);  at the load: both %.0f V, electric only %.0f V, magnetic only %.0f V\n",
			w, ue, um, ue/um, all.H.Volts()*k, e.H.Volts()*10e3/e.H.VTop(), m.H.Volts()*10e3/m.H.VTop())
	}
	sum := func(a, b string, one bool) float64 {
		t := 0.0
		for i, x := range st.Sec {
			for j, y := range st.Sec {
				if x.coil == a && y.coil == b && (!one || (x.strand == 0 && y.strand == 0)) {
					t += st.M[i][j]
				}
			}
		}
		return t
	}
	fmt.Printf("  Series bifilar coil A: %.2f µH, one strand alone %.2f µH (×%.2f): the strands' magnetic fields add\n", sum("A", "A", false)*1e6, sum("A", "A", true)*1e6, sum("A", "A", false)/sum("A", "A", true))
	ma, mb := sum("A", "O", false), sum("B", "O", false)
	fmt.Printf("  Coils A and B on the output coil: M %.1f and %.1f µH; currents together %.1f µH, opposed (the drawing's arrows, if simultaneous) %.1f µH\n", ma*1e6, mb*1e6, (ma+mb)*1e6, math.Abs(ma-mb)*1e6)
	for _, anti := range []bool{false, true} {
		q := d
		q.Anti = anti
		if err := q.Tune(st); err != nil {
			return err
		}
		p, err := q.units(st)
		if err != nil {
			return err
		}
		amps := math.Max(p.L.coilAmps("A"), p.L.coilAmps("B"))
		k := 30 / amps
		fmt.Printf("    half-bridges %-13s at 30 A: %.0f V at the load, %.0f W from the bus, %.0f W delivered\n", map[bool]string{false: "in phase", true: "in antiphase"}[anti], p.L.Volts()*k, p.L.PL()*k*k, p.L.Watts()*k*k)
	}
	q := d
	q.NoSElectric = true
	pe, err := q.units(st)
	if err != nil {
		return err
	}
	l := d
	l.VH = 0
	pa, err := d.units(st)
	if err != nil {
		return err
	}
	fmt.Printf("  Series coils' electric field on the output coil: load %.1f V with it, %.1f V without\n", pa.At(l).Volts(), pe.At(l).Volts())
	return nil
}

// Full is the reported feedback run: load steps, the HV coil moved both
// ways.
func Full(d Design, set float64) Scenario {
	return Scenario{Stop: 0.50, Set: set, Loops: true, VLoop: true, True: true, Events: []Event{
		{T: 0.04, RL: 0.7 * d.RL}, {T: 0.07, RL: 1.3 * d.RL}, {T: 0.10, RL: d.RL},
		{T: 0.12, Dur: 0.06, Gap: d.Gap - 3e-3}, {T: 0.30, Dur: 0.06, Gap: d.Gap + 2e-3}}}
}

func control(dir string) error {
	ctx := context.Background()
	fmt.Println("== Feedback: voltage, phase and frequency loops (PID gains", fmt.Sprintf("%+v", Tuned)+") ==")
	for _, q := range []struct {
		n   string
		d   Design
		set float64
	}{{"kva", KVA(), 800}, {"balanced", Balanced(), 1200}} {
		d := q.d
		if _, _, _, err := d.Operate(); err != nil {
			return err
		}
		modes := []struct {
			n        string
			loops, v bool
		}{{"closed", true, true}, {"voltage_only", false, true}, {"open", false, false}}
		runs, errs := make([][]Sample, len(modes)), make([]error, len(modes))
		var wg sync.WaitGroup
		for i, m := range modes {
			wg.Add(1)
			go func() {
				defer wg.Done()
				sc := Full(d, q.set)
				sc.Loops, sc.VLoop = m.loops, m.v
				runs[i], errs[i] = Control(ctx, d, Tuned, sc)
			}()
		}
		wg.Wait()
		if err := errors.Join(errs...); err != nil {
			return err
		}
		for i, m := range modes {
			var rows [][]float64
			var ev, ee, n, vmax, emax float64
			quiet := [3]float64{} // worst error in the last 30 ms before each gap move and at the end
			for _, s := range runs[i] {
				rows = append(rows, []float64{s.T, s.V, s.W, s.U, s.F, s.Phi, s.RL, s.Gap, s.Err, s.Res, s.Seen, s.VTop, s.IA})
				if s.T > 0.02 {
					ev += sq(s.V/q.set - 1)
					ee += sq(s.Err)
					n++
					vmax, emax = math.Max(vmax, s.V), math.Max(emax, math.Abs(s.Err))
				}
				for k, end := range []float64{0.12, 0.30, 0.50} {
					if s.T > end-0.03 && s.T < end {
						quiet[k] = math.Max(quiet[k], math.Abs(s.Err))
					}
				}
			}
			z := runs[i][len(runs[i])-1]
			fmt.Printf("  %-9s %-13s rms voltage error %.2f %%, peak %.0f V;  out of step: rms %.0f°, worst %.0f°, settled within %.1f° / %.1f° / %.1f° (design gap, −3 mm, +2 mm);  end: %.0f V, f %.2f kHz\n",
				q.n, m.n, 100*math.Sqrt(ev/n), vmax, math.Sqrt(ee/n), emax, quiet[0], quiet[1], quiet[2], z.V, z.F/1e3)
			if err := save(dir, "control_"+q.n+"_"+m.n, []string{"t", "V", "W", "u", "f", "phi", "RL", "gap", "err", "res", "seen", "Vtop", "IA"}, rows); err != nil {
				return err
			}
		}
	}
	fmt.Println("  What the voltage loop hides: input needed for the same load voltage after the move, steady state")
	for _, q := range []struct {
		n   string
		d   Design
		set float64
	}{{"kva", KVA(), 800}, {"balanced", Balanced(), 1200}} {
		d := q.d
		if _, _, _, err := d.Operate(); err != nil {
			return err
		}
		for _, dg := range []float64{0, -3e-3, 2e-3} {
			x := d
			x.Gap += dg
			st := NewStack(x)
			for _, follow := range []bool{false, true} {
				y := x
				cs := y.CS
				if follow {
					if err := y.Tune(st); err != nil {
						return err
					}
					y.CS = cs // the loops move frequency and phase only
				}
				p, err := y.units(st)
				if err != nil {
					return err
				}
				if follow {
					y.Phase = p.BestPhase()
				}
				u := q.set / p.At(y).Volts()
				y.VH, y.VB = u*y.VH, u*y.VB
				s := p.At(y)
				fmt.Printf("    %-9s %+.0f mm, %-15s %.0f V, %4.0f W out;  HV %5.0f + half-bridges %5.0f = %5.0f W in, efficiency %.3f;  most inside the ratings %5.0f W\n", q.n, dg*1e3,
					map[bool]string{false: "settings fixed", true: "loops following"}[follow], s.Volts(), s.Watts(), s.PH(), s.PL(), s.PH()+s.PL(), s.Watts()/(s.PH()+s.PL()), most(p, y))
			}
		}
	}
	return nil
}

// most is the largest load power inside the ratings with the drives kept in
// their proportion.
func most(p *Pair, d Design) float64 {
	lo, hi := 0.0, 10.0
	for i := 0; i < 50; i++ {
		x := d
		u := (lo + hi) / 2
		x.VH, x.VB = u*d.VH, u*d.VB
		if p.At(x).Over() > 0 {
			hi = u
		} else {
			lo = u
		}
	}
	x := d
	x.VH, x.VB = lo*d.VH, lo*d.VB
	return p.At(x).Watts()
}

func tune(string) error {
	d := KVA()
	if _, _, _, err := d.Operate(); err != nil {
		return err
	}
	g, r, err := TuneGains(context.Background(), d, 800, 32, 16, 1)
	if err != nil {
		return err
	}
	fmt.Printf("%+v\nscore %.5f, %d runs, %d timed out\n", g, r.Best.Fitness, r.Evaluations, r.History[len(r.History)-1].TimedOut)
	return nil
}

func bridge(dir string) error {
	d := KVA()
	st, _, s, err := d.Operate()
	if err != nil {
		return err
	}
	fmt.Printf("== Switching half-bridges on a %.1f V bus (kronspice transient) ==\n", d.BusVolts())
	t0 := time.Now()
	cycles := float64(bridgeCycles)
	r, w, err := d.RunBridge(context.Background(), st, bridgeCycles, bridgeSteps)
	if err != nil {
		return err
	}
	fmt.Printf("  after %.0f cycles: load %.1f V, %.1f W; bus %.1f W, HV drive %.1f W;  sinusoidal model %.1f V, %.1f W; %.1f W, %.1f W\n",
		cycles, r.Volts, r.Watts, r.PBus, r.PHV, s.Volts(), s.Watts(), s.PL(), s.PH())
	fmt.Printf("  ledger: residual %.1e, integration mismatch %.1e of the energy in; %d steps, %s\n", r.Residual, r.Mismatch, r.Steps, time.Since(t0).Round(time.Second))
	var rows [][]float64
	vo, _ := w.NodeVoltage("out")
	vt, _ := w.NodeVoltage("top")
	sa, _ := w.NodeVoltage("sa")
	ia, _ := w.ElementCurrent("CSA")
	last := -1.0
	T := 1 / d.F
	for k, t := range w.Time {
		if t > (cycles-3)*T && t-last > T/200 {
			last = t
			rows = append(rows, []float64{t - (cycles-3)*T, sa[k], ia[k], vt[k], vo[k], vo[k] / d.RL})
		}
	}
	return save(dir, "bridge", []string{"t", "Vsw", "IA", "Vtop", "Vout", "Iout"}, rows)
}

// frontier evolves the machine for each load with and without the HV drive.
func frontier(dir, loads string) error {
	all := []float64{30, 100, 300, 1000, 3000, 10000}
	if loads != "" {
		all = nil
		var x float64
		for _, s := range strings.Split(loads, ",") {
			if _, err := fmt.Sscan(s, &x); err != nil {
				return err
			}
			all = append(all, x)
		}
	}
	fmt.Println("== Most power inside the ratings, by load (both searches start from the two reference designs; best of seeds 1–2, population 48, 24 generations) ==")
	start := []Design{KVA(), Balanced()}
	for i := range start {
		if _, _, _, err := start[i].Operate(); err != nil {
			return err
		}
	}
	var rows [][]float64
	for _, rl := range all {
		for _, no := range []bool{true, false} {
			q := Search{RL: rl, Cap: true, NoHV: no}
			var best *State
			var bp *Pair
			for seed := uint64(1); seed <= 2; seed++ {
				d, _, err := q.Evolve(context.Background(), 48, 24, seed, start...)
				if err != nil {
					return err
				}
				_, p, s, err := d.Operate()
				if err != nil {
					return err
				}
				if best == nil || s.Watts()-1e4*s.Over() > best.Watts()-1e4*best.Over() {
					best, bp = s, p
				}
			}
			d := best.D
			h, l := d, d
			h.VB, l.VH = 0, 0
			fmt.Printf("  %6.0f Ω %-8s %6.0f V × %6.3f A = %5.0f W  (alone: HV %4.0f, half-bridges %4.0f W)  in %4.0f + %4.0f W  over %.3f  | f %.1f kHz NO %d NS %d NP %d gap %.1f mm CO %.3g F VH %.1f VB %.1f\n",
				rl, map[bool]string{true: "no HV", false: "with HV"}[no], best.Volts(), best.Amps(), best.Watts(), bp.At(h).Watts(), bp.At(l).Watts(),
				best.PH(), best.PL(), best.Over(), d.F/1e3, d.NO, d.NS, d.NP, d.Gap*1e3, d.CO, d.VH, d.VB)
			b := 1.0
			if no {
				b = 0
			}
			rows = append(rows, []float64{rl, b, best.Volts(), best.Amps(), best.Watts(), best.PH(), best.PL(), best.Over()})
		}
	}
	return save(dir, "frontier", []string{"RL", "hv", "V", "I", "P", "PH", "PL", "over"}, rows)
}
