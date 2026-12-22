// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"encoding/json"
	"fmt"
	"math"
	"os"
	"time"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/evo"
)

// Space holds every component of Smith's drawing, the rod and the load.
var Space = evo.Space{
	{Name: "VCC_V", Min: 3, Max: 100},
	{Name: "R4", Min: 1, Max: 1e6, Series: "E24"},
	{Name: "R6", Min: 1, Max: 1e5, Series: "E24"},
	{Name: "C5", Min: 0.1e-6, Max: 100e-6, Series: "E12"},
	{Name: "C10", Min: 0.1e-6, Max: 100e-6, Series: "E12"},
	{Name: "RL", Min: 1, Max: 1e4, Series: "E24"},
	{Name: "N2", Min: 10, Max: 3000, Integer: true},
	{Name: "N9", Min: 10, Max: 3000, Integer: true},
	{Name: "wire2_m", Min: 0.1e-3, Max: 3e-3},
	{Name: "wire9_m", Min: 0.1e-3, Max: 3e-3},
	{Name: "rod_len_m", Min: 0.04, Max: 0.15},
	{Name: "rod_diam_m", Min: 0.005, Max: 0.025},
	{Name: "lamination_m", Min: 0.3e-3, Max: 0.025},
	{Name: "coil9_sense", Min: 1, Max: 2, Integer: true}, // 1 aiding, 2 opposing
	{Name: "transistor", Min: 1, Max: 3, Integer: true},  // Transistors[gene−1]
	// Earth electric link: an elevated collector (height, area) and the node
	// it feeds (1 base, 2 collector, 3 coil 9 return, 4 output).
	{Name: "collector_height_m", Min: 1, Max: 30},
	{Name: "collector_area_m2", Min: 0.1, Max: 10},
	{Name: "collector_node", Min: 1, Max: 4, Integer: true},
}

// SpaceB adds the emitter return RE from coil 9 to ground (variant B).
var SpaceB = append(append(evo.Space(nil), Space...), evo.Gene{Name: "RE", Min: 1, Max: 1e5, Series: "E24"})

// SpaceM adds the NdFeB end magnets (thickness of each disc) to variant B.
var SpaceM = append(append(evo.Space(nil), SpaceB...), evo.Gene{Name: "magnet_t_m", Min: 0.5e-3, Max: 20e-3})

// DesignFrom decodes gene values for material m.
func DesignFrom(x []float64, m Material) Design {
	s9 := 1.0
	if math.Round(x[13]) == 2 {
		s9 = -1
	}
	q := Transistors[int(math.Round(x[14]))-1]
	d := Design{VCC: x[0], R4: x[1], R6: x[2], C5: x[3], C10: x[4], RL: x[5], N2: math.Round(x[6]), N9: math.Round(x[7]),
		D2: x[8], D9: x[9], Len: x[10], Diam: x[11], Lam: x[12], S9: s9, Q: q, Mat: m}
	d.EH, d.EA, d.ENode = x[15], x[16], int(math.Round(x[17]))
	if len(x) > 18 {
		d.RE = x[18]
	}
	if len(x) > 19 {
		d.TMag = x[19]
	}
	return d
}

// Limits for the constraints.
const (
	MaxBuild   = 20e-3  // winding build [m]
	MaxPin     = 1000.0 // input power [W]; raised from 100 W so every rod can be driven into saturation
	MaxReverse = 1.5    // reverse voltage an electrolytic tolerates [V]
	SatWeight  = 10.0   // weight of the saturation error (a constraint)
	POutRef    = 10.0   // [W] scale of the output-power term
	MinSwing   = 0.2    // least M swing of the oscillation for driven saturation [Ms]
)

// Scores are the three nonlinear-regime errors (0 = met) and the
// constraint violations (0 = feasible) of a run.
type Scores struct {
	Osc, Sat, Mech float64
	Out            float64 // output-power term POutRef/(POutRef + P_out): 1 at no output, → 0 as P_out grows
	Viol           map[string]float64
}

// Score: oscillation = AC on the collector of at least 10 % of VCC, steady
// over the window (the circuit has no AC source, so any is
// self-oscillation); saturation = peak |M| ≥ 0.9 Ms; mechanical
// resonance = rod strain amplitude ≥ 0.1·|λm| and ≥ Q/2 times the
// magnetostrictive strain amplitude driving it (a resonant rod amplifies by
// ≈ Q).
func Score(r *Result) Scores {
	d := r.D
	var s Scores
	// A passive ring of coil 2 with item 10 can also show AC on the
	// collector, so the transistor must conduct in the window too.
	s.Osc = math.Max(0, 1-r.VcAC/(0.1*d.VCC)) + math.Max(0, 1-r.IcRMS/1e-3)
	if !r.Steady {
		s.Osc += 0.5
	}
	// Saturation must be driven: the peak reaches 0.9 Ms and the
	// oscillation itself swings M by at least MinSwing·Ms (a rod held
	// saturated by DC alone, or by a static bias, does not count).
	s.Sat = (math.Max(0, 0.9-r.MpkOverMs)/0.9 + math.Max(0, MinSwing-r.MSwing)/MinSwing) / 2
	// Lexicographic: saturation counts only once the circuit oscillates,
	// so a rod held saturated by DC (no oscillation) earns nothing.
	if s.Osc > 0.05 {
		s.Sat = 1
	}
	s.Out = POutRef / (POutRef + math.Max(r.POut, 0))
	// Both parts: a strain of at least 10 % of |λm| (so a vanishing drive
	// cannot score by its ratio alone), amplified by at least Q/2.
	s.Mech = (math.Max(0, 1-r.EpsAC/(0.1*math.Abs(d.Mat.LambdaM))) + math.Max(0, 1-r.MechGain/(d.Mat.Q/2))) / 2
	v := map[string]float64{}
	v["Vce over VCEO"] = math.Max(0, r.VceMax/d.Q.VCEO-1)
	v["Ic over rating"] = math.Max(0, r.IcMax/d.Q.ICMax-1)
	v["transistor power over rating"] = math.Max(0, r.PQ/d.Q.PMax-1)
	v["C5 reversed"] = math.Max(0, -r.VC5Min-MaxReverse)
	v["C10 reversed"] = math.Max(0, -r.VC10Min-MaxReverse)
	v["winding build"] = math.Max(0, math.Max(r.P.Build2, r.P.Build9)/MaxBuild-1)
	v["input power"] = math.Max(0, r.PIn/MaxPin-1)
	v["ledger residual over 1e-3"] = math.Max(0, math.Abs(r.Whole.Residual())/math.Max(r.Whole.Source, 1e-12)/1e-3-1)
	s.Viol = v
	return s
}

func problem(m Material, space evo.Space, mod func(*Design), o Options) evo.Problem {
	dec := func(x []float64) Design {
		d := DesignFrom(x, m)
		if mod != nil {
			mod(&d)
		}
		return d
	}
	run := func(e *evo.Eval) (Scores, error) {
		v, err := e.Memo("run", func() (any, error) {
			oo := o
			oo.Ctx = e.Ctx
			oo.Keep = 10
			r, err := Run(dec(e.Values), oo)
			if err != nil {
				return nil, err
			}
			return Score(r), nil
		})
		if err != nil {
			return Scores{}, err
		}
		return v.(Scores), nil
	}
	obj := func(name string, f func(Scores) float64) evo.Objective {
		return evo.Objective{Name: name, Weight: 1, Eval: func(e *evo.Eval) (float64, error) {
			s, err := run(e)
			if err != nil {
				return 0, err
			}
			return f(s), nil
		}}
	}
	// Driven saturation is required (user decision, 2026-12-01), and so is
	// self-oscillation (otherwise the search saturates the rod with DC):
	// both carry the constraint weight, ahead of rod resonance and output.
	sat := func(o evo.Objective) evo.Objective { o.Constraint, o.Weight = true, SatWeight; return o }
	var objs []evo.Objective
	objs = append(objs,
		sat(obj("self-oscillation (collector AC ≥ 0.1·VCC, steady)", func(s Scores) float64 { return s.Osc })),
		sat(obj("driven saturation (peak |M| ≥ 0.9·Ms, swing ≥ 0.2·Ms, while oscillating)", func(s Scores) float64 { return s.Sat })),
		obj("rod resonance (strain ≥ Q/2 × magnetostrictive strain)", func(s Scores) float64 { return s.Mech }),
		obj("output power (POutRef/(POutRef + P_out))", func(s Scores) float64 { return s.Out }))
	for _, name := range []string{"Vce over VCEO", "Ic over rating", "transistor power over rating", "C5 reversed",
		"C10 reversed", "winding build", "input power", "ledger residual over 1e-3"} {
		n := name
		c := obj(n, func(s Scores) float64 { return s.Viol[n] })
		c.Constraint = true // under the weighted sum the term is added with weight 10
		c.Weight = 10
		objs = append(objs, c)
	}
	return evo.Problem{
		Space: space,
		Build: func(x []float64) (*circuit.Circuit, error) {
			return dec(x).Circuit(".tran 1u 1m uic")
		},
		Objectives: objs,
	}
}

// Evolve runs the weighted-sum GA (fitness = Osc + 10·Sat + Mech + Out, with the
// constraints dominating) and returns the best design and the history.
// mod sets the variant's fixed choices (topology, two-half rod, magnet sense).
func Evolve(m Material, space evo.Space, mod func(*Design), seeds [][]float64, pop, gens int, seed uint64, ckpt string, log func(string)) (Design, []evo.GenStats, error) {
	opt := evo.Options{Population: pop, Generations: gens, Seed: seed, Sigma: 0.2, Timeout: 300 * time.Second}
	for _, x := range seeds {
		opt.Initial = append(opt.Initial, space.GenomeOf(x))
	}
	// A checkpoint after every generation, so a run cut short (container
	// restart, time limit) resumes where it stopped, bit-identically.
	var resume *evo.State
	if ckpt != "" {
		if b, err := os.ReadFile(ckpt); err == nil {
			var st evo.State
			if json.Unmarshal(b, &st) == nil {
				resume = &st
			}
		}
	}
	st, err := evo.Run(context.Background(), problem(m, space, mod, Options{Earth: true, EarthE: true, Stop: StopGA}), opt, resume, func(st *evo.State) error {
		if log != nil {
			h := st.History[len(st.History)-1]
			log(fmt.Sprintf("    generation %3d: best %.4f, mean %.4f, failed %d, timed out %d", h.Generation, h.Best, h.Mean, h.Failed, h.TimedOut))
		}
		if ckpt != "" {
			return writeAtomic(ckpt, st)
		}
		return nil
	})
	if err != nil {
		return Design{}, nil, err
	}
	d := DesignFrom(st.Best.Values, m)
	if mod != nil {
		mod(&d)
	}
	return d, st.History, nil
}

// StopGA is the simulated time of each candidate; the last third is the
// steady-state window.
const StopGA = 40e-3

// writeAtomic writes v as JSON to path through a temporary file, so a
// crash never leaves a torn checkpoint.
func writeAtomic(path string, v any) error {
	b, err := json.Marshal(v)
	if err != nil {
		return err
	}
	tmp := path + ".tmp"
	if err := os.WriteFile(tmp, b, 0o644); err != nil {
		return err
	}
	return os.Rename(tmp, path)
}
