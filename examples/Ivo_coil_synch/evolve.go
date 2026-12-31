// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"errors"
	"math"
	"math/cmplx"
	"time"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/evo"
)

// Ratings (declared). A design past one is penalized in proportion.
const (
	LimIS   = 35.0   // series bifilar conductor, Ø3 mm copper in oil [A rms]
	LimIO   = 8.0    // output coil, Ø1.5 mm in oil [A rms]
	LimIsec = 1.0    // Tesla secondary, Ø0.5 mm [A rms]
	LimVTop = 50e3   // HV coil to ground [V peak]
	LimVOut = 10e3   // output coil top to the grounded side [V peak]
	LimPH   = 500.0  // HV drive [W]
	LimPL   = 1500.0 // both half-bridges [W]
)

// Over is the summed relative excess over the ratings; 0 = inside them all.
func (s *State) Over() float64 {
	x := func(v, lim float64) float64 { return math.Max(0, v/lim-1) }
	return x(s.coilAmps("A"), LimIS) + x(s.coilAmps("B"), LimIS) + x(s.coilAmps("O"), LimIO) +
		x(cmplx.Abs(s.cur("LSEC"))/rt2, LimIsec) + x(s.VTop(), LimVTop) + x(s.Volts()*rt2, LimVOut) +
		x(s.Field(), s.D.ERated()) + x(s.PH(), LimPH) + x(s.PL(), LimPL)
}

// MinFreq is the lowest drive frequency allowed anywhere: tuning, evolution
// and the frequency loop never go below it (user, 2026-12-30).
const MinFreq = 33e3 // [Hz]

var errTooLow = errors.New("drive frequency below 33 kHz")

// Search fixes what one evolution may use.
type Search struct {
	Name string
	RL   float64 // the load it must feed [Ω]
	Air  bool
	Cap  bool // may put a capacitor across the load
	NoHV bool // comparison: HV drive off
}

func (q Search) space() evo.Space {
	s := evo.Space{
		{Name: "NO", Min: 20, Max: 110, Integer: true},
		{Name: "NS/2", Min: 5, Max: 30, Integer: true},
		{Name: "NP", Min: 5, Max: 20, Integer: true},
		{Name: "gap", Min: 3e-3, Max: 60e-3},
		{Name: "VB", Min: 1, Max: 100}, // half-bridge fundamental; 100 V peak needs a 157 V bus
	}
	if q.NoHV { // no HV resonance to sit on, so the frequency is free
		s = append(s, evo.Gene{Name: "f", Min: 60e3, Max: 250e3})
	} else {
		s = append(s, evo.Gene{Name: "VH", Min: 0.1, Max: 200})
	}
	if q.Cap {
		s = append(s, evo.Gene{Name: "CO", Min: 1e-12, Max: 100e-9})
	}
	return s
}

func (q Search) decode(v []float64) Design {
	d := Design{NO: int(math.Round(v[0])), NS: 2 * int(math.Round(v[1])), NP: int(math.Round(v[2])),
		Gap: v[3], VB: v[4], RL: q.RL, Air: q.Air}
	if q.NoHV {
		d.F, d.Hold = v[5], true
	} else {
		d.VH = v[5]
	}
	if q.Cap {
		d.CO = v[6]
	}
	return d
}

// encode is decode's inverse, to start a search from known designs.
func (q Search) encode(d Design) evo.Genome {
	v := []float64{float64(d.NO), float64(d.NS / 2), float64(d.NP), d.Gap, d.VB, d.VH, d.CO}
	if q.NoHV {
		v[5] = d.F
	}
	g := evo.Genome{}
	for _, x := range v[:len(q.space())] {
		g.X = append(g.X, math.Log10(math.Max(x, 1e-12)))
		g.Sign = append(g.Sign, 1)
	}
	return g
}

// Operate tunes a design (frequency, series capacitors), brings the two
// drives into step at the load and returns its steady state.
func (d *Design) Operate() (*Stack, *Pair, *State, error) {
	st := NewStack(*d)
	if d.Hold {
		n, err := d.Net(st)
		if err != nil {
			return nil, nil, nil, err
		}
		if err := n.tuneCS(d); err != nil {
			return nil, nil, nil, err
		}
	} else if err := d.Tune(st); err != nil {
		return nil, nil, nil, err
	}
	p, err := d.units(st)
	if err != nil {
		return nil, nil, nil, err
	}
	if d.F < MinFreq {
		return nil, nil, nil, errTooLow
	}
	d.Phase = p.BestPhase()
	return st, p, p.At(*d), nil
}

// placeholder is the trivial circuit evo carries for candidates whose
// objective builds its own networks.
func placeholder() (*circuit.Circuit, error) {
	b := circuit.NewBuilder("placeholder")
	b.VoltageSource("V", "a", "0", 1)
	b.Resistor("R", "a", "0", 1)
	return b.Build()
}

// Evolve searches for the most load power inside the ratings.
func (q Search) Evolve(ctx context.Context, pop, gens int, seed uint64, start ...Design) (Design, *evo.State, error) {
	const ref = 100.0
	prob := evo.Problem{
		Space: q.space(),
		// The objective builds its own circuits (tuning needs many), so the
		// candidate's circuit here is a placeholder.
		Build: func([]float64) (*circuit.Circuit, error) { return placeholder() },
		Objectives: []evo.Objective{{Name: "load power inside the ratings", Weight: 1, Eval: func(e *evo.Eval) (float64, error) {
			d := q.decode(e.Values)
			_, _, s, err := d.Operate()
			if err != nil {
				return 0, err
			}
			return ref/(ref+s.Watts()) + 2*s.Over(), nil
		}}},
	}
	var init []evo.Genome
	for _, d := range start {
		init = append(init, q.encode(d))
	}
	r, err := evo.Run(ctx, prob, evo.Options{Initial: init, Population: pop, Generations: gens, Seed: seed, Elite: 2,
		Sigma: 0.15, Mutation: 0.25, Timeout: 2 * time.Minute}, nil, nil)
	if err != nil {
		return Design{}, nil, err
	}
	return q.decode(r.Best.Values), r, nil
}

// KVA is the reference design, evolved for a 1 kΩ load (Search{RL: 1000,
// Cap: true}, population 64, 28 generations, seed 3), with its gap, output
// capacitor and drive voltages rounded: about 1 kV and 1 A at the load.
func KVA() Design {
	return Design{NO: 98, NS: 22, NP: 6, Gap: 57e-3, RL: 1000, CO: 6.7e-9, VH: 31.5, VB: 32.5}
}

// Balanced is the design evolved the same way for 3 kΩ, where the HV drive
// gives the larger share.
func Balanced() Design {
	return Design{NO: 110, NS: 20, NP: 10, Gap: 58.8e-3, RL: 3000, CO: 4.52e-9, VH: 62.4, VB: 17.9}
}
