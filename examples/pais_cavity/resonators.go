// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"encoding/json"
	"fmt"
	"io"
	"math"
	"math/cmplx"
)

// The microwave resonators round the edge of the ship: 4, 6 and 8 emitters
// equally spaced on the annular cavity of main.go, for the pictures of
// viz/resonators.py. The hull drawn there is an illustration; what is
// simulated is the ring between the two walls.
//
// M equal in-phase emitters add up in mode n only if n is a multiple of M:
// each launches both ways round, and the sum over the ring is Σ e^{±i2πnk/M}.
// Mode 16 therefore takes 4 or 8 in phase (a standing wave), while 6 in phase
// cancel; feeding them −360°·n/M apart instead launches one travelling wave.

// ResonatorCase is one arrangement with its solution at the mode's resonance.
type ResonatorCase struct {
	M       int
	Step    float64 // timing from one emitter to the next [deg]
	G       Geometry
	Emit    []Emitter
	R       *Result
	Min     float64 // smallest gap amplitude on the ring [V]
	InPhase float64 // stored energy when the same currents are fed in phase, over that of R
}

// ResonatorRing solves M emitters sharing p watts.
func ResonatorRing(m int, p float64) (*ResonatorCase, error) {
	g := Default
	if g.N%m != 0 {
		g.N = 672 // 42 sections per wavelength: divisible by 6 and by the 16 sectors
	}
	if g.N%m != 0 {
		return nil, fmt.Errorf("%d emitters do not fit %d sections", m, g.N)
	}
	c := &ResonatorCase{M: m, G: g}
	if g.Mode%m != 0 {
		c.Step = -math.Mod(360*float64(g.Mode)/float64(m), 360)
	}
	flat := make([]Emitter, m)
	for k := 0; k < m; k++ {
		c.Emit = append(c.Emit, Emitter{Node: k * g.N / m, Amp: 1, Phase: math.Mod(c.Step*float64(k), 360)})
		flat[k] = Emitter{Node: k * g.N / m, Amp: 1}
	}
	var err error
	if c.R, err = Solve(g, g.Freq(), c.Emit, p); err != nil {
		return nil, err
	}
	fr, err := Solve(g, g.Freq(), flat, 0)
	if err != nil {
		return nil, err
	}
	c.InPhase = fr.W / (c.R.W / (c.R.Scale * c.R.Scale))
	c.Min = math.Inf(1)
	for _, v := range c.R.V {
		c.Min = math.Min(c.Min, cmplx.Abs(v))
	}
	return c, nil
}

const resonatorPower = 1e6 // total drive, as main.go's case A (declared)

func resonatorCases() ([]*ResonatorCase, error) {
	var cs []*ResonatorCase
	for _, m := range []int{4, 6, 8} {
		c, err := ResonatorRing(m, resonatorPower)
		if err != nil {
			return nil, err
		}
		cs = append(cs, c)
	}
	return cs, nil
}

func writeResonators(w io.Writer) error {
	cs, err := resonatorCases()
	if err != nil {
		return err
	}
	fmt.Fprintf(w, "Microwave resonators round the edge of the ship: 2 m ring, 5 cm gap, mode %d, %.0f MW in all\n\n", Default.Mode, resonatorPower/1e6)
	for _, c := range cs {
		kind := "in phase: a standing wave"
		if c.Step != 0 {
			kind = fmt.Sprintf("%.0f° from one to the next: a travelling wave", c.Step)
		}
		fmt.Fprintf(w, "%d resonators, %d° apart, %s\n", c.M, 360/c.M, kind)
		fmt.Fprintf(w, "  f %.3f MHz, Q %.4g, %.4g kW each, stored %.4g J, ledger residual %.1e\n",
			c.R.F/1e6, c.R.Q, resonatorPower/float64(c.M)/1e3, c.R.W, (c.R.Pin-c.R.Ploss)/c.R.Pin)
		fmt.Fprintf(w, "  gap voltage round the ring %.4g to %.4g kV, peak field %.3g MV/m\n", c.Min/1e3, c.R.Vmax/1e3, c.R.Emax/1e6)
		fmt.Fprintf(w, "  the same currents all in phase would store %.2g of this energy\n\n", c.InPhase)
	}
	fmt.Fprintln(w, "The number of resonators sets how the power is shared and which way the wave goes.")
	fmt.Fprintln(w, "The stored energy, Q·P/ω, is the same. A closed cavity exerts no net force on the ship.")
	return nil
}

func writeResonatorsJSON(w io.Writer) error {
	cs, err := resonatorCases()
	if err != nil {
		return err
	}
	type jc struct {
		M        int       `json:"m"`
		Step     float64   `json:"step_deg"`
		F        float64   `json:"f_Hz"`
		Vmax     float64   `json:"vmax_V"`
		Vmin     float64   `json:"vmin_V"`
		Emax     float64   `json:"emax_V_per_m"`
		W        float64   `json:"stored_J"`
		Angle    []float64 `json:"emitter_deg"`
		Phase    []float64 `json:"emitter_phase_deg"`
		Re       []float64 `json:"re_V"`
		Im       []float64 `json:"im_V"`
		Residual float64   `json:"ledger_residual"`
	}
	var out []jc
	for _, c := range cs {
		j := jc{M: c.M, Step: c.Step, F: c.R.F, Vmax: c.R.Vmax, Vmin: c.Min, Emax: c.R.Emax, W: c.R.W, Residual: (c.R.Pin - c.R.Ploss) / c.R.Pin}
		for _, e := range c.Emit {
			j.Angle = append(j.Angle, 360*float64(e.Node)/float64(c.G.N))
			j.Phase = append(j.Phase, e.Phase)
		}
		for _, v := range c.R.V {
			j.Re = append(j.Re, real(v))
			j.Im = append(j.Im, imag(v))
		}
		out = append(out, j)
	}
	return json.NewEncoder(w).Encode(out)
}
