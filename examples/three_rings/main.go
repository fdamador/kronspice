// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command three_rings puts examples/ring_towers, double_hull and pais_cavity
// side by side: one closed ring line at three scales, driven the same way.
// It solves all three with one ladder (kronspice AC), feeds them with 4, 6
// and 8 launchers spaced evenly round the ring, and shows what carries over
// from one example to the next and what does not.
//
// The ring: N sections of series L and R with shunt C, the last closing on
// the first, at mode n (n wavelengths round the ring). M equal launchers at
// angles 360°·k/M drive one wave together when launcher k lags by
// k·n·360°/M: launcher k then fires as the wave arrives. When n is a multiple
// of M that lag is a whole number of turns, so all M fire in phase and send
// the wave both ways: a standing wave. When 2n is a multiple of M (but n is
// not) neighbours alternate in sign, again a standing wave. Otherwise the
// same lag launches one travelling wave.
//
// Fed with P watts at quality Q, the travelling amplitude is √(Z0·P·Q/(π·n))
// (double_hull) and the standing peak √2 of it, at any scale.
//
//	go run ./examples/three_rings
package main

import (
	"encoding/json"
	"flag"
	"fmt"
	"io"
	"log"
	"math"
	"math/cmplx"
	"os"
	"runtime"
	"sync"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
	"github.com/fdamador/kronspice/material"
)

const (
	mu0  = 1.25663706212e-6
	eps0 = 8.8541878128e-12
)

// Ring is one closed ring line at its driven mode.
type Ring struct {
	Name    string
	Mode    int     // wavelengths round the ring
	N       int     // sections
	L, C    float64 // per section [H, F]
	Rs      float64 // series resistance per section [Ω]
	P       float64 // drive power [W]
	Radius  float64 // [m]; 0 for the normalized ring
	Gap     float64 // [m]; 0 for the normalized ring
	Example string
}

// Freq is the mode's resonance on the N-section ladder.
func (r Ring) Freq() float64 {
	return 2 / math.Sqrt(r.L*r.C) * math.Sin(math.Pi*float64(r.Mode)/float64(r.N)) / (2 * math.Pi)
}

// Z0 is the line's natural impedance.
func (r Ring) Z0() float64 { return math.Sqrt(r.L / r.C) }

// LossPerLap is the amplitude loss of a wave in one turn [Np].
func (r Ring) LossPerLap() float64 { return r.Rs * float64(r.N) / (2 * r.Z0()) }

// Travelling is the amplitude √(Z0·P·Q/(π·n)).
func (r Ring) Travelling(q float64) float64 {
	return math.Sqrt(r.Z0() * r.P * q / (math.Pi * float64(r.Mode)))
}

// hull is a ring of two copper walls (parallel-plate TEM line, Paul §4.2):
// mean radius a, wall height h, gap d, wall resistivity rho.
func hull(name, ex string, a, h, d, rho float64, mode, n int, p float64) Ring {
	dl := 2 * math.Pi * a / float64(n)
	r := Ring{Name: name, Example: ex, Mode: mode, N: n, L: mu0 * d / h * dl, C: eps0 * h / d * dl, P: p, Radius: a, Gap: d}
	r.Rs = 2 * math.Sqrt(math.Pi*r.Freq()*mu0*rho) / h * dl
	return r
}

// Rings returns the three examples with their own declared values. The Pais
// cavity has 768 sections (640 there), so that 6 launchers fit as well.
func Rings() []Ring {
	tow := Ring{Name: "Ring towers", Example: "ring_towers", Mode: 4, N: 96, L: 1e-6, C: 1e-9, P: 0.03136}
	tow.Rs = 0.2 * 2 * tow.Z0() / float64(tow.N) // 0.20 Np per lap, as declared there
	return []Ring{
		tow,
		hull("Double hull", "double_hull", 5.05, 10, 0.10, material.Copper.Resistivity, 4, 96, 1000),
		hull("Pais cavity", "pais_cavity", 2, 0.5, 0.05, 1.724e-8, 16, 768, 1e6),
	}
}

// Case is a ring driven by M launchers.
type Case struct {
	Ring      Ring
	M         int
	Lag       float64 // from one launcher to the next [deg, 0..360)
	Standing  bool
	F, Q      float64
	V         []complex128 // [V, peak]
	Max, Min  float64
	Pin, Loss float64 // [W]
	W         float64 // stored energy [J]
}

// Lag is the timing rule n·360°/M, folded to 0..360.
func Lag(mode, m int) float64 { return math.Mod(360*float64(mode)/float64(m), 360) }

// Drive solves a ring with M equal launchers timed by Lag, scaled to P.
func Drive(r Ring, m int) (*Case, error) {
	if r.N%m != 0 {
		return nil, fmt.Errorf("%d launchers do not fit %d sections", m, r.N)
	}
	c := &Case{Ring: r, M: m, Lag: Lag(r.Mode, m), Standing: 2*r.Mode%m == 0, F: r.Freq()}
	node := func(k int) string { return fmt.Sprintf("n%d", (k+r.N)%r.N) }
	b := circuit.NewBuilder(r.Example)
	for k := 0; k < r.N; k++ {
		mid := fmt.Sprintf("m%d", k)
		b.Inductor(fmt.Sprintf("L%d", k), node(k), mid, r.L)
		b.Resistor(fmt.Sprintf("R%d", k), mid, node(k+1), r.Rs)
		b.Capacitor(fmt.Sprintf("C%d", k), node(k), "0", r.C)
	}
	for k := 0; k < m; k++ {
		b.Add(circuit.Element{Name: fmt.Sprintf("I%d", k), Kind: circuit.CurrentSource, HasDC: true,
			ACMag: 1, ACPhase: -math.Mod(c.Lag*float64(k), 360)}, "0", node(k*r.N/m))
	}
	b.Inductor("LDC", node(0), "0", 1e6) // DC path for the operating point; no load at the drive frequency
	ckt, err := b.Build()
	if err != nil {
		return nil, err
	}
	ac, err := analysis.AC(ckt, analysis.ACSpec{Variation: "lin", Points: 1, FStart: c.F, FStop: c.F}, analysis.Options{})
	if err != nil {
		return nil, err
	}
	c.V, c.Min = make([]complex128, r.N), math.Inf(1)
	for k := range c.V {
		v, _ := ac.NodeVoltage(node(k))
		i, _ := ac.ElementCurrent(fmt.Sprintf("L%d", k))
		c.V[k] = v[0]
		i2, v2 := real(i[0]*cmplx.Conj(i[0])), real(v[0]*cmplx.Conj(v[0]))
		c.Loss += r.Rs * i2 / 2
		c.W += r.L*i2/4 + r.C*v2/4
	}
	for k := 0; k < m; k++ {
		c.Pin += real(c.V[k*r.N/m]*cmplx.Rect(1, c.Lag*float64(k)*math.Pi/180)) / 2
	}
	s := math.Sqrt(r.P / c.Pin)
	for k := range c.V {
		c.V[k] *= complex(s, 0)
		a := cmplx.Abs(c.V[k])
		c.Max, c.Min = math.Max(c.Max, a), math.Min(c.Min, a)
	}
	c.Pin, c.Loss, c.W = c.Pin*s*s, c.Loss*s*s, c.W*s*s
	c.Q = 2 * math.Pi * c.F * c.W / c.Loss
	return c, nil
}

// Counts are the launcher numbers compared.
var Counts = []int{4, 6, 8}

// Bias is double_hull's vacuum check applied to a gap: the worst growth per
// impact while the wave builds up to v with no bias, the amplitude where it
// occurs, and the smallest bias tried that keeps growth at or below 1.
//
// The resonant bands widen as (f·d)², so the scan step does too, from 20 V
// at double_hull's 3.77 MHz·m.
func Bias(r Ring, v float64) (growth, at, bias float64) {
	fd := r.Freq() / 1e6 * r.Gap
	step := 20 * math.Pow(fd/3.77, 2)
	n := int(math.Ceil(v / step))
	worst := func(vdc float64) (g, at float64) {
		gs := make([]float64, n)
		var wg sync.WaitGroup
		next := make(chan int)
		for range runtime.NumCPU() {
			wg.Add(1)
			go func() {
				defer wg.Done()
				for i := range next {
					gs[i], _ = em.Multipactor(r.Gap, r.Freq(), v*float64(i+1)/float64(n), vdc, em.CopperAsReceived)
				}
			}()
		}
		for i := range gs {
			next <- i
		}
		close(next)
		wg.Wait()
		for i, x := range gs {
			if x > g {
				g, at = x, v*float64(i+1)/float64(n)
			}
		}
		return
	}
	growth, at = worst(0)
	for _, b := range BiasGrid {
		if g, _ := worst(b); g <= 1 {
			return growth, at, b
		}
	}
	return growth, at, -1
}

// BiasGrid holds the bias voltages tried [V].
var BiasGrid = []float64{0, 100, 200, 300, 500, 750, 1000, 1500, 2000, 3000, 5000, 7500, 10000, 15000, 20000, 30000}

func write(w io.Writer) error {
	rs := Rings()
	fmt.Fprintln(w, "One ring line at three scales")
	for _, r := range rs {
		fmt.Fprintf(w, "  %-12s mode %2d, %9.4g MHz, Z0 %5.4g Ω, loss per lap %.3g Np", r.Name, r.Mode, r.Freq()/1e6, r.Z0(), r.LossPerLap())
		if r.Radius > 0 {
			fmt.Fprintf(w, ", radius %.3g m, gap %.3g m", r.Radius, r.Gap)
		} else {
			fmt.Fprint(w, ", scaled to MHz (no size)")
		}
		fmt.Fprintln(w)
	}
	fmt.Fprintln(w, "\nTiming rule: launcher k lags by k·n·360°/M")
	for _, m := range Counts {
		fmt.Fprintf(w, "\n%d launchers, %d° apart\n", m, 360/m)
		for _, r := range rs {
			c, err := Drive(r, m)
			if err != nil {
				return err
			}
			kind, want := "travelling", r.Travelling(c.Q)
			if c.Standing {
				kind, want = "standing", want*math.Sqrt2
			}
			fmt.Fprintf(w, "  %-12s lag %3.0f°  %-10s  %9.4g to %9.4g V, formula peak %9.4g V;  Q %6.4g, stored %.3g J, ledger %.0e\n",
				r.Name, c.Lag, kind, c.Min, c.Max, want, c.Q, c.W, math.Abs(c.Pin-c.Loss)/c.Pin)
		}
	}
	fmt.Fprintln(w, "\ndouble_hull's vacuum check (as-received copper) carried to both hulls, 4 launchers")
	for _, r := range rs[1:] {
		c, err := Drive(r, 4)
		if err != nil {
			return err
		}
		g, at, b := Bias(r, c.Max)
		fmt.Fprintf(w, "  %-12s f·d %5.3g MHz·m: worst growth %.3g per impact at %.0f V on the way to %.4g V; ", r.Name, r.Freq()/1e6*r.Gap, g, at, c.Max)
		if b < 0 {
			fmt.Fprintln(w, "no bias up to 30 kV clears it")
		} else {
			fmt.Fprintf(w, "%.0f V of steady bias between the walls clears it\n", b)
		}
	}
	return nil
}

func writeJSON(w io.Writer) error {
	type jc struct {
		Name     string    `json:"name"`
		Example  string    `json:"example"`
		Mode     int       `json:"mode"`
		M        int       `json:"m"`
		F        float64   `json:"f_Hz"`
		P        float64   `json:"p_W"`
		Radius   float64   `json:"radius_m"`
		Gap      float64   `json:"gap_m"`
		Lag      float64   `json:"lag_deg"`
		Standing bool      `json:"standing"`
		Max      float64   `json:"vmax_V"`
		Min      float64   `json:"vmin_V"`
		Re       []float64 `json:"re_V"`
		Im       []float64 `json:"im_V"`
	}
	var out []jc
	for _, m := range Counts {
		for _, r := range Rings() {
			c, err := Drive(r, m)
			if err != nil {
				return err
			}
			j := jc{Name: r.Name, Example: r.Example, Mode: r.Mode, M: m, F: c.F, P: r.P, Radius: r.Radius, Gap: r.Gap, Lag: c.Lag, Standing: c.Standing, Max: c.Max, Min: c.Min}
			for _, v := range c.V {
				j.Re, j.Im = append(j.Re, real(v)), append(j.Im, imag(v))
			}
			out = append(out, j)
		}
	}
	return json.NewEncoder(w).Encode(out)
}

func main() {
	js := flag.Bool("json", false, "print the ring voltages as JSON for viz/three_rings.py")
	flag.Parse()
	f := write
	if *js {
		f = writeJSON
	}
	if err := f(os.Stdout); err != nil {
		log.Fatal(err)
	}
}
