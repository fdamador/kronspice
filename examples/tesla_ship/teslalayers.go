// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"encoding/json"
	"fmt"
	"io"
	"math"
	"math/cmplx"
	"slices"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

// The Tesla column on three quartz layers of different values, each cut into
// switched segments S-4…S-16 (user drawing, 2026-12-22), and its frequency
// spectrum (user question: do the plates tune the resonance?).
//
// The layers sit side by side between the coil's foot and the hull. A layer of
// fused quartz is a plain capacitor. One of AT-cut crystal tiles also vibrates:
// thickness-shear, Z = 1/(jωC0)·(1 − k²·tan(X)/X), X = πf/(2·fa), fa = v/(2t)
// (IEEE Std 176-1987), built here as its Butterworth–Van Dyke branches n = 1, 3, 5.
// Areas, thicknesses and the crystal's Q are declared.

const (
	quartzEps = 4.5   // relative permittivity
	atHalfV   = 1661. // AT-cut frequency constant v/2 [Hz·m]
	atK       = 0.088 // AT-cut thickness-shear coupling
	atQ       = 1e4   // declared
)

// Segment is one switched plate.
type Segment struct {
	Switch string
	Share  float64 // of its layer's area, from the drawing's widths
}

// QuartzLayer is one floor capacitor.
type QuartzLayer struct {
	Name  string
	Area  float64 // [m²]
	Thick float64 // [m]
	Seg   []Segment
}

// C is the clamped capacitance [F]; fringing left out.
func (q QuartzLayer) C() float64 { return quartzEps * pcEps0 * q.Area / q.Thick }

// Anti is the crystal's fundamental antiresonance [Hz].
func (q QuartzLayer) Anti() float64 { return atHalfV / q.Thick }

// motional returns the series branch of overtone n for clamped capacitance c0.
func (q QuartzLayer) motional(n int, c0 float64) (l, c, r float64) {
	nn := float64(n * n)
	c = c0 * 8 * atK * atK / (math.Pi * math.Pi * nn)
	w := 2 * math.Pi * float64(n) * q.Anti() * math.Sqrt(1-8*atK*atK/(math.Pi*math.Pi*nn))
	l = 1 / (w * w * c)
	return l, c, w * l / atQ
}

// LayeredColumn is the shielded column on the layers.
type LayeredColumn struct {
	SwapColumn
	Layers []QuartzLayer
	Drift  float64 // relative shift of the coil's own frequency, Z0 unchanged
}

// DefaultLayeredColumn takes the switch layout from the drawing.
func DefaultLayeredColumn() LayeredColumn {
	return LayeredColumn{SwapColumn: DefaultSwapColumn(), Layers: []QuartzLayer{
		{"top", 1, 0.010, []Segment{{"S-7", 1. / 7}, {"S-8", 1. / 7}, {"S-9", 1. / 7}, {"S-4", 1. / 7}, {"S-10", 1. / 7}, {"S-11", 1. / 7}, {"S-12", 1. / 7}}},
		{"middle", 2, 0.0243, []Segment{{"S-13", 0.25}, {"S-5", 0.5}, {"S-14", 0.25}}},
		{"bottom", 3, 0.050, []Segment{{"S-15", 0.15}, {"S-6", 0.7}, {"S-16", 0.15}}},
	}}
}

// LayerSetting is one position of the switches.
type LayerSetting struct {
	Key, Name string
	On        []string // closed switches; nil: all
	Crystal   bool     // AT-cut tiles instead of fused quartz
	TopLoad   float64  // [Ω]; 0: open top
}

func (s LayerSetting) closed(sw string) bool { return s.On == nil || slices.Contains(s.On, sw) }

// CFloor is the closed segments' capacitance [F].
func (t LayeredColumn) CFloor(s LayerSetting) (c float64) {
	for _, q := range t.Layers {
		for _, g := range q.Seg {
			if s.closed(g.Switch) {
				c += q.C() * g.Share
			}
		}
	}
	return c
}

// Tuned is the first open-top resonance [Hz] with c at the foot:
// Z0·cot(θ) + 1/(ωc) = 0, θ = (π/2)·f/f0.
func (t LayeredColumn) Tuned(c float64) float64 {
	_, _, z0, _ := t.Line()
	f0 := t.Freq() * (1 + t.Drift)
	lo, hi := f0, 2*f0*(1-1e-9)
	for range 100 {
		f := (lo + hi) / 2
		if z0/math.Tan(math.Pi/2*f/f0)+1/(2*math.Pi*f*c) > 0 {
			lo = f
		} else {
			hi = f
		}
	}
	return lo
}

// Spectrum is the response to 1 V induced by the primary at the foot.
type Spectrum struct {
	F      []float64
	Top    []float64   // voltage at the top [V/V]
	Foot   []float64   // current at the foot [A/V]
	Floor  []float64   // voltage across the layers [V/V]
	Layer  [][]float64 // current of each layer [A/V]
	Column []float64   // highest voltage on the column [V/V]
}

// Peak returns the index of the largest top voltage between lo and hi.
func (s *Spectrum) Peak(lo, hi float64) int {
	p := -1
	for i, f := range s.F {
		if f >= lo && f <= hi && (p < 0 || s.Top[i] > s.Top[p]) {
			p = i
		}
	}
	return p
}

// Sweep runs kronspice's AC analysis from lo to hi.
func (t LayeredColumn) Sweep(s LayerSetting, lo, hi float64, n int) (*Spectrum, error) {
	l1, c1, _, _ := t.Line()
	l2, c2, _, _ := t.above().Line()
	for _, p := range []*float64{&l1, &c1, &l2, &c2} {
		*p /= 1 + t.Drift
	}
	dz := t.Len / float64(t.N)
	nd := func(k int) string { return fmt.Sprintf("n%d", k) }
	b := circuit.NewBuilder("Tesla column on switched quartz layers")
	b.Add(circuit.Element{Name: "V1", Kind: circuit.VoltageSource, ACMag: 1}, nd(0), "pl")
	b.Resistor("RB", "pl", "0", 1e9)
	used := make([][]string, len(t.Layers))
	for i, q := range t.Layers {
		for _, g := range q.Seg {
			if !s.closed(g.Switch) {
				continue
			}
			c0 := q.C() * g.Share
			p := "p" + g.Switch
			rs := "R" + g.Switch // closed contact, also reads the current
			b.Resistor(rs, "pl", p, 1e-3)
			b.Capacitor("C"+g.Switch, p, "0", c0)
			used[i] = append(used[i], rs)
			for _, h := range []int{1, 3, 5} {
				if !s.Crystal {
					break
				}
				l, c, r := q.motional(h, c0)
				x := fmt.Sprintf("%sh%d", g.Switch, h)
				b.Inductor("LX"+x, p, "x"+x, l)
				b.Resistor("RX"+x, "x"+x, "y"+x, r)
				b.Capacitor("CX"+x, "y"+x, "0", c)
			}
		}
	}
	f0 := t.Freq()
	for k := 0; k < t.N; k++ {
		l, c := l1, c1
		if (float64(k)+0.5)*dz > t.Deck {
			l, c = l2, c2
		}
		m := fmt.Sprintf("m%d", k)
		b.Resistor(fmt.Sprintf("R%d", k), nd(k), m, 2*math.Pi*f0*l/t.Q*dz)
		b.Inductor(fmt.Sprintf("L%d", k), m, nd(k+1), l*dz)
		// each section's capacitance is split between its two ends
		b.Capacitor(fmt.Sprintf("CA%d", k), nd(k), "0", c*dz/2)
		b.Capacitor(fmt.Sprintf("CB%d", k), nd(k+1), "0", c*dz/2)
	}
	if s.TopLoad > 0 {
		b.Resistor("RL", nd(t.N), "0", s.TopLoad)
	}
	ck, err := b.Build()
	if err != nil {
		return nil, err
	}
	res, err := analysis.AC(ck, analysis.ACSpec{Variation: "lin", Points: n, FStart: lo, FStop: hi}, analysis.Options{})
	if err != nil {
		return nil, err
	}
	out := &Spectrum{F: res.Freq, Layer: make([][]float64, len(t.Layers))}
	mag := func(v []complex128, ok bool, what string) []float64 {
		if !ok && err == nil {
			err = fmt.Errorf("no result for %s", what)
		}
		a := make([]float64, len(res.Freq))
		for i := range v {
			a[i] = cmplx.Abs(v[i])
		}
		return a
	}
	node := func(name string) []float64 { v, ok := res.NodeVoltage(name); return mag(v, ok, name) }
	out.Top, out.Floor = node(nd(t.N)), node("pl")
	i0, ok := res.ElementCurrent("L0")
	out.Foot = mag(i0, ok, "L0")
	out.Column = make([]float64, len(res.Freq))
	for k := 0; k <= t.N; k++ {
		for i, v := range node(nd(k)) {
			out.Column[i] = math.Max(out.Column[i], v)
		}
	}
	for i, u := range used {
		sum := make([]complex128, len(res.Freq))
		for _, name := range u {
			c, ok := res.ElementCurrent(name)
			if !ok {
				return nil, fmt.Errorf("no current for %s", name)
			}
			for j := range c {
				sum[j] += c[j]
			}
		}
		out.Layer[i] = mag(sum, true, "")
	}
	return out, err
}

// combos returns every closed set of the switches with its capacitance.
func (t LayeredColumn) combos() (on [][]string, c []float64) {
	var sw []string
	var cs []float64
	for _, q := range t.Layers {
		for _, g := range q.Seg {
			sw = append(sw, g.Switch)
			cs = append(cs, q.C()*g.Share)
		}
	}
	for m := 1; m < 1<<len(sw); m++ {
		var o []string
		sum := 0.
		for i := range sw {
			if m>>i&1 == 1 {
				o = append(o, sw[i])
				sum += cs[i]
			}
		}
		on, c = append(on, o), append(c, sum)
	}
	return on, c
}

// RetunePoint compares fixed plates with reswitched ones after a drift of the
// coil's own frequency, the primary staying at one frequency.
type RetunePoint struct {
	Drift        float64
	Fixed, Tuned float64 // step-up, top volts per volt of the primary
	Follow       float64 // the same with the plates fixed and the primary following
	FollowF      float64 // its frequency then [Hz]
	On           []string
	C            float64 // reswitched capacitance [F]
	FloorV       float64 // on the layers at VPeak, reswitched [V]
}

// Retune holds the primary at f and, for each drift, closes the switch set
// whose resonance is nearest to f. The fixed set is the one for no drift.
func (t LayeredColumn) Retune(f float64, drift []float64) ([]RetunePoint, error) {
	on, c := t.combos()
	best := func(d float64) int {
		u := t
		u.Drift = d
		b, e := 0, math.Inf(1)
		seen := map[float64]bool{}
		for i := range c {
			key := math.Round(c[i] * 1e16)
			if seen[key] {
				continue
			}
			seen[key] = true
			if x := math.Abs(u.Tuned(c[i]) - f); x < e {
				b, e = i, x
			}
		}
		return b
	}
	fixed := best(0)
	var out []RetunePoint
	for _, d := range drift {
		u := t
		u.Drift = d
		b := best(d)
		a, err := u.Sweep(LayerSetting{On: on[fixed]}, f, f, 1)
		if err != nil {
			return nil, err
		}
		r, err := u.Sweep(LayerSetting{On: on[b]}, f, f, 1)
		if err != nil {
			return nil, err
		}
		g := u.Tuned(c[fixed])
		w, err := u.Sweep(LayerSetting{On: on[fixed]}, 0.995*g, 1.005*g, 101)
		if err != nil {
			return nil, err
		}
		p := w.Peak(0, 2*g)
		out = append(out, RetunePoint{d, a.Top[0], r.Top[0], w.Top[p], w.F[p], on[b], c[b], t.VPeak * r.Floor[0] / r.Column[0]})
	}
	return out, nil
}

const retuneF = 71e3 // primary's frequency for the retuning case [Hz], declared

func (t LayeredColumn) settings() []LayerSetting {
	_, _, z0, _ := t.Line()
	return []LayerSetting{
		{Key: "all", Name: "all three layers"},
		{Key: "bottom", Name: "bottom layer only", On: []string{"S-15", "S-6", "S-16"}},
		{Key: "s7", Name: "one top segment, S-7", On: []string{"S-7"}},
		{Key: "s15", Name: "one bottom segment, S-15", On: []string{"S-15"}},
		{Key: "crystal", Name: "all three layers, crystal quartz", Crystal: true},
		{Key: "matched", Name: "all three layers, matched load at the top", TopLoad: z0},
	}
}

func writeTeslaLayers(out io.Writer) error {
	t := DefaultLayeredColumn()
	fmt.Fprintf(out, "Tesla column on three switched quartz layers, side by side between the coil's foot and the hull\n")
	fmt.Fprintf(out, "  the coil by itself (foot straight on the hull): quarter wave at %.4g kHz, Q %.0f\n", t.Freq()/1e3, t.Q)
	for _, q := range t.Layers {
		fmt.Fprintf(out, "  %-6s layer: %.3g m², %.4g mm, %.4g nF; crystal quartz would vibrate at %.4g kHz\n", q.Name, q.Area, q.Thick*1e3, q.C()*1e9, q.Anti()/1e3)
		for _, g := range q.Seg {
			fmt.Fprintf(out, "      %-5s %.4g nF\n", g.Switch, q.C()*g.Share*1e9)
		}
	}
	fmt.Fprintf(out, "\nfirst resonance, open top; amperes and volts at %.3g MV on the column\n", t.VPeak/1e6)
	for _, s := range t.settings() {
		c := t.CFloor(s)
		sp, err := t.Sweep(s, 60e3, 90e3, 3001)
		if err != nil {
			return err
		}
		p := sp.Peak(60e3, 90e3)
		if s.TopLoad > 0 {
			lo, hi := math.Inf(1), 0.
			for _, v := range sp.Top {
				lo, hi = math.Min(lo, v), math.Max(hi, v)
			}
			fmt.Fprintf(out, "  %-42s %.4g nF: no resonance, top voltage %.3g to %.3g times the primary's from 60 to 90 kHz\n", s.Name, c*1e9, lo, hi)
			continue
		}
		k := t.VPeak / sp.Column[p]
		fmt.Fprintf(out, "  %-42s %.4g nF: %.2f kHz (%+.1f %%; formula %.2f), step-up %.0f, foot %.3g A, floor %.3g kV; layers", s.Name, c*1e9, sp.F[p]/1e3, (sp.F[p]/t.Freq()-1)*100, t.Tuned(c)/1e3, sp.Top[p], k*sp.Foot[p], k*sp.Floor[p]/1e3)
		for i, q := range t.Layers {
			fmt.Fprintf(out, " %s %.3g A", q.Name, k*sp.Layer[i][p])
		}
		thin := math.Inf(1)
		for i, q := range t.Layers {
			if sp.Layer[i][p] > 0 {
				thin = math.Min(thin, q.Thick)
			}
		}
		fmt.Fprintf(out, "; highest field in the quartz %.3g MV/m\n", k*sp.Floor[p]/thin/1e6)
	}
	fmt.Fprintf(out, "\nfloor capacitance needed for a given shift (formula)\n")
	for _, c := range []float64{10e-9, 3e-9, 1e-9, 0.5e-9, 0.3e-9, 0.1e-9} {
		fmt.Fprintf(out, "  %5.1f nF: %.2f kHz (%+.1f %%)\n", c*1e9, t.Tuned(c)/1e3, (t.Tuned(c)/t.Freq()-1)*100)
	}
	_, c := t.combos()
	var f []float64
	for _, x := range c {
		f = append(f, t.Tuned(x))
	}
	slices.Sort(f)
	n := 1
	for i := 1; i < len(f); i++ {
		if f[i]-f[i-1] > 0.5 {
			n++
		}
	}
	fmt.Fprintf(out, "\ntuning while running: the 13 switches give %d different frequencies from %.2f to %.2f kHz; the resonance is about %.2f kHz wide\n", n, f[0]/1e3, f[len(f)-1]/1e3, retuneF/t.Q/1e3)
	fmt.Fprintf(out, "primary held at %.4g kHz, the coil's own frequency drifting (step-up: nothing done / plates reswitched / primary's frequency following instead)\n", retuneF/1e3)
	r, err := t.Retune(retuneF, []float64{-0.08, -0.06, -0.04, -0.02, -0.01, 0, 0.01, 0.02, 0.03, 0.04})
	if err != nil {
		return err
	}
	for _, p := range r {
		fmt.Fprintf(out, "  %+.0f %%: %4.0f / %4.0f / %4.0f at %.2f kHz; reswitched to %.3g nF, %.3g kV on the layers %v\n", p.Drift*100, p.Fixed, p.Tuned, p.Follow, p.FollowF/1e3, p.C*1e9, p.FloorV/1e3, p.On)
	}
	return nil
}

// writeTeslaLayersJSON writes the spectra for viz/teslalayers_diagram.py.
func writeTeslaLayersJSON(out io.Writer) error {
	t := DefaultLayeredColumn()
	doc := map[string]any{"f0": t.Freq()}
	for _, s := range t.settings() {
		wide, err := t.Sweep(s, 20e3, 500e3, 4801)
		if err != nil {
			return err
		}
		zoom, err := t.Sweep(s, 64e3, 82e3, 3601)
		if err != nil {
			return err
		}
		doc[s.Key] = map[string]any{"name": s.Name, "wide": wide, "zoom": zoom, "c": t.CFloor(s)}
	}
	var d []float64
	for x := -0.08; x < 0.0401; x += 0.005 {
		d = append(d, x)
	}
	r, err := t.Retune(retuneF, d)
	if err != nil {
		return err
	}
	doc["retune"] = r
	return json.NewEncoder(out).Encode(doc)
}
