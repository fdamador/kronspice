// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// flat_bifilar_exh follows the electromagnetic energy of a 10 m flat
// (pancake) Tesla bifilar coil of 10 AWG wire between its centre and its
// rim: under AC against frequency, then under high-voltage one-sign
// pulses, through the E×H field round the coil. A last part asks how much
// of the coil's weight that field can carry.
package main

import (
	"flag"
	"fmt"
	"log"
	"math"
	"math/cmplx"
	"os"
	"path/filepath"
	"strings"
	"sync"

	"github.com/fdamador/kronspice/em"
)

const (
	pitch = 0.05  // chosen for high voltage, see the pitch table [m]
	fMax  = 300e3 // the longest turn is λ/32 here, the coil λ/100 [Hz]
	amps  = 55.0  // declared continuous rating of 10 AWG in free air [A rms]
)

func main() {
	log.SetFlags(0)
	part := flag.String("part", "", "run one part alone: wave, awg, lift, pair, acdc, cluster, thick, steer or flight (default: the whole study)")
	data := flag.String("data", "", "write the CSV tables and field maps for viz/plot.py to this directory")
	frames := flag.String("frames", "", "write the animation frames to this directory")
	flag.Parse()
	if err := run(*part, *data, *frames); err != nil {
		log.Fatal(err)
	}
}

func run(part, data, frames string) error {
	if part != "" {
		b := NewBench(Config{Bifilar: true, Pitch: pitch})
		switch part {
		case "wave":
			return standingPart(b, data)
		case "awg":
			return awgPart(b, data)
		case "lift":
			return liftPart(data)
		case "pair":
			return pairPart(data)
		case "acdc":
			return acdcPart(data)
		case "cluster":
			return clusterPart(data)
		case "thick":
			return thickPart(data)
		case "steer":
			return steerPart(data)
		case "flight":
			return flightPart(data)
		}
		return fmt.Errorf("unknown part %q", part)
	}
	names := []Config{{Bifilar: true, Pitch: pitch}, {Bifilar: true, Outer: true, Pitch: pitch},
		{Pitch: pitch}, {Outer: true, Pitch: pitch}}
	bench := make([]*Bench, len(names))
	for i, c := range names {
		bench[i] = NewBench(c)
	}
	b := bench[0]
	c := b.C
	fmt.Println("THE COIL")
	fmt.Printf("  %d turns (bifilar: 2 strands of %d), radius %.2f to %.2f m, pitch %.0f mm, %.0f m of 10 AWG, %.1f kg of copper (%.0f N)\n",
		c.N(), c.N()/2, c.R[0], OuterR, 1e3*pitch, c.WireLength(), c.Mass(), c.Mass()*Gravity)
	fmt.Printf("  %.1f m above a ground plane; L = %.2f mH; wire %.2f Ω at DC, %.2f Ω at 20 kHz\n",
		c.H, 1e3*c.Inductance(), OhmsPerMetre(0)*c.WireLength(), OhmsPerMetre(20e3)*c.WireLength())
	fmt.Printf("  corona inception at a wire surface field of %.2f MV/m (Peek, surface factor 0.9)\n\n", CoronaField(WireRadius)/1e6)

	if err := pitchTable(); err != nil {
		return err
	}
	f1, err := acPart(bench, data)
	if err != nil {
		return err
	}
	if err := cyclePart(b, f1, data, frames); err != nil {
		return err
	}
	best, flowMax, err := outwardPart(b, data)
	if err != nil {
		return err
	}
	if err := pulsePart(bench, f1, data, frames); err != nil {
		return err
	}
	if err := gravityPart(b, f1, best, flowMax, data); err != nil {
		return err
	}
	fmt.Println()
	if err := standingPart(b, data); err != nil {
		return err
	}
	if err := awgPart(b, data); err != nil {
		return err
	}
	if err := liftPart(data); err != nil {
		return err
	}
	if err := pairPart(data); err != nil {
		return err
	}
	if err := acdcPart(data); err != nil {
		return err
	}
	if err := clusterPart(data); err != nil {
		return err
	}
	if err := thickPart(data); err != nil {
		return err
	}
	if err := steerPart(data); err != nil {
		return err
	}
	return flightPart(data)
}

// pitchTable shows what the spacing buys in voltage.
func pitchTable() error {
	fmt.Println("HOW FAR APART THE TURNS MUST BE (bifilar, driven at the centre)")
	fmt.Println("  pitch  turns   wire     L        f1      gain   far end at corona onset, at f1   between strands")
	ps := []float64{0.0125, 0.025, 0.05, 0.1, 0.2}
	for _, p := range ps {
		c := NewCoil(Config{Bifilar: true, Pitch: p})
		lo := 20e3 * math.Pow(p/0.05, 1.5) / 2
		f, err := c.Peak(lo, lo*8, 40)
		if err != nil || f == 0 {
			return fmt.Errorf("pitch %g: no resonance (%v)", p, err)
		}
		s, err := c.AC(f)
		if err != nil {
			return err
		}
		v, _ := c.SourceLimit(s)
		d := 0.0
		for i := 1; i < c.N(); i++ {
			a := s.V[i] - s.V[i-1]
			d = math.Max(d, math.Hypot(real(a), imag(a)))
		}
		fmt.Printf("  %5.1f mm %4d %6.0f m %6.2f mH %6.2f kHz %6.1f   %6.0f kV peak (source %.2f kV)      %5.1f kV\n",
			1e3*p, c.N(), c.WireLength(), 1e3*c.Inductance(), f/1e3, c.Gain(s), v*c.Gain(s)/1e3, v/1e3, v*d/1e3)
	}
	fmt.Println()
	return nil
}

func acPart(bench []*Bench, data string) (float64, error) {
	fmt.Println("STEP 1: AC, 1 kHz to 300 kHz")
	var f1 float64
	for k, b := range bench {
		pts, err := b.Sweep(1e3, fMax, 80)
		if err != nil {
			return 0, err
		}
		fr, err := b.C.Peak(5e3, 200e3, 60)
		if err != nil {
			return 0, err
		}
		if k == 0 {
			f1 = fr
		}
		at, _, err := b.At(fr)
		if err != nil {
			return 0, err
		}
		worst, rad := 0.0, 0.0
		tw, err := b.C.Spice1(fr)
		if err != nil {
			return 0, err
		}
		own, err := b.C.AC(fr)
		if err != nil {
			return 0, err
		}
		twin := 0.0
		for i := range own.I {
			twin = math.Max(twin, cmplx.Abs(own.I[i]-tw.I[i])/cmplx.Abs(own.I[0]))
		}
		for _, p := range pts {
			worst = math.Max(worst, math.Abs(p.Mismatch))
			rad = math.Max(rad, p.Rad/p.PIn)
		}
		fmt.Printf("  %s: first resonance %.2f kHz, gain %.1f; power books close to %.0e; kronspice twin at f1 %.0e\n", b.C.Name(), fr/1e3, at.Gain, worst, twin)
		fmt.Printf("    half the magnetic energy lies within %.2f m at 1 kHz, %.2f m at f1; electric %.2f and %.2f m; all %.2f and %.2f m\n",
			pts[0].RMag, at.RMag, pts[0].REl, at.REl, pts[0].RTot, at.RTot)
		fs, ds := Crossings(pts, func(p Point) float64 { return p.OutMag })
		var s []string
		for i := range fs {
			s = append(s, fmt.Sprintf("%.1f kHz %s", fs[i]/1e3, map[int]string{1: "outward", -1: "inward"}[ds[i]]))
		}
		if len(s) == 0 {
			s = []string{"never"}
		}
		fmt.Printf("    the magnetic half crosses the middle radius (%.2f m): %s\n", b.S.R[b.S.Mid], strings.Join(s, ", "))
		mx := pts[0]
		for _, p := range pts {
			if p.F < 200e3 && p.RMag > mx.RMag {
				mx = p
			}
		}
		fmt.Printf("    farthest out below 200 kHz: %.2f m at %.1f kHz\n", mx.RMag, mx.F/1e3)
		low := 1.0
		for _, p := range pts {
			low = math.Min(low, p.OutTot)
		}
		fmt.Printf("    share of all energy beyond the middle radius never falls below %.2f\n", low)
		fmt.Printf("    radiation, not in the model, would take at most %.1e of the input\n", rad)
		if err := writeSweep(data, b.C.Name(), pts); err != nil {
			return 0, err
		}
	}
	fmt.Println("  bifilar, driven at the centre, at other heights above the ground plane:")
	for _, h := range []float64{1, 3, 10} {
		b := NewBench(Config{Bifilar: true, Pitch: pitch, H: h})
		pts, err := b.Sweep(5e3, 60e3, 60)
		if err != nil {
			return 0, err
		}
		fr, err := b.C.Peak(5e3, 60e3, 60)
		if err != nil {
			return 0, err
		}
		x, _ := Crossings(pts, func(p Point) float64 { return p.OutMag })
		fmt.Printf("    %4.0f m: first resonance %.2f kHz, magnetic half crosses the middle at", h, fr/1e3)
		for _, v := range x {
			fmt.Printf(" %.1f kHz", v/1e3)
		}
		fmt.Println()
	}
	// The same current in every turn, for reference.
	b := bench[0]
	one, zero := make([]float64, b.C.N()), make([]float64, b.C.N())
	for i := range one {
		one[i] = 1
	}
	wm, _, tm, _ := b.S.Energy(one, zero)
	fmt.Printf("  reference: with the same current in every turn the magnetic half radius is %.2f m\n\n", b.S.Half(wm, tm))
	return f1, nil
}

func writeSweep(dir, name string, pts []Point) error {
	rows := make([][]float64, len(pts))
	for i, p := range pts {
		rows[i] = []float64{p.F, p.Gain, p.Zin, p.RMag, p.REl, p.RTot, p.OutMag, p.OutEl, p.OutTot, p.Elec, p.W, p.PIn, p.PMid, p.PMidMax, p.GOut, p.FMag, p.FEl, p.VLimit, p.VEnd, p.Rad}
	}
	return writeCSV(dir, "sweep_"+name, "f,gain,zin,rmag,rel,rtot,outmag,outel,outtot,elec,w,pin,pmid,pmidmax,gout,fmag,fel,vlimit,vend,rad", rows)
}

func writeCSV(dir, name, head string, rows [][]float64) error {
	if dir == "" {
		return nil
	}
	var s strings.Builder
	s.WriteString(head + "\n")
	for _, r := range rows {
		for i, v := range r {
			if i > 0 {
				s.WriteByte(',')
			}
			fmt.Fprintf(&s, "%.6g", v)
		}
		s.WriteByte('\n')
	}
	return os.WriteFile(filepath.Join(dir, name+".csv"), []byte(s.String()), 0o644)
}

// mapGrid is the grid of the pictures: 8 m out, 3 m down, 5 m up.
func mapGrid(step float64) (z []float64) {
	for x := -Height + step/2; x < 5; x += step {
		z = append(z, x)
	}
	return
}

func (p *Phasors) mapAt(c *Coil, th, step float64) *Map {
	J, dJ, Q, dQ, I := p.at(th)
	return c.Fields(J, dJ, Q, dQ, I, 0.01, int(math.Round(step/0.01)), int(math.Round(8/step)), mapGrid(step))
}

// cyclePart follows the energy through one half cycle at resonance.
func cyclePart(b *Bench, f1 float64, data, frames string) error {
	_, p, err := b.At(f1)
	if err != nil {
		return err
	}
	const n = 180
	rows := make([][]float64, n+1)
	parallel(n+1, func(k int) {
		th := math.Pi * float64(k) / n
		s := b.S.Instant(p, th)
		w, t := s.Total()
		rows[k] = []float64{th * 180 / math.Pi, b.S.Half(w, t), s.Tm, s.Te, flow(s, b.S.Mid), s.P.Ind[b.S.Mid], s.P.Chg[b.S.Mid], s.P.Wire[b.S.Mid], 1 - w[b.S.Mid]/t}
	})
	lo, hi, top := rows[0], rows[0], rows[0]
	for _, r := range rows {
		if r[1] < lo[1] {
			lo = r
		}
		if r[1] > hi[1] {
			hi = r
		}
		if r[4] > top[4] {
			top = r
		}
	}
	m := b.S.Mean(p)
	fmt.Printf("INSIDE ONE CYCLE at f1 = %.2f kHz (bifilar, centre drive, per 1 V of source)\n", f1/1e3)
	fmt.Printf("  half-energy radius swings from %.2f m (magnetic share %.2f) to %.2f m (magnetic share %.2f), twice per cycle\n",
		lo[1], lo[2]/(lo[2]+lo[3]), hi[1], hi[2]/(hi[2]+hi[3]))
	fmt.Printf("  E×H through the middle radius: mean %.3g W outward, peak %.3g W outward (%.0f times the mean);\n    at that peak: induction between turns %.3g, charge and net radial current %.3g, guided along the wires %.3g W\n\n",
		flow(m, b.S.Mid), top[4], top[4]/flow(m, b.S.Mid), top[5], top[6], top[7])
	if err := writeCSV(data, "cycle", "deg,rtot,wm,we,p,pind,pchg,pwire,out", rows); err != nil {
		return err
	}
	if data != "" {
		var ms []*Map
		for _, f := range []float64{5e3, f1, 50e3} {
			_, q, err := b.At(f)
			if err != nil {
				return err
			}
			bestTh, best := 0.0, math.Inf(-1)
			for k := 0; k < 90; k++ {
				th := math.Pi * float64(k) / 90
				if x := flow(b.S.Instant(q, th), b.S.Mid); x > best {
					best, bestTh = x, th
				}
			}
			ms = append(ms, q.mapAt(b.C, bestTh, 0.1))
		}
		if err := writeMaps(filepath.Join(data, "maps_ac.bin"), ms); err != nil {
			return err
		}
	}
	if frames != "" {
		var ms []*Map
		for k := 0; k < 36; k++ {
			ms = append(ms, p.mapAt(b.C, math.Pi*float64(k)/36, 0.1))
		}
		if err := writeMaps(filepath.Join(frames, "cycle.bin"), ms); err != nil {
			return err
		}
	}
	return nil
}

// outwardPart finds the frequency of the largest mean outward E×H flow,
// with the far end open and with a load at the rim.
func outwardPart(b *Bench, data string) (*Phasors, float64, error) {
	fmt.Println("THE FREQUENCY OF THE LARGEST OUTWARD E×H FLOW (bifilar, driven at the centre)")
	open, err := b.Sweep(5e3, fMax, 100)
	if err != nil {
		return nil, 0, err
	}
	var fs, y []float64
	for _, p := range open {
		fs, y = append(fs, p.F), append(y, p.PMid)
	}
	peaks := refine(fs, y, func(f float64) float64 { p, _, _ := b.At(f); return p.PMid })
	var list []string
	f, fy := 0.0, 0.0
	for _, p := range peaks {
		list = append(list, fmt.Sprintf("%.2f kHz %.0f %%", p[0]/1e3, 100*p[1]/Available))
		if p[1] > fy {
			f, fy = p[0], p[1]
		}
	}
	fmt.Printf("  far end open, every peak: %s\n", strings.Join(list, ", "))
	o, _, err := b.At(f)
	if err != nil {
		return nil, 0, err
	}
	fmt.Printf("  far end open: %.2f kHz; %.0f %% of what the source can give crosses the middle radius, heating the outer turns; %.1e of it leaves the rim\n",
		f/1e3, 100*o.PMid/Available, math.Abs(o.PRim)/Available)
	n := 178
	ms := make([]Match, n)
	var mu sync.Mutex
	var bad error
	parallel(n, func(i int) {
		m, err := MatchAt(b.C.Config, b.C, 5e3*math.Pow(10, float64(i)/100))
		if err != nil {
			mu.Lock()
			bad = err
			mu.Unlock()
		}
		ms[i] = m
	})
	if bad != nil {
		return nil, 0, bad
	}
	fs, y = nil, nil
	rows := make([][]float64, n)
	for i, m := range ms {
		rows[i] = []float64{m.F, m.R, m.PLoad / Available}
		fs, y = append(fs, m.F), append(y, m.PLoad)
	}
	fmt.Println("  with the best resistor at the rim, every peak:")
	fmt.Println("    frequency   resistor   in the load   through the middle   at corona onset: source     rim     outward   rings / wires*")
	var top *Phasors
	kw := 0.0
	for _, pk := range refine(fs, y, func(f float64) float64 { m, _ := MatchAt(b.C.Config, b.C, f); return m.PLoad }) {
		m, err := MatchAt(b.C.Config, b.C, pk[0])
		if err != nil {
			return nil, 0, err
		}
		cfg := b.C.Config
		cfg.Load = m.R
		l := NewBench(cfg)
		q, p, err := l.At(pk[0])
		if err != nil {
			return nil, 0, err
		}
		st, w := l.S.Mean(p), q.PMid*sq(q.VLimit)
		rings := st.P.Ind[l.S.Mid] + st.P.Chg[l.S.Mid]
		fmt.Printf("    %6.2f kHz  %6.4g Ω     %5.1f %%           %5.1f %%                       %5.1f kV  %5.1f kV   %5.0f kW   %+.2f / %+.2f\n",
			pk[0]/1e3, m.R, 100*p.PLoad/Available, 100*q.PMid/Available, q.VLimit/1e3, q.VEnd/1e3, w/1e3, rings/q.PMid, st.P.Wire[l.S.Mid]/q.PMid)
		if w > kw {
			kw, top = w, p
		}
	}
	fmt.Println("    * share of the flow in the ring-averaged field and guided along the wires")
	fmt.Printf("  most outward power at the voltage limit: %.0f kW at %.2f kHz\n\n", kw/1e3, top.F/1e3)
	return top, kw, writeCSV(data, "match", "f,r,share", rows)
}

// refine sharpens every local maximum of samples y(f) with g.
func refine(f, y []float64, g func(float64) float64) (out [][2]float64) {
	for i := 1; i+1 < len(f); i++ {
		if y[i] > y[i-1] && y[i] >= y[i+1] {
			x := golden(f[i-1], f[i+1], 28, g)
			out = append(out, [2]float64{x, g(x)})
		}
	}
	return
}

func pulsePart(bench []*Bench, f1 float64, data, frames string) error {
	fmt.Printf("STEP 2: ONE-SIGN PULSES of %.0f kV, driven at the centre, far end open\n", PulseVolts/1e3)
	fmt.Println("  coil      pulse            energy in / back / heat [J]   first out*   peak outward   far end   between turns   corona at")
	h := 1 / f1 / 2
	pulses := []Pulse{
		{Name: "short", Width: 2e-6, Edge: 0.5e-6, Stop: 60e-6, Samples: 6000, Frames: 600},
		{Name: "half", Width: h, Edge: 0.5e-6, Stop: 4 / f1, Samples: 8000, Frames: 800},
		{Name: "long", Width: 1e-3, Edge: 0.5e-6, Stop: 4 / f1, Samples: 8000, Frames: 800},
		{Name: "train", Width: h, Period: 1 / f1, Count: 12, Edge: 0.5e-6, Stop: 12 / f1, Samples: 12000, Frames: 1200},
	}
	for _, b := range []*Bench{bench[0], bench[2]} {
		for _, p := range pulses {
			tr := b.Run(p)
			first, peak := math.NaN(), 0.0
			rows := make([][]float64, len(tr.T))
			for k, s := range tr.St {
				x := flow(s, b.S.Mid)
				peak = math.Max(peak, x)
				all := s.Tm + s.Te
				out := 0.0
				if all > 0 {
					out = s.Outside(b.S.Mid)
				}
				if math.IsNaN(first) && out > 0.5 {
					first = tr.T[k]
				}
				rows[k] = []float64{tr.T[k], tr.Vs[k], tr.VEnd[k], tr.I0[k], tr.RMag[k], tr.REl[k], tr.RTot[k], s.Tm, s.Te, x, out}
			}
			kind := "ordinary"
			if b.C.Bifilar {
				kind = "bifilar"
			}
			w := tr.Wave
			fmt.Printf("  %-8s  %-5s %7.1f µs   %6.2f / %5.2f / %5.2f       %6.2f µs   %7.0f kW   %5.0f kV      %5.1f kV        %3.0f kV\n",
				kind, p.Name, 1e6*p.Width, w.EIn, w.EOut, w.EHeat, 1e6*first, peak/1e3, maxAbs(tr.VEnd)/1e3, tr.VTurn/1e3, PulseVolts*CoronaField(WireRadius)/tr.ESurf/1e3)
			if err := writeCSV(data, "pulse_"+kind+"_"+p.Name, "t,vs,vend,i0,rmag,rel,rtot,wm,we,p,out", rows); err != nil {
				return err
			}
			if frames != "" && kind == "bifilar" && p.Name == "short" {
				var ts []float64
				for f := 1; f <= 48; f++ {
					ts = append(ts, float64(f)*0.25e-6)
				}
				if err := waveFrames(b, tr, ts, filepath.Join(frames, "pulse.bin")); err != nil {
					return err
				}
			}
		}
	}
	fmt.Println("  * when half of all the stored energy first lies beyond the middle radius")
	fmt.Println()
	return nil
}

func maxAbs(x []float64) float64 {
	m := 0.0
	for _, v := range x {
		m = math.Max(m, math.Abs(v))
	}
	return m
}

// waveFrames maps a transient at the given times.
func waveFrames(b *Bench, tr *Trace, ts []float64, path string) error {
	c, w := b.C, tr.Wave
	h := tr.Stop / float64(tr.Samples)
	var ms []*Map
	for _, t := range ts {
		k := int(math.Round(t / h))
		snap := func(k int) (J, Q, I []float64) {
			I = make([]float64, len(w.I))
			ci := make([]complex128, len(w.I))
			for i := range I {
				I[i] = w.I[i][k]
				ci[i] = complex(I[i], 0)
			}
			J, _ = parts(c.turnCurrents(ci))
			Q = make([]float64, c.N())
			for i := range Q {
				for j := range Q {
					Q[i] += c.C[i][j] * w.V[j][k]
				}
			}
			return
		}
		J, Q, I := snap(k)
		ja, qa, _ := snap(k - 1)
		jb, qb, _ := snap(k + 1)
		dJ, dQ := make([]float64, len(J)), make([]float64, len(J))
		for i := range J {
			dJ[i], dQ[i] = (jb[i]-ja[i])/(2*h), (qb[i]-qa[i])/(2*h)
		}
		ms = append(ms, c.Fields(J, dJ, Q, dQ, I, 0.01, 10, 80, mapGrid(0.1)))
	}
	return writeMaps(path, ms)
}

// gravityPart compares the vertical force with the weight.
func gravityPart(b *Bench, f1 float64, best *Phasors, flowMax float64, data string) error {
	weight := b.C.Mass() * Gravity
	fmt.Printf("AGAINST GRAVITY: the wire alone weighs %.0f N\n", weight)
	fmt.Printf("  a beam of E×H leaving the coil downward pushes with P/c: %.3g W are needed\n", weight*em.SpeedOfLight)
	q, _, err := b.At(f1)
	if err != nil {
		return err
	}
	v2 := sq(q.VLimit)
	fmt.Printf("  at f1, driven to corona onset (source %.2f kV, far end %.0f kV): %.2f J stored, %.0f W mean outward, radiated at most %.2g W\n",
		q.VLimit/1e3, q.VEnd/1e3, q.W*v2, q.PMid*v2, q.Rad*v2)
	fmt.Printf("    outward field momentum ∫S_r dV/c² peaks at %.2g kg·m/s, the same all round the axis, so it sums to no force\n", q.GOut*v2)
	fmt.Printf("    any field momentum is at most W/c = %.2g kg·m/s; turning it over twice a cycle gives at most %.2g N, with a mean of zero\n",
		q.W*v2/em.SpeedOfLight, 4*math.Pi*f1*q.W*v2/em.SpeedOfLight)
	fmt.Printf("    ground plane 3 m below: currents push up %.3g N, charges pull down %.3g N\n", q.FMag*v2, -q.FEl*v2)
	jr := best
	fm, fe := NewImages(&Coil{Config: b.C.Config, R: b.C.R, Pos: b.C.Pos, M: b.C.M, P: b.C.P, C: b.C.C}).MeanForce(jr)
	vb, _ := b.C.SourceLimit(jr)
	fmt.Printf("  at the frequency of the largest outward flow (%.2f kHz, loaded, at corona onset): up %.3g N, down %.3g N; outward power/c = %.2g N\n\n",
		jr.F/1e3, fm*sq(vb), -fe*sq(vb), flowMax/em.SpeedOfLight)

	fmt.Println("  Levitation over a thick aluminium plate, far end returned to the source, current for lift = wire weight:")
	fmt.Println("    height   frequency   current rms   wire heat   plate heat   terminal voltage   of corona limit")
	var rows [][]float64
	for _, h := range []float64{3, 1, 0.5, 0.2, 0.1} {
		c := NewCoil(Config{Bifilar: true, Pitch: pitch, H: h, Load: 1e-3})
		im := NewImages(c)
		n := 41
		type lift struct{ f, i, wire, plate, v, share float64 }
		ls := make([]lift, n)
		var mu sync.Mutex
		var bad error
		parallel(n, func(k int) {
			f := 100 * math.Pow(10, float64(k)/16)
			p, err := c.AC(f)
			if err != nil {
				mu.Lock()
				bad = err
				mu.Unlock()
				return
			}
			m, e := im.MeanForce(p)
			if m+e <= 0 {
				ls[k] = lift{f: f, wire: math.Inf(1)}
				return
			}
			s := weight / (m + e) // scale of power
			i0 := math.Hypot(real(p.I[0]), imag(p.I[0]))
			top := 0.0 // largest current anywhere in the wire
			for _, x := range p.I {
				top = math.Max(top, cmplx.Abs(x))
			}
			vt := 1 - p.I[0]*complex(SourceOhms, 0)
			lim, _ := c.SourceLimit(p)
			ls[k] = lift{f, top / math.Sqrt2 * math.Sqrt(s), (p.Heat - 0.5*SourceOhms*i0*i0) * s, im.PlateLoss(p) * s,
				math.Hypot(real(vt), imag(vt)) * math.Sqrt(s), math.Sqrt(s) / lim}
		})
		if bad != nil {
			return bad
		}
		for _, l := range ls {
			if !math.IsInf(l.wire, 0) {
				rows = append(rows, []float64{h, l.f, l.i, l.wire, l.plate, l.v, l.share})
			}
		}
		for _, k := range []int{0, 16} {
			l := ls[k]
			fmt.Printf("    %4.1f m   %6.0f Hz   %7.0f A   %8.1f kW  %8.1f kW   %8.1f kV peak       %.2f\n", h, l.f, l.i, l.wire/1e3, l.plate/1e3, l.v/1e3, l.share)
		}
	}
	share, at, af := 0.0, 0.0, 0.0
	for _, r := range rows {
		if x := sq(amps / r[2]); x > share {
			share, at, af = x, r[0], r[1]
		}
	}
	fmt.Printf("  at the %.0f A rms this wire carries continuously the lift is at most %.1f %% of the wire's weight (%.1f m above the plate, %.0f Hz)\n", amps, 100*share, at, af)
	return writeCSV(data, "lift", "h,f,i,wire,plate,v,share", rows)
}
