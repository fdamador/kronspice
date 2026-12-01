// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package em

import (
	"encoding/csv"
	"errors"
	"fmt"
	"io"
	"math"
	"sort"
	"strconv"
	"strings"
)

// Virtual probes and bench-data comparison (CLAUDE.md §3g steps 5–6).
// Each probe reads a FieldSampler (em.FDTD, em.TLM, an analytic field) and
// returns what the real instrument would record:
//
//	B-dot loop   V = −N·A·dB_n/dt               (Faraday, loop small against the field scale)
//	D-dot sensor V = R·A·dD_n/dt = R·A·ε₀·dE_n/dt (displacement current into its load R)
//	E probe      V = E_n·L                      (short dipole of effective length L)
//	current      I = ∮B·dl/μ₀ round a circle     (Ampère, displacement current through it neglected)
//
// The time derivative is the backward difference of successive samples, so
// the first sample of a derivative probe is zero. A bandwidth fc > 0 passes
// the signal through a single-pole low-pass, |H| = 1/√(1 + (f/fc)²), as the
// probe and its cable do; it is applied in exact discrete form
// (y += (1 − e^{−2π fc Δt})(x − y)).

// ProbeKind selects what a probe measures.
type ProbeKind int

const (
	BDot ProbeKind = iota
	DDot
	EField
	CurrentLoop
)

// Probe is one virtual sensor.
type Probe struct {
	Name      string
	Kind      ProbeKind
	Pos       [3]float64 // centre [m]
	Normal    [3]float64 // sensing axis (loop or plate normal, dipole axis); normalized on use
	Area      float64    // loop or plate area [m²] (BDot, DDot)
	Turns     float64    // BDot turns (0 means 1)
	Load      float64    // DDot load resistance [Ω] (0 means 50)
	Length    float64    // EField effective length [m] (0 means 1: reads E in V/m)
	Radius    float64    // CurrentLoop radius [m]
	Segments  int        // CurrentLoop quadrature points (0 means 64)
	Bandwidth float64    // −3 dB frequency [Hz]; 0 is ideal
}

// ProbeData holds sampled channels on a common time base.
type ProbeData struct {
	Names []string
	T     []float64
	V     [][]float64 // V[channel][sample]
}

// Recorder samples a set of probes.
type Recorder struct {
	Probes []Probe
	Data   ProbeData
	prev   []float64 // previous raw reading per probe (derivative probes)
	filt   []float64 // filter state
}

// ErrProbe reports an invalid probe or data set.
var ErrProbe = errors.New("em: probe")

// NewRecorder checks the probes and prepares an empty record.
func NewRecorder(p []Probe) (*Recorder, error) {
	r := &Recorder{Probes: append([]Probe(nil), p...), prev: make([]float64, len(p)), filt: make([]float64, len(p))}
	for i := range r.Probes {
		q := &r.Probes[i]
		n := math.Sqrt(q.Normal[0]*q.Normal[0] + q.Normal[1]*q.Normal[1] + q.Normal[2]*q.Normal[2])
		if !(n > 0) {
			return nil, fmt.Errorf("%w %q: zero normal", ErrProbe, q.Name)
		}
		for a := 0; a < 3; a++ {
			q.Normal[a] /= n
		}
		switch q.Kind {
		case BDot, DDot:
			if !(q.Area > 0) {
				return nil, fmt.Errorf("%w %q: area %g", ErrProbe, q.Name, q.Area)
			}
		case CurrentLoop:
			if !(q.Radius > 0) {
				return nil, fmt.Errorf("%w %q: radius %g", ErrProbe, q.Name, q.Radius)
			}
		case EField:
		default:
			return nil, fmt.Errorf("%w %q: kind %d", ErrProbe, q.Name, q.Kind)
		}
		if q.Bandwidth < 0 {
			return nil, fmt.Errorf("%w %q: bandwidth %g", ErrProbe, q.Name, q.Bandwidth)
		}
		r.Data.Names = append(r.Data.Names, q.Name)
	}
	r.Data.V = make([][]float64, len(p))
	return r, nil
}

func dot3(a, b [3]float64) float64 { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2] }

// raw is the probe's undifferentiated quantity: B_n·N·A, ε₀E_n·A·R, E_n·L or I.
func (q *Probe) raw(s FieldSampler) float64 {
	switch q.Kind {
	case BDot:
		_, b := s.FieldAt(q.Pos[0], q.Pos[1], q.Pos[2])
		n := q.Turns
		if n == 0 {
			n = 1
		}
		return -n * q.Area * dot3(b, q.Normal)
	case DDot:
		e, _ := s.FieldAt(q.Pos[0], q.Pos[1], q.Pos[2])
		r := q.Load
		if r == 0 {
			r = 50
		}
		return r * q.Area * Eps0 * dot3(e, q.Normal)
	case EField:
		e, _ := s.FieldAt(q.Pos[0], q.Pos[1], q.Pos[2])
		l := q.Length
		if l == 0 {
			l = 1
		}
		return l * dot3(e, q.Normal)
	}
	// Current loop: two unit vectors u, w ⟂ normal.
	n := q.Normal
	u := [3]float64{1, 0, 0}
	if math.Abs(n[0]) > 0.9 {
		u = [3]float64{0, 1, 0}
	}
	d := dot3(u, n)
	for a := 0; a < 3; a++ {
		u[a] -= d * n[a]
	}
	un := math.Sqrt(dot3(u, u))
	for a := 0; a < 3; a++ {
		u[a] /= un
	}
	w := [3]float64{n[1]*u[2] - n[2]*u[1], n[2]*u[0] - n[0]*u[2], n[0]*u[1] - n[1]*u[0]}
	m := q.Segments
	if m == 0 {
		m = 64
	}
	sum := 0.0
	for k := 0; k < m; k++ {
		ph := 2 * math.Pi * float64(k) / float64(m)
		c, sn := math.Cos(ph), math.Sin(ph)
		var p, tng [3]float64
		for a := 0; a < 3; a++ {
			p[a] = q.Pos[a] + q.Radius*(c*u[a]+sn*w[a])
			tng[a] = -sn*u[a] + c*w[a]
		}
		_, b := s.FieldAt(p[0], p[1], p[2])
		sum += dot3(b, tng)
	}
	return sum * 2 * math.Pi * q.Radius / float64(m) / Mu0
}

// Sample reads every probe at the sampler's current time.
func (r *Recorder) Sample(s FieldSampler) {
	t := s.Time()
	n := len(r.Data.T)
	dt := 0.0
	if n > 0 {
		dt = t - r.Data.T[n-1]
	}
	r.Data.T = append(r.Data.T, t)
	for i := range r.Probes {
		q := &r.Probes[i]
		x := q.raw(s)
		v := x
		if q.Kind == BDot || q.Kind == DDot {
			v = 0
			if n > 0 && dt > 0 {
				v = (x - r.prev[i]) / dt
			}
			r.prev[i] = x
		}
		if q.Bandwidth > 0 {
			if n == 0 {
				r.filt[i] = v
			} else {
				r.filt[i] += (1 - math.Exp(-2*math.Pi*q.Bandwidth*dt)) * (v - r.filt[i])
			}
			v = r.filt[i]
		}
		r.Data.V[i] = append(r.Data.V[i], v)
	}
}

// WriteCSV writes the data as "t,name1,name2,…" rows.
func (d *ProbeData) WriteCSV(w io.Writer) error {
	cw := csv.NewWriter(w)
	if err := cw.Write(append([]string{"t"}, d.Names...)); err != nil {
		return err
	}
	row := make([]string, len(d.Names)+1)
	for n, t := range d.T {
		row[0] = strconv.FormatFloat(t, 'g', -1, 64)
		for c := range d.Names {
			row[c+1] = strconv.FormatFloat(d.V[c][n], 'g', -1, 64)
		}
		if err := cw.Write(row); err != nil {
			return err
		}
	}
	cw.Flush()
	return cw.Error()
}

// ReadProbeCSV reads bench data: a header row whose first column is time
// [s] and whose other columns are channel names, then numeric rows with
// strictly increasing time. Blank lines and lines starting with '#' are
// skipped.
func ReadProbeCSV(r io.Reader) (*ProbeData, error) {
	cr := csv.NewReader(r)
	cr.Comment = '#'
	cr.TrimLeadingSpace = true
	head, err := cr.Read()
	if err != nil {
		return nil, fmt.Errorf("%w: header: %v", ErrProbe, err)
	}
	if len(head) < 2 {
		return nil, fmt.Errorf("%w: header needs time and at least one channel", ErrProbe)
	}
	d := &ProbeData{V: make([][]float64, len(head)-1)}
	for _, h := range head[1:] {
		d.Names = append(d.Names, strings.TrimSpace(h))
	}
	for line := 2; ; line++ {
		rec, err := cr.Read()
		if err == io.EOF {
			break
		}
		if err != nil {
			return nil, fmt.Errorf("%w: line %d: %v", ErrProbe, line, err)
		}
		if len(rec) != len(head) {
			return nil, fmt.Errorf("%w: line %d has %d fields, header %d", ErrProbe, line, len(rec), len(head))
		}
		vals := make([]float64, len(rec))
		for c, f := range rec {
			v, err := strconv.ParseFloat(strings.TrimSpace(f), 64)
			if err != nil || math.IsNaN(v) || math.IsInf(v, 0) {
				return nil, fmt.Errorf("%w: line %d field %d: %q", ErrProbe, line, c+1, f)
			}
			vals[c] = v
		}
		if n := len(d.T); n > 0 && !(vals[0] > d.T[n-1]) {
			return nil, fmt.Errorf("%w: line %d: time %g not after %g", ErrProbe, line, vals[0], d.T[n-1])
		}
		d.T = append(d.T, vals[0])
		for c := range d.Names {
			d.V[c] = append(d.V[c], vals[c+1])
		}
	}
	if len(d.T) == 0 {
		return nil, fmt.Errorf("%w: no data rows", ErrProbe)
	}
	return d, nil
}

// Channel returns the samples of a named channel.
func (d *ProbeData) Channel(name string) ([]float64, bool) {
	for c, n := range d.Names {
		if n == name {
			return d.V[c], true
		}
	}
	return nil, false
}

// At interpolates a channel linearly at time t (inside the record).
func (d *ProbeData) At(c int, t float64) (float64, bool) {
	n := len(d.T)
	if n == 0 || t < d.T[0] || t > d.T[n-1] {
		return 0, false
	}
	k := sort.SearchFloat64s(d.T, t)
	if k < n && d.T[k] == t {
		return d.V[c][k], true
	}
	f := (t - d.T[k-1]) / (d.T[k] - d.T[k-1])
	return d.V[c][k-1] + f*(d.V[c][k]-d.V[c][k-1]), true
}

// ProbeDiff compares one channel of a simulation with the bench.
type ProbeDiff struct {
	Name     string
	Samples  int     // bench samples inside the simulated span
	RMSDiff  float64 // rms(sim − bench)
	MaxDiff  float64 // max |sim − bench|
	RMSBench float64 // rms(bench)
	Relative float64 // RMSDiff / RMSBench
}

// CompareProbes time-aligns the simulation to the bench (sim time + shift
// = bench time), resamples it onto the bench samples that fall inside the
// simulated span, and reports the difference per channel present in both
// (§3g step 6).
func CompareProbes(sim, bench *ProbeData, shift float64) ([]ProbeDiff, error) {
	var out []ProbeDiff
	for bc, name := range bench.Names {
		sc := -1
		for c, n := range sim.Names {
			if n == name {
				sc = c
			}
		}
		if sc < 0 {
			continue
		}
		pd := ProbeDiff{Name: name}
		var s2, b2 float64
		for k, t := range bench.T {
			v, ok := sim.At(sc, t-shift)
			if !ok {
				continue
			}
			b := bench.V[bc][k]
			d := v - b
			s2 += d * d
			b2 += b * b
			pd.MaxDiff = math.Max(pd.MaxDiff, math.Abs(d))
			pd.Samples++
		}
		if pd.Samples == 0 {
			return nil, fmt.Errorf("%w: channel %q: no bench samples inside the simulated span", ErrProbe, name)
		}
		pd.RMSDiff = math.Sqrt(s2 / float64(pd.Samples))
		pd.RMSBench = math.Sqrt(b2 / float64(pd.Samples))
		if pd.RMSBench > 0 {
			pd.Relative = pd.RMSDiff / pd.RMSBench
		}
		out = append(out, pd)
	}
	if len(out) == 0 {
		return nil, fmt.Errorf("%w: no channel names in common", ErrProbe)
	}
	return out, nil
}
