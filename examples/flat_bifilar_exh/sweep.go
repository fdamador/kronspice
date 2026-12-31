// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"errors"
	"math"
	"math/cmplx"
	"sync"

	"github.com/fdamador/kronspice/em"
)

// Point is one frequency of a sweep, for a source of 1 V amplitude.
type Point struct {
	F, Gain, Zin             float64
	RMag, REl, RTot          float64 // radius holding half the energy [m]
	OutMag, OutEl, OutTot    float64 // fraction of the energy beyond the middle radius
	Elec                     float64 // electric share of the energy
	W                        float64 // stored energy [J]
	PIn, PMid, PRim, PMidMax float64 // source, mean E×H flow through the middle radius and past the rim, largest instantaneous [W]
	GOut                     float64 // largest outward field momentum ∫S_r dV/c² [kg·m/s]
	FMag, FEl                float64 // mean upward force [N]
	VLimit, VEnd             float64 // source and far-end amplitude at corona inception [V]
	Rad                      float64 // bound on the radiated power [W]
	Mismatch                 float64
}

// Bench is a coil with its shells and images.
type Bench struct {
	C  *Coil
	S  *Shells
	Im *Images
}

// NewBench prepares one.
func NewBench(cfg Config) *Bench {
	c := NewCoil(cfg)
	return &Bench{c, NewShells(c), NewImages(c)}
}

// flow is the total outward power through shell g.
func flow(s State, g int) float64 { return s.P.At(g) }

// momentum is ∫S_r dV/c² = ∫P(r) dr/c² out to the last shell.
func (s *Shells) momentum(st State) float64 {
	g, r0, p0 := 0.0, 0.0, flow(st, 0)
	for k, r := range s.R {
		p := flow(st, k)
		g += (p + p0) / 2 * (r - r0)
		r0, p0 = r, p
	}
	return g / sq(em.SpeedOfLight)
}

// At evaluates one frequency.
func (b *Bench) At(f float64) (Point, *Phasors, error) {
	p, err := b.C.AC(f)
	if err != nil {
		return Point{}, nil, err
	}
	s := b.S
	m := s.Mean(p)
	w, t := m.Total()
	q := Point{F: f, Gain: b.C.Gain(p), Zin: 1 / cmplx.Abs(p.I[0]), W: t, Elec: m.Te / t,
		RMag: s.Half(m.Wm, m.Tm), REl: s.Half(m.We, m.Te), RTot: s.Half(w, t),
		OutMag: 1 - m.Wm[s.Mid]/m.Tm, OutEl: 1 - m.We[s.Mid]/m.Te, OutTot: 1 - w[s.Mid]/t,
		PIn: p.PIn, PMid: flow(m, s.Mid), PRim: flow(m, len(s.R)-1), Mismatch: p.Mismatch}
	// P(θ) = mean + a·cos 2θ + b·sin 2θ.
	i0, i45 := s.Instant(p, 0), s.Instant(p, math.Pi/4)
	q.PMidMax = q.PMid + math.Hypot(flow(i0, s.Mid)-q.PMid, flow(i45, s.Mid)-q.PMid)
	g := s.momentum(m)
	q.GOut = g + math.Hypot(s.momentum(i0)-g, s.momentum(i45)-g)
	q.FMag, q.FEl = b.Im.MeanForce(p)
	q.VLimit, _ = b.C.SourceLimit(p)
	q.VEnd = q.Gain * q.VLimit
	l, e := b.C.Radiation(p)
	q.Rad = l + e
	return q, p, nil
}

// Sweep evaluates n points per decade from lo to hi.
func (b *Bench) Sweep(lo, hi float64, perDecade int) ([]Point, error) {
	n := int(math.Round(math.Log10(hi/lo)*float64(perDecade))) + 1
	out := make([]Point, n)
	var mu sync.Mutex
	var first error
	parallel(n, func(i int) {
		p, _, err := b.At(lo * math.Pow(10, float64(i)/float64(perDecade)))
		out[i] = p
		if err != nil {
			mu.Lock()
			first = err
			mu.Unlock()
		}
	})
	return out, first
}

// Crossings are the frequencies where y passes 0.5, with the direction
// (+1 rising: the energy moves outward).
func Crossings(pts []Point, y func(Point) float64) (f []float64, dir []int) {
	for i := 1; i < len(pts); i++ {
		a, b := y(pts[i-1])-0.5, y(pts[i])-0.5
		if a*b < 0 {
			x := a / (a - b)
			f = append(f, pts[i-1].F*math.Pow(pts[i].F/pts[i-1].F, x))
			d := 1
			if a > 0 {
				d = -1
			}
			dir = append(dir, d)
		}
	}
	return
}

// golden maximizes g over log f in [lo, hi].
func golden(lo, hi float64, iter int, g func(float64) float64) float64 {
	a, b := math.Log(lo), math.Log(hi)
	k := (math.Sqrt(5) - 1) / 2
	x, y := b-k*(b-a), a+k*(b-a)
	gx, gy := g(math.Exp(x)), g(math.Exp(y))
	for i := 0; i < iter; i++ {
		if gx > gy {
			b, y, gy = y, x, gx
			x = b - k*(b-a)
			gx = g(math.Exp(x))
		} else {
			a, x, gx = x, y, gy
			y = a + k*(b-a)
			gy = g(math.Exp(y))
		}
	}
	return math.Exp((a + b) / 2)
}

// Peak refines the first local maximum of y in a sweep above floor.
func (c *Coil) Peak(lo, hi float64, perDecade int) (float64, error) {
	var fs, g []float64
	n := int(math.Log10(hi/lo)*float64(perDecade)) + 1
	fs, g = make([]float64, n), make([]float64, n)
	errs := make([]error, n)
	parallel(n, func(i int) {
		fs[i] = lo * math.Pow(10, float64(i)/float64(perDecade))
		p, err := c.AC(fs[i])
		if err != nil {
			errs[i] = err
			return
		}
		g[i] = c.Gain(p)
	})
	bad := errors.Join(errs...)
	if bad != nil {
		return 0, bad
	}
	for i := 1; i+1 < n; i++ {
		if g[i] > g[i-1] && g[i] >= g[i+1] && g[i] > 1.3 {
			return golden(fs[i-1], fs[i+1], 22, func(f float64) float64 {
				p, err := c.AC(f)
				if err != nil {
					bad = err
					return 0
				}
				return c.Gain(p)
			}), bad
		}
	}
	return 0, nil
}

// Match is the load at the far end that takes the most power at f, from
// the coil's Thevenin source seen there: R = |Z|.
type Match struct {
	F, R, PLoad float64 // PLoad for a 1 V source [W]
}

// MatchAt finds it from two solutions with different loads.
func MatchAt(cfg Config, base *Coil, f float64) (Match, error) {
	solve := func(r float64) (complex128, error) {
		c := *base
		c.Load = r
		c.Lead, c.Far = base.Lead, base.Far
		p, err := c.AC(f)
		if err != nil {
			return 0, err
		}
		return p.I[len(p.I)-1], nil
	}
	const r1, r2 = 100.0, 10e3
	i1, err := solve(r1)
	if err != nil {
		return Match{}, err
	}
	i2, err := solve(r2)
	if err != nil {
		return Match{}, err
	}
	z := (i2*r2 - i1*r1) / (i1 - i2)
	voc := i1 * (z + r1)
	r := cmplx.Abs(z)
	return Match{f, r, 0.5 * r * sq(cmplx.Abs(voc/(z+complex(r, 0))))}, nil
}

// Available is the most a source of 1 V amplitude can give any load [W].
const Available = 1 / (8 * SourceOhms)
