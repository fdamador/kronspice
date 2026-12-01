// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package em

import (
	"errors"
	"math"
	"sort"
)

// Field diagnostics for pulse and arc runs (CLAUDE.md §3g step 4): a map of
// div B (the scalar part of the quaternion ∇𝔅) over a Yee region, field-line
// tracing with closed-loop and ring detection, and the toroidal moment of a
// current distribution.

// FieldSampler is any field solution that can be read at a point: em.FDTD,
// em.TLM, or an analytic field wrapped for tests and probes.
type FieldSampler interface {
	FieldAt(x, y, z float64) (E, B [3]float64)
	Time() float64
}

// DivBCell is one Yee cell whose div B exceeds the threshold.
type DivBCell struct {
	I, J, K  int        // cell index (lower corner node)
	Center   [3]float64 // cell centre [m]
	DivB     float64    // ∮B·dA / volume [T/m]
	Relative float64    // |DivB| / (max|B| / min D)
}

// DivBMap returns every interior cell of f (outside the absorbing layer)
// whose |div B| relative to max|B|/min(D) exceeds rel, largest first, with
// the worst relative value. The Yee scheme keeps div B at its initial value
// to round-off; any cell above that is a numerical-quality warning at a
// stated location (§3g step 4).
func DivBMap(f *FDTD, rel float64) (cells []DivBCell, worst float64) {
	nx, ny, nz := f.N[0], f.N[1], f.N[2]
	sy, sz := nx, nx*ny
	bmax := 0.0
	for c := 0; c < 3; c++ {
		for _, v := range f.B[c] {
			bmax = math.Max(bmax, math.Abs(v))
		}
	}
	scale := bmax / math.Min(f.D[0], math.Min(f.D[1], f.D[2]))
	if scale == 0 {
		return nil, 0
	}
	a := f.absorb
	for k := a; k < nz-1-a; k++ {
		for j := a; j < ny-1-a; j++ {
			for i := a; i < nx-1-a; i++ {
				n := f.index(i, j, k)
				d := (f.B[0][n+1]-f.B[0][n])/f.D[0] + (f.B[1][n+sy]-f.B[1][n])/f.D[1] + (f.B[2][n+sz]-f.B[2][n])/f.D[2]
				r := math.Abs(d) / scale
				worst = math.Max(worst, r)
				if r > rel {
					cells = append(cells, DivBCell{I: i, J: j, K: k, DivB: d, Relative: r, Center: [3]float64{
						f.Origin[0] + (float64(i)+0.5)*f.D[0], f.Origin[1] + (float64(j)+0.5)*f.D[1], f.Origin[2] + (float64(k)+0.5)*f.D[2]}})
				}
			}
		}
	}
	sort.SliceStable(cells, func(p, q int) bool { return cells[p].Relative > cells[q].Relative })
	return cells, worst
}

// TraceOptions controls field-line tracing.
type TraceOptions struct {
	Step     float64                 // arc-length step [m] (required)
	MaxSteps int                     // default 20000
	Inside   func(p [3]float64) bool // region; nil is unbounded
	Close    float64                 // distance to the start counted as closed; default 0.5·Step
	MinField float64                 // stop where |F| falls below this (null point); default 0
}

// FieldLine is a traced line and, when it closes, its ring geometry.
type FieldLine struct {
	Points   [][3]float64
	Length   float64    // arc length [m]
	Closed   bool       // returned to its start
	Centroid [3]float64 // of the points (closed lines)
	Radius   float64    // mean distance of the points from the centroid
	Normal   [3]float64 // unit normal of the loop's vector area ½∮r×dl
	Area     float64    // |½∮r×dl| [m²]
}

// ErrTrace reports invalid tracing options or a start where the field vanishes.
var ErrTrace = errors.New("em: field-line tracing")

// TraceLine follows the field F from start along F/|F| by fourth-order
// Runge–Kutta in arc length, until it leaves the region, meets a null, runs
// out of steps or closes on itself (after travelling at least 4 steps and
// coming within Close of the start). For a closed line it reports the ring's
// centroid, mean radius and normal: the ring (toroidal) structures of §3g.
func TraceLine(F func(p [3]float64) [3]float64, start [3]float64, opt TraceOptions) (FieldLine, error) {
	if !(opt.Step > 0) {
		return FieldLine{}, errors.Join(ErrTrace, errors.New("step must be > 0"))
	}
	if opt.MaxSteps == 0 {
		opt.MaxSteps = 20000
	}
	if opt.Close == 0 {
		opt.Close = 0.5 * opt.Step
	}
	dir := func(p [3]float64) ([3]float64, bool) {
		v := F(p)
		n := math.Sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2])
		if !(n > opt.MinField) || n == 0 {
			return v, false
		}
		return [3]float64{v[0] / n, v[1] / n, v[2] / n}, true
	}
	if _, ok := dir(start); !ok {
		return FieldLine{}, errors.Join(ErrTrace, errors.New("field vanishes at the start"))
	}
	add := func(p, d [3]float64, s float64) [3]float64 {
		return [3]float64{p[0] + s*d[0], p[1] + s*d[1], p[2] + s*d[2]}
	}
	dist := func(p, q [3]float64) float64 { return math.Sqrt(sq(p[0]-q[0]) + sq(p[1]-q[1]) + sq(p[2]-q[2])) }
	h := opt.Step
	line := FieldLine{Points: [][3]float64{start}}
	p := start
	for s := 0; s < opt.MaxSteps; s++ {
		k1, ok1 := dir(p)
		k2, ok2 := dir(add(p, k1, h/2))
		k3, ok3 := dir(add(p, k2, h/2))
		k4, ok4 := dir(add(p, k3, h))
		if !(ok1 && ok2 && ok3 && ok4) {
			break
		}
		var q [3]float64
		for a := 0; a < 3; a++ {
			q[a] = p[a] + h/6*(k1[a]+2*k2[a]+2*k3[a]+k4[a])
		}
		if opt.Inside != nil && !opt.Inside(q) {
			break
		}
		line.Length += dist(p, q)
		p = q
		line.Points = append(line.Points, p)
		if s >= 4 && line.Length > 4*h && dist(p, start) < opt.Close {
			line.Closed = true
			line.Points[len(line.Points)-1] = start
			break
		}
	}
	if line.Closed {
		n := len(line.Points) - 1
		for _, q := range line.Points[:n] {
			for a := 0; a < 3; a++ {
				line.Centroid[a] += q[a] / float64(n)
			}
		}
		var area [3]float64
		for m := 0; m < n; m++ {
			r := line.Points[m]
			line.Radius += dist(r, line.Centroid) / float64(n)
			u := [3]float64{r[0] - line.Centroid[0], r[1] - line.Centroid[1], r[2] - line.Centroid[2]}
			w := line.Points[m+1]
			dl := [3]float64{w[0] - r[0], w[1] - r[1], w[2] - r[2]}
			area[0] += 0.5 * (u[1]*dl[2] - u[2]*dl[1])
			area[1] += 0.5 * (u[2]*dl[0] - u[0]*dl[2])
			area[2] += 0.5 * (u[0]*dl[1] - u[1]*dl[0])
		}
		line.Area = math.Sqrt(sq(area[0]) + sq(area[1]) + sq(area[2]))
		if line.Area > 0 {
			line.Normal = [3]float64{area[0] / line.Area, area[1] / line.Area, area[2] / line.Area}
		}
	}
	return line, nil
}

func sq(x float64) float64 { return x * x }

// BLine returns the B field of a sampler as a function for TraceLine.
func BLine(s FieldSampler) func(p [3]float64) [3]float64 {
	return func(p [3]float64) [3]float64 { _, b := s.FieldAt(p[0], p[1], p[2]); return b }
}

// ELine returns the E field of a sampler as a function for TraceLine.
func ELine(s FieldSampler) func(p [3]float64) [3]float64 {
	return func(p [3]float64) [3]float64 { e, _ := s.FieldAt(p[0], p[1], p[2]); return e }
}

// CurrentElement is a current element I·dl [A·m] at a position [m].
type CurrentElement struct {
	Pos, IdL [3]float64
}

// ToroidalMoment is the toroidal dipole moment [A·m²] of a current
// distribution about the origin (V. M. Dubovik, V. V. Tugushev, Phys. Rep.
// 187, 145, 1990, eq. 2.21):
//
//	T = (1/10) ∫ [(r·J) r − 2 r² J] dV,  with J dV → I dl.
//
// A plane circular loop centred on the origin has T = 0 (it is a magnetic
// dipole); a toroidal solenoid of N poloidal turns of current I, major
// radius R and minor radius a has |T| = N I π a² R / 2 along its axis
// (topology_test.go).
func ToroidalMoment(el []CurrentElement) [3]float64 {
	var t [3]float64
	for _, e := range el {
		r, j := e.Pos, e.IdL
		rj := r[0]*j[0] + r[1]*j[1] + r[2]*j[2]
		r2 := r[0]*r[0] + r[1]*r[1] + r[2]*r[2]
		for a := 0; a < 3; a++ {
			t[a] += (rj*r[a] - 2*r2*j[a]) / 10
		}
	}
	return t
}

// MagneticMoment is the magnetic dipole moment ½ Σ r × I dl [A·m²].
func MagneticMoment(el []CurrentElement) [3]float64 {
	var m [3]float64
	for _, e := range el {
		r, j := e.Pos, e.IdL
		m[0] += 0.5 * (r[1]*j[2] - r[2]*j[1])
		m[1] += 0.5 * (r[2]*j[0] - r[0]*j[2])
		m[2] += 0.5 * (r[0]*j[1] - r[1]*j[0])
	}
	return m
}

// SourceElements lists the impressed edge currents of f at time t as
// current elements (positions relative to the origin of coordinates).
func (f *FDTD) SourceElements(t float64) []CurrentElement {
	el := make([]CurrentElement, 0, len(f.src))
	for _, s := range f.src {
		x, y, z := f.ePos(s.Comp, s.I, s.J, s.K)
		var idl [3]float64
		idl[s.Comp] = s.Current(t) * f.D[s.Comp]
		el = append(el, CurrentElement{Pos: [3]float64{x, y, z}, IdL: idl})
	}
	return el
}
