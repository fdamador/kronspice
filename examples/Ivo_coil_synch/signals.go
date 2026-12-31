// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"errors"
	"math"
	"math/cmplx"
	"math/rand/v2"
	"strconv"
)

// Reduced is the matched machine as the panel's two-signal mode uses it: the
// whole network projected on the few patterns it takes over the panel's
// range (reduced-basis Galerkin projection, x = V·z with V real). The
// projection keeps the equations' form, so clock, load and drifts stay free:
//
//	A = K0 + oil·K1 + out·outᵀ/RL + jω·(E0 + oil·E1 + feed·cap·capᵀ·C)
//	A·z = h·hv + a·hb/RsrcL
type Reduced struct {
	F                float64 // design clock [Hz]
	Rsrc             float64 // of each half-bridge [Ω]
	C                float64 // feed's series capacitor [F]
	Ref              float64 // angle of coil 1's free end from signal 1's bridge that the clock follows [rad]
	K0, K1, E0, E1   [][]float64
	Out, HV, HB, Cap []float64   // load voltage; HV drive current; both half-bridge nodes, summed; capacitor voltage
	Free             []float64   // coil 1's free end
	Sec, IS, A, B    []float64   // coil 1's fed end, current out of it into the Tesla secondary; fed ends of coil 3's two halves
	Watt             []float64   // by winding: heat of one section at the rated conductor heat [W]
	Heat             [][]float64 // section currents, scaled so that |·| = 1 at the rated conductor heat
}

// Panel ranges the reduction is made for.
const (
	redF     = 0.02 // clock, ± of the design
	redDrift = 0.03 // oil and feed, ±
	redTol   = 1e-7
)

func redPoint(r *rand.Rand, q *Quarter) (f, rl float64, dr Drift) {
	u := func(w float64) float64 { return 1 + w*(2*r.Float64()-1) }
	return q.F * u(redF), math.Pow(10, 2+2*r.Float64()), Drift{u(redDrift), u(redDrift)} // 100 Ω to 10 kΩ
}

// full solves the whole network for each signal alone at 1 V.
func (n *QNet) full(f, rl float64, dr Drift) (x [2][]complex128, err error) {
	e, k := n.matrices(rl, dr)
	a := make([][]complex128, len(e))
	for i := range a {
		a[i] = make([]complex128, len(e))
		for j := range a[i] {
			a[i][j] = complex(k[i][j], 2*math.Pi*f*e[i][j])
		}
	}
	lu, err := factor(a)
	if err != nil {
		return x, err
	}
	for s := range x {
		x[s] = make([]complex128, len(e))
		lu.solve(n.rhs(complex(float64(1-s), 0), complex(float64(s), 0)), x[s])
	}
	return x, nil
}

// Reduce adds the worst-represented of a pool of full solutions to the basis
// until all are met to redTol.
func (n *QNet) Reduce() (*Reduced, error) {
	q := n.q
	nn, nl := len(n.names), len(n.l)
	size := nn + nl + 3
	type snap struct {
		f, rl float64
		dr    Drift
		x     [2][]complex128
	}
	rnd := rand.New(rand.NewPCG(5, 6))
	pool := make([]snap, 160)
	for i := range pool {
		s := snap{f: q.F, rl: q.RL, dr: Drift{1, 1}}
		if i > 0 {
			s.f, s.rl, s.dr = redPoint(rnd, q)
		}
		var err error
		if s.x, err = n.full(s.f, s.rl, s.dr); err != nil {
			return nil, err
		}
		pool[i] = s
	}
	// The equations' parts, by difference: matrices is linear in each.
	diff := func(a, b [][]float64) [][]float64 {
		d := square(size)
		for i := range d {
			for j := range d[i] {
				d[i][j] = a[i][j] - b[i][j]
			}
		}
		return d
	}
	e2, k2 := n.matrices(math.Inf(1), Drift{2, 0})
	e1, k1 := n.matrices(math.Inf(1), Drift{1, 0})
	eo, ko := diff(e2, e1), diff(k2, k1)
	er, kr := diff(e1, eo), diff(k1, ko)
	var v [][]float64 // basis, by vector
	add := func(x []float64) {
		norm := func() float64 {
			s := 0.0
			for _, y := range x {
				s += y * y
			}
			return math.Sqrt(s)
		}
		was := norm()
		for range 2 {
			for _, b := range v {
				d := 0.0
				for i := range x {
					d += x[i] * b[i]
				}
				for i := range x {
					x[i] -= d * b[i]
				}
			}
		}
		if now := norm(); now > 1e-10*was {
			for i := range x {
				x[i] /= now
			}
			v = append(v, x)
		}
	}
	project := func(m [][]float64) [][]float64 {
		out := square(len(v))
		for j, b := range v {
			mb := make([]float64, size)
			for i := range m {
				for k, y := range b {
					mb[i] += m[i][k] * y
				}
			}
			for i, a := range v {
				for k := range a {
					out[i][j] += a[k] * mb[k]
				}
			}
		}
		return out
	}
	row := func(at ...int) []float64 {
		o := make([]float64, len(v))
		for i, b := range v {
			for _, k := range at {
				o[i] += b[k]
			}
		}
		return o
	}
	s0, free := pool[0].x[0], n.id[q.node(0, q.N)]
	worst := 0
	for range 40 {
		for _, x := range pool[worst].x {
			re, im := make([]float64, size), make([]float64, size)
			for i, y := range x {
				re[i], im[i] = real(y), imag(y)
			}
			add(re)
			add(im)
		}
		r := &Reduced{F: q.F, Rsrc: RsrcL, C: q.cSec(), Ref: cmplx.Phase(s0[free]),
			K0: project(kr), K1: project(ko), E0: project(er), E1: project(eo),
			Out: row(n.id["out"]), HV: row(nn + nl), HB: row(n.id["ina"], n.id["inb"]), Cap: row(size - 1), Free: row(free),
			Sec: row(n.id["sec"]), IS: row(nn + nl + 1), A: row(n.id["ina"]), B: row(n.id["inb"])}
		err := 0.0
		for i, s := range pool {
			z, e := r.At(s.f, s.rl, s.dr)
			if e != nil {
				return nil, e
			}
			for k := range z {
				for _, c := range []struct{ got, want complex128 }{{z[k].Out, s.x[k][n.id["out"]]}, {z[k].Free, s.x[k][free]}, {z[k].Ih, s.x[k][nn+nl]}} {
					if d := cmplx.Abs(c.got/c.want - 1); d > err {
						err, worst = d, i
					}
				}
			}
		}
		if err < redTol {
			for _, w := range n.ws {
				r.Watt = append(r.Watt, HeatMax*w.surface*w.n*2*math.Pi*w.r/float64(q.N))
			}
			for i := range n.l {
				w := n.ws[i/q.N]
				h := row(nn + i)
				for j := range h {
					h[j] *= math.Sqrt(w.ohm / w.surface / 2 / HeatMax)
				}
				r.Heat = append(r.Heat, h)
			}
			return r, nil
		}
	}
	return nil, errors.New("reduced matched machine does not converge")
}

// Signal is what one signal alone does, per volt of its bridges.
type Signal struct {
	Out, Free, Ih, Ia complex128
	z                 []complex128
}

// CoilWatts is where the power goes, coil by coil [W].
type CoilWatts struct {
	In1, In3 float64    // into coil 1 from the Tesla secondary, into coil 3 from its half-bridges
	Heat     [3]float64 // in the wire of coils 1, 2 and 3
	Load     float64
	Feed     float64 // lost in both bridges and the Tesla transformer
	Oil      float64 // lost in the oil: the rest
}

// Watts is the power balance with both signals on, h and a being their
// peak volts and phases. The panel's JavaScript does the same.
func (r *Reduced) Watts(s [2]Signal, h, a complex128, rl float64) (c CoilWatts) {
	at := func(v []float64) (y complex128) {
		for i, x := range v {
			y += complex(x, 0) * (h*s[0].z[i] + a*s[1].z[i])
		}
		return y
	}
	c.In1 = -power(at(r.Sec), at(r.IS))
	for _, v := range [][]float64{r.A, r.B} {
		c.In3 += power(at(v), (a-at(v))/complex(r.Rsrc, 0))
	}
	for i, v := range r.Heat {
		w := i / (len(r.Heat) / len(r.Watt))
		c.Heat[min(w, 2)] += sq(cmplx.Abs(at(v))) * r.Watt[w] // windings: coil 1, coil 2, four of coil 3
	}
	c.Load = sq(cmplx.Abs(at(r.Out))) / 2 / rl
	c.Feed = power(h, h*s[0].Ih+a*s[1].Ih) + power(a, h*s[0].Ia+a*s[1].Ia) - c.In1 - c.In3
	c.Oil = c.In1 + c.In3 - c.Heat[0] - c.Heat[1] - c.Heat[2] - c.Load
	return c
}

// At solves the reduced machine for 1 V of signal 1 alone and of signal 2
// alone. The panel's JavaScript does the same.
func (r *Reduced) At(f, rl float64, dr Drift) (s [2]Signal, err error) {
	w, m := 2*math.Pi*f, len(r.Out)
	a := make([][]complex128, m)
	for i := range a {
		a[i] = make([]complex128, m)
		for j := range a[i] {
			a[i][j] = complex(r.K0[i][j]+dr.Oil*r.K1[i][j]+r.Out[i]*r.Out[j]/rl,
				w*(r.E0[i][j]+dr.Oil*r.E1[i][j]+dr.Feed*r.C*r.Cap[i]*r.Cap[j]))
		}
	}
	lu, err := factor(a)
	if err != nil {
		return s, err
	}
	b, z := make([]complex128, m), make([]complex128, m)
	dot := func(v []float64) (y complex128) {
		for i, c := range v {
			y += complex(c, 0) * z[i]
		}
		return y
	}
	for k := range s {
		for i := range b {
			b[i] = complex([]float64{r.HV[i], r.HB[i] / r.Rsrc}[k], 0)
		}
		lu.solve(b, z)
		s[k] = Signal{dot(r.Out), dot(r.Free), dot(r.HV), (complex(2*float64(k), 0) - dot(r.HB)) / complex(r.Rsrc, 0), append([]complex128(nil), z...)}
	}
	return s, nil
}

// digits writes numbers short: 12 figures for the equations, 5 for the heat.
type digits struct {
	v [][]float64
	n int
}

func (d digits) MarshalJSON() ([]byte, error) {
	b := []byte{'['}
	for i, r := range d.v {
		if i > 0 {
			b = append(b, ',')
		}
		b = append(b, '[')
		for j, x := range r {
			if j > 0 {
				b = append(b, ',')
			}
			b = strconv.AppendFloat(b, x, 'g', d.n, 64)
		}
		b = append(b, ']')
	}
	return append(b, ']'), nil
}

// panel is the reduced machine as the panel's page reads it.
func (r *Reduced) panel() map[string]any {
	return map[string]any{"f": r.F, "rsrc": r.Rsrc, "c": r.C, "ref": r.Ref,
		"k0": digits{r.K0, 12}, "k1": digits{r.K1, 12}, "e0": digits{r.E0, 12}, "e1": digits{r.E1, 12},
		"out": r.Out, "hv": r.HV, "hb": r.HB, "cap": r.Cap, "free": r.Free, "sec": r.Sec, "is": r.IS, "a": r.A, "b": r.B, "watt": r.Watt, "heat": digits{r.Heat, 5}}
}
