// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"runtime"
	"sync"

	"github.com/fdamador/kronspice/em"
)

// The fields of the rings, exact in the quasi-static limit:
//
//	E = −∇φ (charges, E_r and E_z) − ∂A/∂t (currents, E_φ)
//	H = curl A/μ0 (currents, H_r and H_z) + H_φ (Ampère–Maxwell: the
//	    radial steps of the spiral, the leads and ε0·∂E/∂t)
//	S = E×H:  S_r = E_φH_z − E_zH_φ,  S_z = E_rH_φ − E_φH_r,
//	          S_φ = E_zH_r − E_rH_z
//
// Energy inside a cylinder of radius r and power through it need only
// line integrals on that cylinder, midway between two wires:
//
//	W_m(<r) = ½Σ_in JΦ + ½∫A_φH_z 2πr dz   (div(A×H) = B·H − A·J)
//	W_e(<r) = ½Σ_in QV − ½∫φ·ε0E_r 2πr dz
//	P(r)    = ∫E_φH_z 2πr dz + ∫φ·(J_r + ε0∂E_r/∂t) 2πr dz
//
// the last term being ∫(−∇φ×H)·dS rewritten with curl(φH).
//
// Rings average the field round the axis. That loses one part of the
// flow: a wire crossing the cylinder is not at the mean potential φ of the
// gap but at its own, V_x, and the power (V_x − φ)·i it guides runs in the
// field close round the wire, along it. In a bifilar coil, whose strands
// sit about V/2 apart, this part is large; Power returns it separately.

// ring gives, for a ring of radius a, unit current and unit charge at the
// origin: A_φ, B_r, B_z, φ, E_r, E_z at (r, z).
func ring(a, r, z float64) (A, Br, Bz, phi, Er, Ez float64) {
	d2 := (a+r)*(a+r) + z*z
	d := math.Sqrt(d2)
	g2 := (a-r)*(a-r) + z*z
	k2 := 4 * a * r / d2
	k := math.Sqrt(k2)
	K, E := em.EllipticKE(k)
	A = em.Mu0 / math.Pi * math.Sqrt(a/r) / k * ((1-k2/2)*K - E)
	Bz = em.Mu0 / (2 * math.Pi * d) * (K + (a*a-r*r-z*z)/g2*E)
	Br = em.Mu0 * z / (2 * math.Pi * r * d) * (-K + (a*a+r*r+z*z)/g2*E)
	q := 1 / (4 * math.Pi * math.Pi * em.Eps0)
	phi = 2 * q * K / d
	Er = q / (r * d) * (K + (r*r-a*a-z*z)/g2*E)
	Ez = q * 2 * z * E / (d * g2)
	return
}

// ringG is ring with the ground image (coil plane at z = 0, ground at
// z = −h).
func ringG(a, r, z, h float64) (v [6]float64) {
	v[0], v[1], v[2], v[3], v[4], v[5] = ring(a, r, z)
	var w [6]float64
	w[0], w[1], w[2], w[3], w[4], w[5] = ring(a, r, z+2*h)
	for i := range v {
		v[i] -= w[i]
	}
	return
}

// Shells holds the cylinder integrals at a set of radii.
type Shells struct {
	c   *Coil
	R   []float64
	S   [][][]float64 // S[g][i][j] = ∫A_i·H_z,j 2πr dz
	T   [][][]float64 // T[g][i][j] = ∫φ_i·ε0E_r,j 2πr dz
	Phi [][]float64   // Phi[g][i] = φ_i in the coil plane
	Mid int           // index of the shell nearest the middle radius of the winding
	Rim int           // index of the first shell outside the winding
}

// 8-point Gauss–Legendre rule on [−1, 1].
var glX = [4]float64{0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363}
var glW = [4]float64{0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763}

// NewShells puts shells inside the innermost turn, in every gap between
// turns, and out to 25 m.
func NewShells(c *Coil) *Shells {
	s := &Shells{c: c}
	for _, f := range []float64{0.1, 0.25, 0.4, 0.55, 0.7, 0.85} {
		s.R = append(s.R, f*c.R[0])
	}
	for i := 0; i+1 < c.N(); i++ {
		s.R = append(s.R, (c.R[i]+c.R[i+1])/2)
	}
	s.Rim = len(s.R)
	for r := OuterR + c.Pitch/2; r < 25; r = OuterR + (r-OuterR)*1.25 {
		s.R = append(s.R, r)
	}
	mid := (c.R[0] + OuterR) / 2
	for g, r := range s.R {
		if math.Abs(r-mid) < math.Abs(s.R[s.Mid]-mid) {
			s.Mid = g
		}
	}
	// z = w·sinh(u): fine near the coil plane, reaching 2 km up.
	w := c.Pitch / 2
	lo, hi := math.Asinh(-c.H/w), math.Asinh(2000/w)
	np := int((hi-lo)/0.5) + 1
	du := (hi - lo) / float64(np)
	var z, dz []float64
	for p := 0; p < np; p++ {
		m := lo + (float64(p)+0.5)*du
		for k := range glX {
			for _, sg := range []float64{-1, 1} {
				u := m + sg*glX[k]*du/2
				z = append(z, w*math.Sinh(u))
				dz = append(dz, glW[k]*du/2*w*math.Cosh(u))
			}
		}
	}
	n := c.N()
	s.S, s.T, s.Phi = make([][][]float64, len(s.R)), make([][][]float64, len(s.R)), make([][]float64, len(s.R))
	parallel(len(s.R), func(g int) {
		r := s.R[g]
		S, T, ph := square(n), square(n), make([]float64, n)
		v := make([][6]float64, n)
		for k := range z {
			for i := range v {
				v[i] = ringG(c.R[i], r, z[k], c.H)
			}
			f := 2 * math.Pi * r * dz[k]
			for i := range v {
				for j := range v {
					S[i][j] += f * v[i][0] * v[j][2] / em.Mu0
					T[i][j] += f * v[i][3] * em.Eps0 * v[j][4]
				}
			}
		}
		for i := range ph {
			ph[i] = ringG(c.R[i], r, 0, c.H)[3]
		}
		s.S[g], s.T[g], s.Phi[g] = S, T, ph
	})
	return s
}

func parallel(n int, f func(int)) {
	var wg sync.WaitGroup
	ch := make(chan int)
	for w := 0; w < runtime.NumCPU(); w++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			for i := range ch {
				f(i)
			}
		}()
	}
	for i := 0; i < n; i++ {
		ch <- i
	}
	close(ch)
	wg.Wait()
}

func bilinear(x []float64, m [][]float64, y []float64) float64 {
	s := 0.0
	for i := range x {
		if x[i] == 0 {
			continue
		}
		t := 0.0
		for j := range y {
			t += m[i][j] * y[j]
		}
		s += x[i] * t
	}
	return s
}

// Energy returns the magnetic and electric energy inside every shell for
// real currents J and charges Q, with the totals over all space.
func (s *Shells) Energy(J, Q []float64) (wm, we []float64, tm, te float64) {
	n := len(J)
	em_, ee := make([]float64, n), make([]float64, n)
	for i := range J {
		for j := range J {
			em_[i] += J[i] * s.c.M[i][j] * J[j] / 2
			ee[i] += Q[i] * s.c.P[i][j] * Q[j] / 2
		}
		tm += em_[i]
		te += ee[i]
	}
	wm, we = make([]float64, len(s.R)), make([]float64, len(s.R))
	for g, r := range s.R {
		wm[g] = bilinear(J, s.S[g], J) / 2
		we[g] = -bilinear(Q, s.T[g], Q) / 2
		for i, ri := range s.c.R {
			if ri < r {
				wm[g] += em_[i]
				we[g] += ee[i]
			}
		}
	}
	return
}

// radialSteps calls f for every radial piece of conductor: the feed wire
// to the first turn, each step between consecutive turns and the wire from
// the last turn to the load, with the branch that carries it and its two
// radii.
func (c *Coil) radialSteps(f func(branch int, from, to float64)) {
	f(0, c.Lead, c.R[c.Pos[0]])
	for b := 1; b < c.N(); b++ {
		f(b, c.R[c.Pos[b-1]], c.R[c.Pos[b]])
	}
	if c.Load > 0 {
		f(c.N(), c.R[c.Pos[c.N()-1]], c.Far)
	}
}

// Flow is the outward power through every shell: by induction between
// turns (E_φ×H_z), by charge and net radial current (E_z×H_φ), and guided
// along the wires that cross it.
type Flow struct{ Ind, Chg, Wire []float64 }

// At is the total through shell g.
func (f Flow) At(g int) float64 { return f.Ind[g] + f.Chg[g] + f.Wire[g] }

// Power computes it from real instantaneous values. dJ and dQ are time
// derivatives, I the branch currents, ohms the wire resistance per metre.
func (s *Shells) Power(V, J, dJ, Q, dQ, I []float64, ohms float64) Flow {
	c := s.c
	n := c.N()
	// The potential of the wire where branch b leaves turn b−1, half a turn
	// past its middle (branch 0: where the feed meets the first turn).
	vx := make([]float64, c.Branches())
	for b := range vx {
		t, sg := b-1, -1.0
		if b == 0 {
			t, sg = 0, 1
		}
		p := c.Pos[t]
		vx[b] = V[p] + sg*(dot(c.M[p], dJ)/2+ohms*math.Pi*c.R[p]*I[b])
	}
	f := Flow{make([]float64, len(s.R)), make([]float64, len(s.R)), make([]float64, len(s.R))}
	for g, r := range s.R {
		f.Ind[g] = -bilinear(dJ, s.S[g], J)
		phi := 0.0
		for i := 0; i < n; i++ {
			phi += s.Phi[g][i] * Q[i]
		}
		f.Chg[g] = bilinear(Q, s.T[g], dQ)
		c.radialSteps(func(b int, from, to float64) {
			i := 0.0
			if from < r && to > r {
				i = I[b]
			} else if from > r && to < r {
				i = -I[b]
			}
			f.Chg[g] += phi * i
			f.Wire[g] += (vx[b] - phi) * i
		})
	}
	return f
}

// Supply is the power put into the coil inside every shell: the source at
// the foot of the feed wire, less the heat in the turns and the load.
func (s *Shells) Supply(V, dJ, I []float64, ohms float64) []float64 {
	c := s.c
	p := c.Pos[0]
	src := (V[p] + dot(c.M[p], dJ)/2 + ohms*math.Pi*c.R[p]*I[0]) * I[0]
	out := make([]float64, len(s.R))
	for g, r := range s.R {
		if c.Lead < r {
			out[g] += src
		}
		for t, pos := range c.Pos {
			if c.R[pos] < r {
				h := ohms * math.Pi * c.R[pos]
				out[g] -= h * I[t] * I[t]
				if t+1 < len(I) {
					out[g] -= h * I[t+1] * I[t+1]
				}
			}
		}
		if c.Load > 0 && c.Far < r {
			out[g] -= c.Load * sq(I[c.N()])
		}
	}
	return out
}

func dot(a, b []float64) float64 {
	s := 0.0
	for i := range a {
		s += a[i] * b[i]
	}
	return s
}

func parts(z []complex128) (re, im []float64) {
	re, im = make([]float64, len(z)), make([]float64, len(z))
	for i, v := range z {
		re[i], im[i] = real(v), imag(v)
	}
	return
}

func scale(x []float64, k float64) []float64 {
	y := make([]float64, len(x))
	for i := range x {
		y[i] = k * x[i]
	}
	return y
}

// State is the energy and power by radius, for one AC solution (cycle
// means) or one instant.
type State struct {
	Wm, We []float64 // inside each shell [J]
	Tm, Te float64   // all space [J]
	P      Flow      // outward through each shell [W]
	Supply []float64 // source less heat and load inside each shell [W]
}

// Mean gives the cycle means of an AC solution: half the sum of the values
// at two instants a quarter period apart.
func (s *Shells) Mean(p *Phasors) State {
	a, b := s.Instant(p, 0), s.Instant(p, math.Pi/2)
	h := func(x, y []float64) []float64 {
		z := make([]float64, len(x))
		for i := range x {
			z[i] = (x[i] + y[i]) / 2
		}
		return z
	}
	return State{h(a.Wm, b.Wm), h(a.We, b.We), (a.Tm + b.Tm) / 2, (a.Te + b.Te) / 2,
		Flow{h(a.P.Ind, b.P.Ind), h(a.P.Chg, b.P.Chg), h(a.P.Wire, b.P.Wire)}, h(a.Supply, b.Supply)}
}

// Instant evaluates an AC solution at phase θ = ωt.
func (s *Shells) Instant(p *Phasors, th float64) State {
	w := 2 * math.Pi * p.F
	at := func(z []complex128) (x, dx []float64) {
		re, im := parts(z)
		x, dx = make([]float64, len(z)), make([]float64, len(z))
		for i := range z {
			x[i] = re[i]*math.Cos(th) - im[i]*math.Sin(th)
			dx[i] = -w * (re[i]*math.Sin(th) + im[i]*math.Cos(th))
		}
		return
	}
	J, dJ := at(p.J)
	Q, dQ := at(p.Q)
	I, _ := at(p.I)
	V, _ := at(p.V)
	return s.State(V, J, dJ, Q, dQ, I, s.c.Ohms(p.F))
}

// State evaluates real instantaneous values.
func (s *Shells) State(V, J, dJ, Q, dQ, I []float64, ohms float64) State {
	var st State
	st.Wm, st.We, st.Tm, st.Te = s.Energy(J, Q)
	st.P = s.Power(V, J, dJ, Q, dQ, I, ohms)
	st.Supply = s.Supply(V, dJ, I, ohms)
	return st
}

// Half is the radius that holds half of an energy, by interpolation
// between shells.
func (s *Shells) Half(w []float64, total float64) float64 {
	r0, w0 := 0.0, 0.0
	for g, r := range s.R {
		if w[g] >= total/2 {
			return r0 + (r-r0)*(total/2-w0)/(w[g]-w0)
		}
		r0, w0 = r, w[g]
	}
	return s.R[len(s.R)-1]
}

// Total is W_m + W_e by shell.
func (st State) Total() ([]float64, float64) {
	w := make([]float64, len(st.Wm))
	for i := range w {
		w[i] = st.Wm[i] + st.We[i]
	}
	return w, st.Tm + st.Te
}

// Outside is the fraction of the energy beyond shell g.
func (st State) Outside(g int) float64 {
	w, t := st.Total()
	return 1 - w[g]/t
}
