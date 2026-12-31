// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"math/cmplx"
	"strings"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
	"github.com/fdamador/kronspice/material"
)

// The build (declared). The 10 m diameter and the 10 AWG wire are the
// user's; the pitch, inner radius and height are chosen here.
const (
	WireRadius = 2.588e-3 / 2 // 10 AWG bare copper [m]
	OuterR     = 5.0          // radius of the outermost turn [m]
	InnerR     = 0.55         // radius of the innermost turn [m]
	Height     = 3.0          // default height of the coil above the ground plane [m]
	SourceOhms = 50.0         // source resistance [Ω]
	LeadGap    = 0.25         // feed wire outside the rim, outer drive [m]
)

// Config is one coil and the end it is driven from.
type Config struct {
	Bifilar bool    // Tesla series bifilar (US 512,340); false: one plain spiral
	Outer   bool    // driven at the rim; false: driven at the centre
	Pitch   float64 // between neighbouring wires [m]
	H       float64 // height above the ground plane; 0 means Height [m]
	Load    float64 // resistor from the far end to ground; 0 leaves it open [Ω]
	Tube    *Tube   // conductor; nil means solid 10 AWG copper
}

// Name is a short identifier.
func (c Config) Name() string {
	k, d := "ordinary", "centre"
	if c.Bifilar {
		k = "bifilar"
	}
	if c.Outer {
		d = "rim"
	}
	return k + "_" + d
}

// Coil is the coil turn by turn. Every turn is a ring carrying one charge
// and one mean current. The unknowns are staggered: potentials on the
// turns, currents on the branches between turns.
type Coil struct {
	Config
	R    []float64   // ring radius by position, inside to outside [m]
	Pos  []int       // Pos[t] = position of the t-th turn along the wire from the source
	M    [][]float64 // ring inductances by position, ground image included [H]
	P    [][]float64 // potential coefficients by position [V/C]
	C    [][]float64 // Maxwell capacitance matrix, P⁻¹ [F]
	Lead float64     // radius of the vertical feed wire [m]
	Far  float64     // radius of the vertical load wire [m]
	A    float64     // outer radius of the conductor [m]
}

// Ohms is the conductor's resistance per metre at f.
func (c *Coil) Ohms(f float64) float64 {
	if c.Tube != nil {
		return c.Tube.Ohms(f)
	}
	return OhmsPerMetre(f)
}

// ringPhi is the potential per coulomb of a ring of radius a at (r, z).
func ringPhi(a, r, z float64) float64 {
	d := math.Sqrt((a+r)*(a+r) + z*z)
	K, _ := em.EllipticKE(2 * math.Sqrt(a*r) / d)
	return K / (2 * math.Pi * math.Pi * em.Eps0 * d)
}

// NewCoil computes the ring matrices. The ground plane is a perfect
// conductor: every ring has an image of opposite charge and current.
func NewCoil(cfg Config) *Coil {
	if cfg.H == 0 {
		cfg.H = Height
	}
	n := int(math.Round((OuterR-InnerR)/cfg.Pitch)) + 1
	n -= n % 2
	c := &Coil{Config: cfg, A: WireRadius}
	if cfg.Tube != nil {
		c.A = cfg.Tube.OD / 2
	}
	for i := 0; i < n; i++ {
		c.R = append(c.R, OuterR-float64(n-1-i)*cfg.Pitch)
	}
	if cfg.Bifilar {
		for s := 0; s < 2; s++ {
			for i := s; i < n; i += 2 {
				c.Pos = append(c.Pos, i)
			}
		}
	} else {
		for i := 0; i < n; i++ {
			c.Pos = append(c.Pos, i)
		}
	}
	if cfg.Outer {
		for i, j := 0, n-1; i < j; i, j = i+1, j-1 {
			c.Pos[i], c.Pos[j] = c.Pos[j], c.Pos[i]
		}
		c.Lead = OuterR + LeadGap
	} else {
		c.Far = OuterR + LeadGap
	}
	c.M, c.P = square(n), square(n)
	for i := range c.R {
		for j := range c.R {
			d := 0.0
			if i == j {
				d = c.A
			}
			c.M[i][j] = em.MutualCircles(c.R[i], c.R[j], d) - em.MutualCircles(c.R[i], c.R[j], 2*cfg.H)
			c.P[i][j] = ringPhi(c.R[i], c.R[j], d) - ringPhi(c.R[i], c.R[j], 2*cfg.H)
		}
	}
	c.C = invert(c.P)
	return c
}

// N is the number of turns.
func (c *Coil) N() int { return len(c.R) }

// Branches is the number of current branches: one per turn, and one more
// through the load.
func (c *Coil) Branches() int {
	if c.Load > 0 {
		return c.N() + 1
	}
	return c.N()
}

// WireLength of all turns [m].
func (c *Coil) WireLength() float64 {
	s := 0.0
	for _, r := range c.R {
		s += 2 * math.Pi * r
	}
	return s
}

// Inductance with the same current in every turn [H].
func (c *Coil) Inductance() float64 {
	s := 0.0
	for i := range c.M {
		for _, m := range c.M[i] {
			s += m
		}
	}
	return s
}

// OhmsPerMetre is the exact skin-effect resistance of a round wire,
// R/R_dc = Re[(ka/2)·J0(ka)/J1(ka)], k = (1 − j)/δ (Ramo, Whinnery, Van
// Duzer, Fields and Waves, §3.17).
func OhmsPerMetre(f float64) float64 {
	rho := material.Copper.Resistivity
	rdc := rho / (math.Pi * WireRadius * WireRadius)
	if f <= 0 {
		return rdc
	}
	x := WireRadius / math.Sqrt(rho/(math.Pi*f*em.Mu0))
	if x > 15 {
		return rdc * (x/2 + 0.25 + 3/(32*x)) // asymptotic expansion
	}
	ka := complex(x, -x)
	q := -ka * ka / 4
	j0, j1, t := complex(1, 0), complex(1, 0), complex(1, 0) // J1 without its factor ka/2
	for m := 1.0; m < 200; m++ {
		t *= q / complex(m*m, 0)
		j0 += t
		j1 += t / complex(m+1, 0)
		if cmplx.Abs(t) < 1e-18 {
			break
		}
	}
	return rdc * real(j0/j1)
}

// Circuit is the kronspice network: node k is turn k (1-based) along the
// wire. Branch b joins turn b to turn b+1 through half of each; branch 0
// runs from the source to the middle of the first turn. The far end is
// open, or runs through the last half turn and the load to ground. ohms is
// the wire resistance per metre.
func (c *Coil) Circuit(src circuit.Element, ohms float64) (*circuit.Circuit, error) {
	n, nb := c.N(), c.Branches()
	b := circuit.NewBuilder(fmt.Sprintf("flat coil 10 m, %s, %d turns of 10 AWG", c.Name(), n))
	src.Name = "VS"
	b.Add(src, "s", "0")
	b.Resistor("RS", "s", "n0", SourceOhms)
	L := c.branchL()
	for i, r := range c.branchOhms(ohms) {
		b.Resistor(fmt.Sprintf("R%d", i), fmt.Sprintf("n%d", i), fmt.Sprintf("m%d", i), r)
		b.Inductor(fmt.Sprintf("L%d", i), fmt.Sprintf("m%d", i), fmt.Sprintf("n%d", i+1), L[i][i])
		for j := i + 1; j < nb; j++ {
			b.Mutual(fmt.Sprintf("K%d_%d", i, j), fmt.Sprintf("L%d", i), fmt.Sprintf("L%d", j), L[i][j]/math.Sqrt(L[i][i]*L[j][j]))
		}
	}
	if c.Load > 0 {
		b.Resistor("RL", fmt.Sprintf("n%d", nb), "0", c.Load)
	}
	for i := 0; i < n; i++ {
		cg := 0.0
		for j := 0; j < n; j++ {
			cij := c.C[c.Pos[i]][c.Pos[j]]
			cg += cij
			if j > i {
				b.Capacitor(fmt.Sprintf("C%d_%d", i, j), fmt.Sprintf("n%d", i+1), fmt.Sprintf("n%d", j+1), -cij)
			}
		}
		b.Capacitor(fmt.Sprintf("CG%d", i), fmt.Sprintf("n%d", i+1), "0", cg)
	}
	return b.BuildTransient()
}

// branchL is the inductance matrix of the branches: half of the turn at
// each end.
func (c *Coil) branchL() [][]float64 {
	n := c.N()
	L := square(c.Branches())
	at := func(a, b int) float64 {
		if a < 0 || b < 0 || a >= n || b >= n {
			return 0
		}
		return c.M[c.Pos[a]][c.Pos[b]]
	}
	for i := range L {
		for j := range L {
			L[i][j] = (at(i, j) + at(i-1, j) + at(i, j-1) + at(i-1, j-1)) / 4
		}
	}
	return L
}

// Phasors is one AC solution, amplitudes. V, Q and J are by position; I is
// by branch along the wire.
type Phasors struct {
	F        float64
	V, Q, J  []complex128
	I        []complex128
	Vs       complex128 // source EMF
	PIn      float64    // mean power from the source [W]
	Heat     float64    // of which into the source resistance and the wire [W]
	PLoad    float64    // and into the load [W]
	Mismatch float64    // relative
}

// Spice1 solves the network at f in kronspice, for a source of 1 V
// amplitude, with the wire resistance at f.
func (c *Coil) Spice1(f float64) (*Phasors, error) {
	ckt, err := c.Circuit(circuit.Element{Kind: circuit.VoltageSource, ACMag: 1}, c.Ohms(f))
	if err != nil {
		return nil, err
	}
	res, err := analysis.AC(ckt, analysis.ACSpec{Variation: "lin", Points: 1, FStart: f, FStop: f}, analysis.Options{})
	if err != nil {
		return nil, err
	}
	p := &Phasors{F: f, Vs: 1, V: make([]complex128, c.N()), I: make([]complex128, c.Branches())}
	cur := map[string]complex128{}
	for k, name := range res.ElementNames {
		cur[strings.ToUpper(name)] = res.I[k][0]
	}
	for t := range p.I {
		i, ok := cur[fmt.Sprintf("L%d", t)]
		if !ok {
			return nil, fmt.Errorf("branch %d missing from the AC result", t)
		}
		p.I[t] = i
	}
	for t, pos := range c.Pos {
		v, ok := res.NodeVoltage(fmt.Sprintf("n%d", t+1))
		if !ok {
			return nil, fmt.Errorf("turn %d missing from the AC result", t)
		}
		p.V[pos] = v[0]
	}
	c.finish(p)
	return p, nil
}

// AC solves the same network by its branch equations,
// (R + jωL + Dᵀ·P·D/jω)·i = e, one unknown per turn; kronspice, with its
// three unknowns per turn and n² coupling elements, is the twin
// (Spice1, TestTwins).
func (c *Coil) AC(f float64) (*Phasors, error) {
	n, nb := c.N(), c.Branches()
	w := 2 * math.Pi * f
	r := c.branchOhms(c.Ohms(f))
	r[0] += SourceOhms
	if c.Load > 0 {
		r[n] += c.Load
	}
	pt := func(a, b int) float64 {
		if a < 0 || b < 0 || a >= n || b >= n {
			return 0
		}
		return c.P[c.Pos[a]][c.Pos[b]]
	}
	L := c.branchL()
	z := make([][]complex128, nb)
	for a := range z {
		z[a] = make([]complex128, nb+1)
		for b := range L {
			z[a][b] = complex(0, w*L[a][b]-(pt(a-1, b-1)-pt(a-1, b)-pt(a, b-1)+pt(a, b))/w)
		}
		z[a][a] += complex(r[a], 0)
	}
	z[0][nb] = 1
	p := &Phasors{F: f, Vs: 1, V: make([]complex128, n), I: make([]complex128, nb)}
	for k := range z { // Gauss, partial pivoting
		m := k
		for a := k + 1; a < nb; a++ {
			if cmplx.Abs(z[a][k]) > cmplx.Abs(z[m][k]) {
				m = a
			}
		}
		if z[m][k] == 0 {
			return nil, fmt.Errorf("singular network at %g Hz", f)
		}
		z[k], z[m] = z[m], z[k]
		for a := k + 1; a < nb; a++ {
			g := z[a][k] / z[k][k]
			ra, rk := z[a], z[k]
			for b := k + 1; b <= nb; b++ {
				ra[b] -= g * rk[b]
			}
		}
	}
	for k := nb - 1; k >= 0; k-- {
		s := z[k][nb]
		for b := k + 1; b < nb; b++ {
			s -= z[k][b] * p.I[b]
		}
		p.I[k] = s / z[k][k]
	}
	q := make([]complex128, n)
	for t := range q {
		q[t] = p.I[t]
		if t+1 < nb {
			q[t] -= p.I[t+1]
		}
		q[t] /= complex(0, w)
	}
	for t, pos := range c.Pos {
		for b := range q {
			p.V[pos] += complex(pt(t, b), 0) * q[b]
		}
	}
	c.finish(p)
	return p, nil
}

// finish derives the turn currents and charges and the power books.
func (c *Coil) finish(p *Phasors) {
	n := c.N()
	p.J = c.turnCurrents(p.I)
	p.Q = make([]complex128, n)
	for i := range p.Q {
		for j := range p.V {
			p.Q[i] += complex(c.C[i][j], 0) * p.V[j]
		}
	}
	in, heat := real(p.I[0])/2, 0.5*SourceOhms*sq(cmplx.Abs(p.I[0]))
	for t, r := range c.branchOhms(c.Ohms(p.F)) {
		heat += 0.5 * r * sq(cmplx.Abs(p.I[t]))
	}
	if c.Load > 0 {
		p.PLoad = 0.5 * c.Load * sq(cmplx.Abs(p.I[n]))
	}
	p.PIn, p.Heat = in, heat
	p.Mismatch = (in - heat - p.PLoad) / in
}

func (c *Coil) branchOhms(ohms float64) []float64 {
	r := make([]float64, c.Branches())
	for i := range r {
		if i < c.N() {
			r[i] = ohms * math.Pi * c.R[c.Pos[i]]
		}
		if i > 0 {
			r[i] += ohms * math.Pi * c.R[c.Pos[i-1]]
		}
	}
	return r
}

// turnCurrents averages the branch currents at the two ends of each turn.
func (c *Coil) turnCurrents(i []complex128) []complex128 {
	j := make([]complex128, c.N())
	for t, pos := range c.Pos {
		s := i[t]
		if t+1 < len(i) {
			s += i[t+1]
		}
		j[pos] = s / 2
	}
	return j
}

// Gain is |V| of the open end over the source EMF.
func (c *Coil) Gain(p *Phasors) float64 { return cmplx.Abs(p.V[c.Pos[c.N()-1]] / p.Vs) }

// SurfaceField is the field at the surface of turn i carrying charge q [V/m].
func (c *Coil) SurfaceField(i int, q float64) float64 {
	return math.Abs(q) / (2 * math.Pi * c.R[i] * 2 * math.Pi * em.Eps0 * c.A)
}

// CoronaField is Peek's inception field for parallel wires at sea level,
// E = 3 MV/m·m·(1 + 0.301/√(a/cm)), with a declared surface factor
// m = 0.9 for used wire (F. W. Peek, Dielectric Phenomena in High Voltage
// Engineering, 1929). Measured at power frequency.
func CoronaField(a float64) float64 { return 3e6 * 0.9 * (1 + 0.301/math.Sqrt(a*100)) }

func sq(x float64) float64 { return x * x }

func square(n int) [][]float64 {
	m := make([][]float64, n)
	for i := range m {
		m[i] = make([]float64, n)
	}
	return m
}

// invert is Gauss–Jordan elimination with partial pivoting.
func invert(a [][]float64) [][]float64 {
	n := len(a)
	w := make([][]float64, n)
	for i := range w {
		w[i] = make([]float64, 2*n)
		copy(w[i], a[i])
		w[i][n+i] = 1
	}
	for k := 0; k < n; k++ {
		p := k
		for i := k + 1; i < n; i++ {
			if math.Abs(w[i][k]) > math.Abs(w[p][k]) {
				p = i
			}
		}
		w[k], w[p] = w[p], w[k]
		d := w[k][k]
		for j := range w[k] {
			w[k][j] /= d
		}
		for i := range w {
			if f := w[i][k]; i != k && f != 0 {
				for j := k; j < 2*n; j++ {
					w[i][j] -= f * w[k][j]
				}
			}
		}
	}
	for i := range w {
		w[i] = w[i][n:]
	}
	return w
}
