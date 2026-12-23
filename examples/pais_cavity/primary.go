// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"fmt"
	"math"
	"math/cmplx"
	"time"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
	"github.com/fdamador/kronspice/evo"
)

// The column's primary as a real coil (until now an EMF at the foot): turns
// round the secondary's lowest part, coupled to every section of it, with a
// series capacitor, fed by a full-bridge inverter on the craft's battery. It
// drives the plasma-ball column on the three quartz layers.
//
// Mutual inductances are coaxial circles in free space (the hull's image is
// left out). Copper tube, skin effect times a declared proximity factor.

const (
	busVolts  = 800. // battery [V], declared
	rhoCu     = 1.72e-8
	proximity = 2.  // R_ac over the isolated tube's, declared
	capQ      = 2e3 // series capacitor's Q (film), declared
)

// Primary is the coil round the foot.
type Primary struct {
	Turns  float64
	R      float64 // radius [m]
	Bottom float64 // height above the secondary's foot [m]
	Len    float64 // winding length [m]
	Tube   float64 // tube diameter [m]
}

// PrimaryPoint is the driven column at the design temperature.
type PrimaryPoint struct {
	Lp, Rp, Cp     float64
	KTotal         float64 // √Σ k², the coupling to the whole column
	VSource        float64 // inverter fundamental [V peak]
	Ip             float64 // [A peak]
	VCap, VCoil    float64 // across the capacitor and the coil [V peak]
	Input, Ball    float64 // [W]
	LossPrimary    float64 // coil and capacitor [W]
	Reverse        float64 // largest downward flow above the primary over the mean there
	VTop           float64 // [V peak]
	VFoot          float64 // across the quartz layers [V peak]
	ISec           float64 // greatest secondary current [A peak]
	FlowLo, FlowHi float64 // at mid-height [W]
	Residual       float64 // (input − every R's heat)/input
}

// CraftColumn is the plasma-ball column on the quartz layers.
type CraftColumn struct {
	PlasmaColumn
	CFoot float64
}

// DefaultCraftColumn closes every switch of the three layers.
func DefaultCraftColumn() CraftColumn {
	return CraftColumn{DefaultPlasmaColumn(), DefaultLayeredColumn().CFloor(LayerSetting{})}
}

// density of secondary turns [1/m] at height z.
func (c CraftColumn) density() (below, above float64) {
	return c.Turns / c.Len, c.above().Turns / c.Len
}

// SecondaryTurns counts the whole winding.
func (c CraftColumn) SecondaryTurns() float64 {
	b, a := c.density()
	return b*c.Deck + a*(c.Len-c.Deck)
}

func (p Primary) resistance(f float64) float64 {
	d := math.Sqrt(rhoCu / (math.Pi * f * pcMu0))
	return proximity * rhoCu * p.Turns * 2 * math.Pi * p.R / (math.Pi * p.Tube * d)
}

// circuit builds the driven column for a 1 V source.
func (c CraftColumn) circuit(p Primary) (*circuit.Circuit, PrimaryPoint, error) {
	var q PrimaryPoint
	l1, c1, _, _ := c.Line()
	l2, c2, _, _ := c.above().Line()
	n1, n2 := c.density()
	dz := c.Len / float64(c.N)
	f := c.Ball.F
	w := 2 * math.Pi * f
	q.Lp = em.Nagaoka(p.R, p.Len, p.Turns)
	q.Rp = p.resistance(f)
	nd := func(k int) string { return fmt.Sprintf("n%d", k) }
	b := circuit.NewBuilder("Primary, Tesla column, plasma ball")
	b.Add(circuit.Element{Name: "V1", Kind: circuit.VoltageSource, ACMag: 1}, "e", "0")
	b.Inductor("LP", "p2", "0", q.Lp)
	b.Resistor("RPR", "p1", "p2", q.Rp)
	b.Capacitor("CB", nd(0), "0", c.CFoot)
	b.Resistor("RB", nd(0), "0", 1e9)
	const np = 24
	for k := range c.N {
		l, cc, n := l1, c1, n1
		z := (float64(k) + 0.5) * dz
		if z > c.Deck {
			l, cc, n = l2, c2, n2
		}
		m := fmt.Sprintf("m%d", k)
		b.Resistor(fmt.Sprintf("R%d", k), nd(k), m, w*l/c.Q*dz)
		b.Inductor(fmt.Sprintf("L%d", k), m, nd(k+1), l*dz)
		b.Capacitor(fmt.Sprintf("CA%d", k), nd(k), "0", cc*dz/2)
		b.Capacitor(fmt.Sprintf("CC%d", k), nd(k+1), "0", cc*dz/2)
		mk := 0.
		for i := range np {
			zp := p.Bottom + (float64(i)+0.5)*p.Len/np
			mk += p.Turns / np * n * dz * em.MutualCircles(p.R, c.A, zp-z)
		}
		kk := mk / math.Sqrt(q.Lp*l*dz)
		q.KTotal += kk * kk
		b.Mutual(fmt.Sprintf("K%d", k), "LP", fmt.Sprintf("L%d", k), kk)
	}
	q.KTotal = math.Sqrt(q.KTotal)
	if q.KTotal >= 1 {
		return nil, q, fmt.Errorf("primary couples beyond unity: %g", q.KTotal)
	}
	q.Cp = 1 / (w * w * q.Lp) // retuned by Drive
	top := nd(c.N)
	rc, rp, l := c.Ball.branch(c.Ball.T0)
	b.Capacitor("CT", top, "0", c.Ball.C)
	b.Inductor("LT", top, "t1", l)
	b.Resistor("RT", "t1", "t2", rc)
	b.Resistor("RP", "t2", "0", rp)
	b.Resistor("RCP", "e", "e1", 1/(w*q.Cp*capQ))
	b.Capacitor("CP", "e1", "p1", q.Cp)
	ck, err := b.Build()
	return ck, q, err
}

// Drive solves the column with the primary for the ball's design power.
func (c CraftColumn) Drive(p Primary) (PrimaryPoint, error) {
	ck, q, err := c.circuit(p)
	if err != nil {
		return q, err
	}
	f := c.Ball.F
	w := 2 * math.Pi * f
	solve := func() (func(string) complex128, func(string) complex128, error) {
		r, err := analysis.AC(ck, analysis.ACSpec{Variation: "lin", Points: 1, FStart: f, FStop: f}, analysis.Options{})
		if err != nil {
			return nil, nil, err
		}
		return func(n string) complex128 { x, _ := r.NodeVoltage(n); return x[0] },
			func(n string) complex128 { x, _ := r.ElementCurrent(n); return x[0] }, nil
	}
	v, i, err := solve()
	if err != nil {
		return q, err
	}
	// the source's reactance, cancelled by the series capacitor
	x := imag(1 / i("RPR"))
	q.Cp = 1 / (w * (1/(w*q.Cp) + x))
	for k := range ck.Elements {
		switch ck.Elements[k].Name {
		case "CP":
			ck.Elements[k].Value = q.Cp
		case "RCP":
			ck.Elements[k].Value = 1 / (w * q.Cp * capQ)
		}
	}
	if v, i, err = solve(); err != nil {
		return q, err
	}
	_, rp, _ := c.Ball.branch(c.Ball.T0)
	ball1 := math.Pow(cmplx.Abs(i("RP")), 2) * rp / 2
	s := math.Sqrt(c.Ball.Power * rp / (rp + real2(c)) / ball1) // source volts for the design ball power
	q.VSource = s
	ip := i("RPR")
	q.Ip = s * cmplx.Abs(ip)
	q.VCap = q.Ip / (w * q.Cp)
	q.VCoil = s * cmplx.Abs(v("p2"))
	q.Input = s * s * real(ip) / 2
	q.Ball = s * s * ball1
	q.LossPrimary = q.Ip * q.Ip * (q.Rp + 1/(w*q.Cp*capQ)) / 2
	heat := 0.
	for _, e := range ck.Elements {
		if e.Kind == circuit.Resistor {
			heat += s * s * math.Pow(cmplx.Abs(i(e.Name)), 2) * e.Value / 2
		}
	}
	q.Residual = (q.Input - heat) / q.Input
	q.VTop = s * cmplx.Abs(v(fmt.Sprintf("n%d", c.N)))
	q.VFoot = s * cmplx.Abs(v("n0"))
	dz := c.Len / float64(c.N)
	for k := range c.N {
		vk, ik := (v(fmt.Sprintf("n%d", k))+v(fmt.Sprintf("n%d", k+1)))/2, i(fmt.Sprintf("L%d", k))
		mean, sw := s*s*real(vk*cmplx.Conj(ik))/2, s*s*cmplx.Abs(vk*ik)/2
		q.ISec = math.Max(q.ISec, s*cmplx.Abs(ik))
		if float64(k)*dz > p.Bottom+p.Len+c.A {
			q.Reverse = math.Max(q.Reverse, (sw-mean)/mean)
		}
		if k == c.N/2 {
			q.FlowLo, q.FlowHi = mean-sw, mean+sw
		}
	}
	return q, nil
}

func real2(c CraftColumn) float64 { rc, _, _ := c.Ball.branch(c.Ball.T0); return rc }

var primarySpace = evo.Space{
	{Name: "turns", Min: 3, Max: 200, Integer: true},
	{Name: "radius_m", Min: 0.3, Max: 0.7},
	{Name: "bottom_m", Min: 0.01, Max: 0.5},
	{Name: "length_m", Min: 0.05, Max: 1.2},
	{Name: "tube_m", Min: 2e-3, Max: 20e-3},
}

func primaryFrom(x []float64) Primary { return Primary{x[0], x[1], x[2], x[3], x[4]} }

// EvolvePrimary minimizes primary loss plus a tenth of a watt per capacitor
// volt (a high-voltage capacitor is bulky), within the inverter's voltage, the
// space above the floor and one-way flow above the primary.
func (c CraftColumn) EvolvePrimary(pop, gens int, seed uint64) (Primary, PrimaryPoint, error) {
	measure := func(e *evo.Eval) (PrimaryPoint, error) {
		r, err := e.Memo("drive", func() (any, error) { return c.Drive(primaryFrom(e.Values)) })
		if err != nil {
			return PrimaryPoint{}, err
		}
		return r.(PrimaryPoint), nil
	}
	ob := func(name string, w float64, f func(p Primary, q PrimaryPoint) float64) evo.Objective {
		return evo.Objective{Name: name, Weight: w, Eval: func(e *evo.Eval) (float64, error) {
			q, err := measure(e)
			if err != nil {
				return 0, err
			}
			return f(primaryFrom(e.Values), q), nil
		}}
	}
	over := func(x float64) float64 { return math.Max(0, x) }
	prob := evo.Problem{Space: primarySpace,
		Build: func(x []float64) (*circuit.Circuit, error) {
			ck, _, err := c.circuit(primaryFrom(x))
			return ck, err
		},
		Objectives: []evo.Objective{
			ob("primary loss [kW] + 0.1 W/V", 1, func(_ Primary, q PrimaryPoint) float64 { return q.LossPrimary/1e3 + q.VCap/1e4 }),
			ob("inverter over its bus", 100, func(_ Primary, q PrimaryPoint) float64 { return over(q.VSource/(4/math.Pi*busVolts) - 1) }),
			ob("above the deck's clearance", 100, func(p Primary, _ PrimaryPoint) float64 { return over(p.Bottom + p.Len - 1.4) }),
			ob("turns do not fit (pitch below 1.4 tubes)", 100, func(p Primary, _ PrimaryPoint) float64 { return over(1.4*p.Tube*p.Turns/p.Len - 1) }),
			ob("flow reverses above the primary", 100, func(_ Primary, q PrimaryPoint) float64 { return over(q.Reverse - 0.05) }),
		}}
	st, err := evo.Run(context.Background(), prob, evo.Options{Population: pop, Generations: gens, Seed: seed, Sigma: 0.15, Timeout: 60 * time.Second}, nil, nil)
	if err != nil {
		return Primary{}, PrimaryPoint{}, err
	}
	p := primaryFrom(st.Best.Values)
	q, err := c.Drive(p)
	return p, q, err
}
