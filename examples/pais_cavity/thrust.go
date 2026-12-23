// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"encoding/json"
	"fmt"
	"io"
	"math"

	"github.com/fdamador/kronspice/em"
)

// The external electric field that pushes the ship with a given force
// (user request, 2026-12-22): by its charge, qE, and by its magnetic
// charge moving through E, −q_m·v×E/c² (item 7's −εv_m×E term;
// HYPOTHETICAL). The field must come from outside the ship.

// FieldForQE is E = F/q.
func FieldForQE(q float64, f [3]float64) [3]float64 {
	return [3]float64{f[0] / q, f[1] / q, f[2] / q}
}

// FieldForVxE solves −(q_m/c²)·v×E = F for the smallest E, which is
// E = (c²/q_m)·v×F/v². There is no solution for a force along v (this term
// does no work): ok is false unless F ⊥ v.
func FieldForVxE(qm float64, v, f [3]float64) (e [3]float64, ok bool) {
	v2 := v[0]*v[0] + v[1]*v[1] + v[2]*v[2]
	f2 := f[0]*f[0] + f[1]*f[1] + f[2]*f[2]
	fv := f[0]*v[0] + f[1]*v[1] + f[2]*v[2]
	if v2 == 0 || math.Abs(fv) > 1e-12*math.Sqrt(v2*f2) {
		return e, false
	}
	k := c0 * c0 / (qm * v2)
	return [3]float64{k * (v[1]*f[2] - v[2]*f[1]), k * (v[2]*f[0] - v[0]*f[2]), k * (v[0]*f[1] - v[1]*f[0])}, true
}

// Push is one arrow of the diagram: the view is from in front of the ship,
// which flies out of the page (+z here); x right, y up along the disc's axis.
type Push struct {
	Name     string     `json:"name"`
	F        [3]float64 `json:"force_N"`
	EbyQ     [3]float64 `json:"E_for_qE_V_per_m"`
	EbyVxE   [3]float64 `json:"E_for_vxE_V_per_m"`
	CheckQ   float64    `json:"check_qE"`  // |force from em.LorentzTensor − F|/|F|
	CheckVxE float64    `json:"check_vxE"` // the same for the q_m term
}

// Thrust is the diagram's data. Both charges are taken positive.
type Thrust struct {
	Radius, Mass, Volts, Q, QmAm, QmWb, Speed, Force float64
	BforQm                                           float64 // external B for the same force by q_mB [T]
	Pushes                                           []Push
}

// ThrustFields computes the fields for a push of g gravities up, down,
// left and right at speed v out of the page.
func ThrustFields(hy em.Hypothetical, s Ship, g, speed float64) (*Thrust, error) {
	q, qm := math.Abs(s.Q()), math.Abs(s.Qm())
	fm := g * gravity * s.Mass
	t := &Thrust{Radius: s.A, Mass: s.Mass, Volts: math.Abs(s.V), Q: q, QmAm: qm, QmWb: mu0 * qm, Speed: speed, Force: fm, BforQm: fm / qm}
	v := [3]float64{0, 0, speed}
	for _, d := range []struct {
		n string
		u [3]float64
	}{{"up", [3]float64{0, 1, 0}}, {"down", [3]float64{0, -1, 0}}, {"left", [3]float64{-1, 0, 0}}, {"right", [3]float64{1, 0, 0}}} {
		p := Push{Name: d.n, F: [3]float64{fm * d.u[0], fm * d.u[1], fm * d.u[2]}}
		p.EbyQ = FieldForQE(q, p.F)
		e, ok := FieldForVxE(qm, v, p.F)
		if !ok {
			return nil, fmt.Errorf("no field pushes %s at this velocity", d.n)
		}
		p.EbyVxE = e
		miss := func(q, qm float64, e [3]float64) (float64, error) {
			f, _, err := OnShip(hy, q, qm, v, e, [3]float64{})
			return math.Sqrt(math.Pow(f[0]-p.F[0], 2)+math.Pow(f[1]-p.F[1], 2)+math.Pow(f[2]-p.F[2], 2)) / fm, err
		}
		var err error
		if p.CheckQ, err = miss(q, 0, p.EbyQ); err != nil {
			return nil, err
		}
		if p.CheckVxE, err = miss(0, qm, p.EbyVxE); err != nil {
			return nil, err
		}
		t.Pushes = append(t.Pushes, p)
	}
	return t, nil
}

// writeThrust writes the diagram's data as JSON (viz/thrust_diagram.py).
func writeThrust(w io.Writer) error {
	t, err := ThrustFields(em.Hypothetical{MagneticCharge: true}, DefaultShip, 1, 30e3)
	if err != nil {
		return err
	}
	e := json.NewEncoder(w)
	e.SetIndent("", " ")
	return e.Encode(t)
}

// Fields and pull of the Sun at 1 AU. The electric field is the solar
// wind's −v×B seen by a ship at rest in the Sun's frame (400 km/s across
// 5 nT); order-of-magnitude values that change with solar activity.
const (
	solarWindE = 2e-3             // V/m
	solarWindB = 5e-9             // T
	sunGM      = 1.32712440018e20 // m³/s²
	au         = 1.495978707e11   // m
)

// SunPull is the Sun's gravity on the ship at 1 AU [N].
func SunPull(mass float64) float64 { return sunGM * mass / (au * au) }

// CrossoverSpeed is where |q_m|·vE/c² equals |q|E for v ⊥ E: c²|q/q_m|.
func CrossoverSpeed(q, qm float64) float64 { return c0 * c0 * math.Abs(q/qm) }

// SweepRow is one case of the thrust sweep: the external field that gives
// the Sun's pull and 1 g, and the force the solar wind's field gives.
type SweepRow struct {
	Setting            float64 // hull voltage [V] or speed [m/s]
	Sun, G1, SolarWind float64 // V/m, V/m, N
}

// SweepQE sweeps the hull voltage for F = qE (any speed).
func SweepQE(s Ship, volts []float64) []SweepRow {
	var rows []SweepRow
	for _, v := range volts {
		s.V = v
		q := math.Abs(s.Q())
		rows = append(rows, SweepRow{v, SunPull(s.Mass) / q, gravity * s.Mass / q, q * solarWindE})
	}
	return rows
}

// SweepVxE sweeps the speed for |F| = |q_m|·vE/c² with E ⊥ v (HYPOTHETICAL).
func SweepVxE(s Ship, speeds []float64) []SweepRow {
	var rows []SweepRow
	for _, v := range speeds {
		k := math.Abs(s.Qm()) * v / (c0 * c0)
		rows = append(rows, SweepRow{v, SunPull(s.Mass) / k, gravity * s.Mass / k, k * solarWindE})
	}
	return rows
}

// writeSweep prints part 7 of the -dyon run.
func writeSweep(w io.Writer, s Ship) {
	pf := func(f string, a ...any) { fmt.Fprintf(w, f, a...) }
	sun, g1 := SunPull(s.Mass), gravity*s.Mass
	q, qm := s.Q(), math.Abs(s.Qm())
	pf("\n7. Thrust sweep: the external field needed, and what space offers at 1 AU\n")
	pf("  targets: hold against the Sun %.3g N; 1 g %.4g N. Solar wind: E about %.0e V/m, B about %.0e T\n", sun, g1, solarWindE, solarWindB)
	pf("  F = qE, along E, at any speed\n")
	pf("    hull V    rim field V/m   E for Sun V/m   E for 1 g V/m   solar wind gives N\n")
	for _, r := range SweepQE(s, []float64{1e6, 1e7, 1e8}) {
		h := s
		h.V = r.Setting
		pf("    %-8.0e  %-14.3g  %-14.3g  %-14.3g  %.2g\n", r.Setting, h.RimField(), r.Sun, r.G1, r.SolarWind)
	}
	pf("  F = -q_m v×E/c² (hypothetical), across v and across E: steers, does no work\n")
	pf("    v m/s                     E for Sun V/m   E for 1 g V/m   solar wind gives N\n")
	for _, r := range SweepVxE(s, []float64{7.7e3, 3e4, 3e5, 0.1 * c0}) {
		pf("    %-24.3g  %-14.3g  %-14.3g  %.2g\n", r.Setting, r.Sun, r.G1, r.SolarWind)
	}
	pf("    it passes qE (hull at %.0e V) above %.3g m/s\n", math.Abs(s.V), CrossoverSpeed(q, qm))
	pf("  F = q_m B (hypothetical), along B, at any speed: B for the Sun %.3g T, for 1 g %.3g T; the solar wind's field gives %.2g N\n", sun/qm, g1/qm, qm*solarWindB)
	pf("  power drawn from the outside field's source by a 1 g push along the motion at 30 km/s: %.3g W\n", g1*3e4)
	pf("  standard (a real magnet, q_m = 0): only the qE table remains\n")
}
