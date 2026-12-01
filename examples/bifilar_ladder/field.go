// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"os"
	"path/filepath"
	"strings"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/em"
)

// WaveFractions are the drive frequencies of the field pictures: the
// frequencies at which the coil's whole wire (both strands) is 1/4, 1/2
// and 3/4 of a free-space wavelength, f = q·c/ℓ.
var WaveFractions = []struct {
	Label string
	Q     float64
}{{"quarter", 0.25}, {"half", 0.5}, {"three_quarter", 0.75}}

// writeFieldSources solves the base-driven, top-open coil (1 V at a0) at
// each wave fraction and writes, for the field picture, every turn's current
// phasor and every node's charge phasor with the ring each sits on. A node's
// charge is the sum of C·(V_n − V_m) over the capacitors at it (ground
// capacitors have V_m = 0). The grounded surroundings carry the opposite
// of each ground capacitor's charge, −C_g·V, written as kind G on the facing
// surface: the can wall at r = 2R (tube) or the plane PlaneGap below the
// base (cone, spiral), at the node's z or r, as the circuit's sheet model.
func writeFieldSources(dir string, l *Ladder, tag string) error {
	nt := 2 * l.N
	var s strings.Builder
	s.WriteString("fraction,f_Hz,kind,index,r_m,z_m,re,im\n")
	for _, wf := range WaveFractions {
		f := wf.Q * em.SpeedOfLight / l.WireLength()
		ckt, err := l.Build(f, false)
		if err != nil {
			return err
		}
		res, err := analysis.AC(ckt, analysis.ACSpec{Variation: "lin", Points: 1, FStart: f, FStop: f}, analysis.Options{})
		if err != nil {
			return err
		}
		v := make([]complex128, nt+1)
		for k := range v {
			x, ok := res.NodeVoltage(l.node(k))
			if !ok {
				return fmt.Errorf("no node %s", l.node(k))
			}
			v[k] = x[0]
		}
		for t := 0; t < nt; t++ {
			i, ok := res.ElementCurrent(l.turnName(t))
			if !ok {
				return fmt.Errorf("no current %s", l.turnName(t))
			}
			p := l.Pos[t]
			fmt.Fprintf(&s, "%s,%.6g,I,%d,%.6g,%.6g,%.6g,%.6g\n", wf.Label, f, t, l.G.R[p], l.G.Z[p], real(i[0]), imag(i[0]))
		}
		q := make([]complex128, nt+1)
		for k := range q {
			q[k] = complex(l.CNode[k], 0) * v[k]
		}
		for e, c := range l.CPair {
			d := complex(c, 0) * (v[e[0]] - v[e[1]])
			q[e[0]] += d
			q[e[1]] -= d
		}
		for k := 0; k <= nt; k++ {
			// The node sits where turn k−1 ends and turn k begins.
			var r, z float64
			switch {
			case k == 0:
				r, z = l.G.R[l.Pos[0]], l.G.Z[l.Pos[0]]
			case k == nt:
				r, z = l.G.R[l.Pos[nt-1]], l.G.Z[l.Pos[nt-1]]
			default:
				a, b := l.Pos[k-1], l.Pos[k]
				r, z = (l.G.R[a]+l.G.R[b])/2, (l.G.Z[a]+l.G.Z[b])/2
			}
			fmt.Fprintf(&s, "%s,%.6g,Q,%d,%.6g,%.6g,%.6g,%.6g\n", wf.Label, f, k, r, z, real(q[k]), imag(q[k]))
			g := -complex(l.CNode[k], 0) * v[k]
			gr, gz := r, -PlaneGap
			if l.G.Name == "tube" {
				gr, gz = 2*R0, z
			}
			fmt.Fprintf(&s, "%s,%.6g,G,%d,%.6g,%.6g,%.6g,%.6g\n", wf.Label, f, k, gr, gz, real(g), imag(g))
		}
	}
	return os.WriteFile(filepath.Join(dir, "field_"+tag+"_bifilar.csv"), []byte(s.String()), 0o644)
}

// writeNetwork writes the ladder's element matrices for the mode solver of
// viz/modes.py: the turn inductance matrix, the node capacitance matrix
// (Maxwell form: diagonal = everything at the node, off-diagonal = −C
// between nodes), every turn's and node's ring position, and the strand
// of each turn.
func writeNetwork(dir string, l *Ladder, tag string) error {
	nt := 2 * l.N
	var s strings.Builder
	fmt.Fprintf(&s, "{\"turns\": %d, \"wire_m\": %.9g,\n\"L\": [", nt, l.WireLength())
	for i := 0; i < nt; i++ {
		if i > 0 {
			s.WriteString(",")
		}
		s.WriteString("[")
		for j := 0; j < nt; j++ {
			if j > 0 {
				s.WriteString(",")
			}
			fmt.Fprintf(&s, "%.9g", l.L[i][j])
		}
		s.WriteString("]")
	}
	c := make([][]float64, nt+1)
	for k := range c {
		c[k] = make([]float64, nt+1)
		c[k][k] = l.CNode[k]
	}
	for e, v := range l.CPair {
		c[e[0]][e[0]] += v
		c[e[1]][e[1]] += v
		c[e[0]][e[1]] -= v
		c[e[1]][e[0]] -= v
	}
	s.WriteString("],\n\"C\": [")
	for i := range c {
		if i > 0 {
			s.WriteString(",")
		}
		s.WriteString("[")
		for j := range c[i] {
			if j > 0 {
				s.WriteString(",")
			}
			fmt.Fprintf(&s, "%.9g", c[i][j])
		}
		s.WriteString("]")
	}
	s.WriteString("],\n\"turn_rz\": [")
	for t := 0; t < nt; t++ {
		if t > 0 {
			s.WriteString(",")
		}
		p := l.Pos[t]
		fmt.Fprintf(&s, "[%.9g,%.9g]", l.G.R[p], l.G.Z[p])
	}
	s.WriteString("],\n\"node_rz\": [")
	for k := 0; k <= nt; k++ {
		var r, z float64
		switch {
		case k == 0:
			r, z = l.G.R[l.Pos[0]], l.G.Z[l.Pos[0]]
		case k == nt:
			r, z = l.G.R[l.Pos[nt-1]], l.G.Z[l.Pos[nt-1]]
		default:
			a, b := l.Pos[k-1], l.Pos[k]
			r, z = (l.G.R[a]+l.G.R[b])/2, (l.G.Z[a]+l.G.Z[b])/2
		}
		if k > 0 {
			s.WriteString(",")
		}
		fmt.Fprintf(&s, "[%.9g,%.9g]", r, z)
	}
	gr, gz := "\"plane\"", PlaneGap
	if l.G.Name == "tube" {
		gr, gz = "\"can\"", 2*R0
	}
	fmt.Fprintf(&s, "],\n\"ground\": %s, \"ground_at\": %.9g, \"cnode\": [", gr, gz)
	for k, v := range l.CNode {
		if k > 0 {
			s.WriteString(",")
		}
		fmt.Fprintf(&s, "%.9g", v)
	}
	s.WriteString("]}\n")
	return os.WriteFile(filepath.Join(dir, "network_"+tag+"_bifilar.json"), []byte(s.String()), 0o644)
}
