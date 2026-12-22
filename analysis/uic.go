// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package analysis

import (
	"errors"
	"fmt"
	"math"

	"github.com/fdamador/kronspice/device"
	"github.com/fdamador/kronspice/solver"
)

// ErrInconsistentIC reports capacitors around a loop whose initial voltages
// do not sum to zero, found when the UIC point is imposed exactly.
var ErrInconsistentIC = errors.New("analysis: inconsistent capacitor initial conditions around a loop")

// The UIC starting point is first solved with every capacitor pinned to its
// initial voltage by a 1e9 S Norton conductance (device.uicConductance).
// When a cluster of capacitors reaches ground only through a weak path —
// series capacitors fed through chokes (open at the UIC point, where they
// carry their initial current) with a 100 kΩ return — the cluster's
// common-mode voltage is set by that path alone, and its pivot, about
// 1e-5 S against a 1e9 S column, is below the solvers' singularity test
// (n·1e-14 of the column). The matrix is singular to working precision,
// and the common mode would carry ~1 % error even if it were accepted.
//
// uicMerged solves the same point with each pin imposed exactly: the two
// terminals of a pinned capacitor become one supernode, x_b = x_a − v (a
// change of reference frame, Kron 1939 Ch. IV; the supernode's KCL is the
// sum of its nodes' rows, the cut-set equation that eliminates the
// capacitor's unknown current). Only the conditioning changes; the solution
// is the limit of the pinned one as the pin conductance grows. A pin whose
// terminals are already joined by earlier pins (a capacitor loop) is
// dropped if its voltage agrees with theirs and reported as
// ErrInconsistentIC if it does not.
//
// A cluster can also have no DC path to ground at all at the UIC point:
// Meyer's cell between two chokes, which are open there (they carry their
// initial current), or machine windings between current-carrying coils.
// Its common-mode voltage is then undefined until the first step's
// companion models fix it. Nothing integrates the UIC point (tran.go), so
// a gauge suffices: if the exact solve is still singular it is repeated
// with a shunt of 1e-9 of each node row's largest stamp from every node to
// ground, which sets a floating cluster's weighted mean voltage to zero and
// moves a determined node by about 1e-9 of its voltage. This replaces the
// 1 GΩ reference resistors that UIC circuits otherwise need.
//
// It runs only after the pinned solve has failed as singular, so every
// circuit that started before starts bit-identically.
func (s *Sim) uicMerged(o *Options) error {
	n := len(s.rhs)
	gnd := n // union-find index of ground
	parent := make([]int, n+1)
	off := make([]float64, n+1) // x_k = x_parent(k) + off[k]
	for i := range parent {
		parent[i] = i
	}
	var find func(k int) (int, float64)
	find = func(k int) (int, float64) {
		if parent[k] == k {
			return k, 0
		}
		r, o := find(parent[k])
		parent[k], off[k] = r, off[k]+o
		return r, off[k]
	}
	idx := func(u int) int {
		if u < 0 {
			return gnd
		}
		return u
	}

	skip := make([]bool, len(s.devs)) // pins imposed exactly: not loaded
	for i, d := range s.devs {
		p, ok := d.(device.UICPinner)
		if !ok {
			continue
		}
		a, b, v, ok := p.UICPin()
		if !ok {
			continue
		}
		ra, oa := find(idx(a))
		rb, ob := find(idx(b))
		// x_a − x_b = v  ⇔  x_ra + oa − x_rb − ob = v.
		if ra == rb {
			if e := oa - ob - v; math.Abs(e) > 1e-9*math.Max(1, math.Abs(v)) {
				return fmt.Errorf("%w: %s at %g V differs by %g V", ErrInconsistentIC, d.Name(), v, e)
			}
			skip[i] = true
			continue
		}
		if ra == gnd { // keep ground as a root
			parent[rb], off[rb] = ra, oa-v-ob
		} else {
			parent[ra], off[ra] = rb, v+ob-oa
		}
		skip[i] = true
	}

	// root[k]: the reduced unknown that carries x_k (−1 for ground), and
	// shift[k]: its offset.
	root := make([]int, n)
	shift := make([]float64, n)
	for k := 0; k < n; k++ {
		r, o := find(k)
		if r == gnd {
			r = -1
		}
		root[k], shift[k] = r, o
	}

	m, err := solver.NewMatrix(n, solver.Auto)
	if err != nil {
		return err
	}
	full := make([]float64, n) // devices' RHS in the full frame
	red := make([]float64, n)  // folded RHS
	y := make([]float64, n)
	scale := make([]float64, n)
	st := &mergeStamper{m: m, root: root, shift: shift, rhs: red, scale: scale}

	x0 := append([]float64(nil), s.x...)
	jct := s.lc.InitJct
	err = s.newtonMerged(o, st, skip, full, y, false)
	if errors.Is(err, solver.ErrSingularMatrix) {
		copy(s.x, x0)
		s.lc.InitJct = jct
		err = s.newtonMerged(o, st, skip, full, y, true)
	}
	return err
}

// newtonMerged is Newton's iteration on the supernode frame of uicMerged,
// with the gauge shunts when gauge is set.
func (s *Sim) newtonMerged(o *Options, st *mergeStamper, skip []bool, full, y []float64, gauge bool) error {
	m, red, root, shift, scale := st.m, st.rhs, st.root, st.shift, st.scale
	n := len(full)
	null := device.LoadContext{M: nullStamper{}, RHS: make([]float64, n), Mode: device.ModeUICInit}
	lc := s.lc
	lc.M, lc.RHS = st, full
	for it := 0; it < o.ITL1; it++ {
		if err := o.interrupted(); err != nil {
			return err
		}
		copy(s.xOld, s.x)
		m.Clear()
		for i := range full {
			full[i], red[i], scale[i] = 0, 0, 0
		}
		lc.X, lc.InitJct = s.xOld, s.lc.InitJct
		for i, d := range s.devs {
			c := &lc
			if skip[i] {
				c = &null // keeps the device's own Load bookkeeping
			}
			if err := d.Load(c); err != nil {
				return fmt.Errorf("load %s: %w", d.Name(), err)
			}
		}
		for k, v := range full {
			if r := root[k]; r >= 0 {
				red[r] += v
			}
		}
		for k, r := range root {
			switch {
			case r != k: // eliminated: an empty row and column
				m.Add(k, k, 1)
				red[k] = 0
			case gauge && s.isV[k]:
				m.Add(k, k, 1e-9*math.Max(scale[k], 1e-12))
			}
		}
		if err := m.Solve(red, y); err != nil {
			return err
		}
		for k, r := range root {
			x := shift[k]
			if r >= 0 {
				x += y[r]
			}
			s.x[k] = x
		}
		if len(s.nonlin) == 0 {
			return nil
		}
		if s.lc.InitJct {
			s.lc.InitJct = false
			continue
		}
		if s.converged(o) {
			return nil
		}
	}
	return fmt.Errorf("%w after %d iterations", ErrNoConvergence, o.ITL1)
}

// mergeStamper folds stamps of the full system A·x = b into the supernode
// frame x = T·y + shift: entry (i, j) goes to (root i, root j), and its
// shift term −A_ij·shift_j to the folded RHS of row root i.
type mergeStamper struct {
	m     solver.Matrix
	root  []int
	shift []float64
	rhs   []float64
	scale []float64 // largest |stamp| per reduced row (the gauge's scale)
}

func (s *mergeStamper) Add(i, j int, v float64) {
	if i < 0 || j < 0 || i >= len(s.root) || j >= len(s.root) {
		return
	}
	ri := s.root[i]
	if ri < 0 {
		return // ground's KCL row
	}
	if rj := s.root[j]; rj >= 0 {
		s.m.Add(ri, rj, v)
	}
	if a := math.Abs(v); a > s.scale[ri] {
		s.scale[ri] = a
	}
	s.rhs[ri] -= v * s.shift[j]
}

type nullStamper struct{}

func (nullStamper) Add(int, int, float64) {}
