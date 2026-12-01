// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package em

import (
	"errors"
	"fmt"
	"math"
)

// Transmission-line matrix (TLM) field solver, CLAUDE.md §3a.1 item 8 and
// §3g step 3: the modern numerical form of Kron's 1944 field network
// (G. Kron, Proc. IRE 32, 289, 1944; P. B. Johns, R. L. Beurle, Proc. IEE
// 118, 1203, 1971; P. B. Johns, "A symmetrical condensed node for the TLM
// method," IEEE Trans. MTT 35, 370, 1987; P. Russer, "The Transmission
// Line Matrix Method", TU München, §§ III–VI, copy in reference/).
//
// Space is a lattice of cubic cells of edge D. At the centre of each cell
// sits a symmetrical condensed node (SCN): twelve link lines of impedance
// η₀ leave it, two field polarizations through each of the six faces. A
// port is named (a, b, s): voltage polarized along axis a, on the face of
// axis b (b ≠ a), negative (s = 0) or positive (s = 1) side. Every time step
// Δt = D/(2c) the incident pulses scatter at the node and the reflected
// pulses move to the neighbouring node's facing port.
//
// Scattering, in the field-based form (Johns 1987; V. Trenkic, C.
// Christopoulos, T. M. Benson, IEEE Trans. MTT 43, 2223, 1995). For each
// axis a the shunt (electric) node voltage is
//
//	V_a = 2(Σ_{4 ports polarized a} V_i + Ŷ·V_s,a) / (4 + Ŷ + Ĝ)
//
// with an open-circuit permittivity stub Ŷ = 4(εr − 1) (incident V_s,a) and
// a loss stub Ĝ = σ·D·η₀. For each cyclic triple (a, b, c) the series
// (magnetic) loop voltage is
//
//	I_c = (−V_i(a,b,0) + V_i(a,b,1) + V_i(b,a,0) − V_i(b,a,1)) / 2
//
// and the reflected pulses are
//
//	V_r(a,b,0) = V_a + I_c − V_i(a,b,1)    V_r(a,b,1) = V_a − I_c − V_i(a,b,0)
//	V_r(b,a,0) = V_b − I_c − V_i(b,a,1)    V_r(b,a,1) = V_b + I_c − V_i(b,a,0)
//	V_r(stub a) = V_a − V_s,a
//
// The node fields are E_a = V_a/D and H_c = I_c/(η₀D). Without loss the
// scattering is orthogonal, so Σ V² over all lines (stubs weighted by Ŷ) is
// conserved; with loss the node gives up exactly Ĝ·Σ_a V_a² per step to the
// stub (tested in tlm_test.go).
//
// Energy. A pulse V on a link line holds V²·Δt/η₀ (a uniform static E field
// with every port at E·D/2 gives ½ε₀E²D³ per cell, as it must), a stub pulse
// Ŷ·V²·Δt/η₀, so the field energy at the incident instant is
//
//	W = Δt/η₀ · (Σ_ports V_i² + Σ_stubs Ŷ·V_s²)
//
// and step by step W^{n+1} − W^n = SourceWork − MaterialLoss − Absorbed
// exactly: heat Ĝ·V_a²·Δt/η₀ in the loss stubs, (1 − ρ²)·V_r²·Δt/η₀ through
// each wall of reflection ρ. Walls (Russer §VI): an electric wall reflects
// with ρ = −1, a magnetic wall with ρ = +1, a matched wall with ρ = 0 (no
// reflection for a wave arriving along the normal; the region's energy that
// crosses it is booked as Absorbed). Walls sit half a cell beyond the outer
// nodes, so a box of N nodes is N·D long (the Yee box of em/fdtd.go with n
// nodes is (n − 1)·D long).
//
// Variables. TLM works in incident and reflected wave amplitudes, not in
// Kron's e = Z·i; FieldAt converts to E and B. Where a TLM region meets a
// circuit or the kron/ network the conversion is explicit, and the power
// through the interface must be the same in both forms (CLAUDE.md §3a.1).
//
// Dispersion. The SCN carries waves along an axis at c and agrees with
// Maxwell to second order in D/λ in other directions. On a TM110 cavity
// with 20 cells across it rings 5.9e-4 below the continuum frequency, Yee's
// scheme on the same box 6.1e-4 below (tlm_test.go): the two solvers are
// independent discretizations that agree to 1.5e-5.

// TLMWall selects the boundary on one face of a TLM region.
type TLMWall int

const (
	// ElectricWall is a perfect conductor (ρ = −1, tangential E = 0).
	ElectricWall TLMWall = iota
	// MagneticWall is a perfect magnetic conductor (ρ = +1, tangential H = 0).
	MagneticWall
	// MatchedWall terminates every link in η₀ (ρ = 0): an absorbing boundary,
	// reflection-free for normal incidence.
	MatchedWall
)

func (w TLMWall) rho() float64 {
	switch w {
	case MagneticWall:
		return 1
	case MatchedWall:
		return 0
	}
	return -1
}

// TLMConfig sets up a TLM region of N[0]×N[1]×N[2] cubic cells of edge D.
type TLMConfig struct {
	N      [3]int
	D      float64    // cell edge [m]
	Origin [3]float64 // corner of the region; node (i, j, k) sits at Origin + (i+½, j+½, k+½)·D
	// Walls on the faces −x, +x, −y, +y, −z, +z (zero value: electric walls).
	Walls [6]TLMWall
	// Material gives relative permittivity (≥ 1) and conductivity [S/m] at a
	// cell centre; nil is vacuum. Permeability is μ₀.
	Material func(x, y, z float64) (epsR, sigma float64)
}

// TLM is a field region of symmetrical condensed nodes being stepped in time.
type TLM struct {
	N      [3]int
	D      float64
	Origin [3]float64
	Dt     float64 // D/(2c)
	Steps  int

	vi, vr [12][]float64 // incident and reflected link pulses per port per node
	vs     [3][]float64  // incident stub pulses (permittivity), when any stub exists
	yStub  []float64     // Ŷ per node
	gStub  []float64     // Ĝ per node
	rho    [6]float64
	led    FieldLedger
	stubs  bool
}

// ErrTLMConfig reports an invalid TLM region.
var ErrTLMConfig = errors.New("em: invalid TLM configuration")

// tlmPort numbers the twelve ports: (a, b, s) → 0…11.
var tlmPort [3][3][2]int

// tlmPorts lists (a, b, s) for each port number.
var tlmPorts [12][3]int

// tlmCyc are the cyclic triples (a, b, c).
var tlmCyc = [3][3]int{{0, 1, 2}, {1, 2, 0}, {2, 0, 1}}

func init() {
	p := 0
	for a := 0; a < 3; a++ {
		for b := 0; b < 3; b++ {
			if b == a {
				continue
			}
			for s := 0; s < 2; s++ {
				tlmPort[a][b][s] = p
				tlmPorts[p] = [3]int{a, b, s}
				p++
			}
		}
	}
}

// NewTLM builds a TLM region with all pulses zero.
func NewTLM(cfg TLMConfig) (*TLM, error) {
	for a := 0; a < 3; a++ {
		if cfg.N[a] < 1 {
			return nil, fmt.Errorf("%w: N[%d] = %d", ErrTLMConfig, a, cfg.N[a])
		}
	}
	if !(cfg.D > 0) || math.IsInf(cfg.D, 0) {
		return nil, fmt.Errorf("%w: D = %g", ErrTLMConfig, cfg.D)
	}
	total := cfg.N[0] * cfg.N[1] * cfg.N[2]
	if total > 1<<26 {
		return nil, fmt.Errorf("%w: %d nodes", ErrTLMConfig, total)
	}
	t := &TLM{N: cfg.N, D: cfg.D, Origin: cfg.Origin, Dt: cfg.D / (2 * SpeedOfLight)}
	for p := 0; p < 12; p++ {
		t.vi[p] = make([]float64, total)
		t.vr[p] = make([]float64, total)
	}
	for f := 0; f < 6; f++ {
		t.rho[f] = cfg.Walls[f].rho()
	}
	t.yStub = make([]float64, total)
	t.gStub = make([]float64, total)
	if cfg.Material != nil {
		for k := 0; k < cfg.N[2]; k++ {
			for j := 0; j < cfg.N[1]; j++ {
				for i := 0; i < cfg.N[0]; i++ {
					x, y, z := t.NodePos(i, j, k)
					er, sg := cfg.Material(x, y, z)
					if !(er >= 1) || !(sg >= 0) || math.IsInf(er, 0) || math.IsInf(sg, 0) {
						return nil, fmt.Errorf("%w: material εr = %g, σ = %g at (%g, %g, %g)", ErrTLMConfig, er, sg, x, y, z)
					}
					n := t.index(i, j, k)
					t.yStub[n] = 4 * (er - 1)
					t.gStub[n] = sg * cfg.D * tlmEta0
					if er != 1 {
						t.stubs = true
					}
				}
			}
		}
	}
	if t.stubs {
		for a := 0; a < 3; a++ {
			t.vs[a] = make([]float64, total)
		}
	}
	return t, nil
}

func (t *TLM) index(i, j, k int) int { return i + t.N[0]*(j+t.N[1]*k) }

// NodePos is the position of node (i, j, k) [m].
func (t *TLM) NodePos(i, j, k int) (x, y, z float64) {
	return t.Origin[0] + (float64(i)+0.5)*t.D, t.Origin[1] + (float64(j)+0.5)*t.D, t.Origin[2] + (float64(k)+0.5)*t.D
}

// Time is the time of the incident pulses [s].
func (t *TLM) Time() float64 { return float64(t.Steps) * t.Dt }

// Ledger is the region's energy account.
func (t *TLM) Ledger() FieldLedger { return t.led }

// Energy is the field energy held by the link lines and stubs [J].
func (t *TLM) Energy() float64 {
	s := 0.0
	for p := 0; p < 12; p++ {
		for _, v := range t.vi[p] {
			s += v * v
		}
	}
	if t.stubs {
		for a := 0; a < 3; a++ {
			for n, v := range t.vs[a] {
				s += t.yStub[n] * v * v
			}
		}
	}
	return s * t.Dt / tlmEta0
}

// SetE sets every node to the field e(x, y, z) with H = 0, as a static
// charge-free state of the lines: each port polarized along a, and the
// stub of a, carries E_a·D/2. It resets the ledger's starting energy.
func (t *TLM) SetE(e func(x, y, z float64) [3]float64) {
	for k := 0; k < t.N[2]; k++ {
		for j := 0; j < t.N[1]; j++ {
			for i := 0; i < t.N[0]; i++ {
				x, y, z := t.NodePos(i, j, k)
				ev := e(x, y, z)
				n := t.index(i, j, k)
				for p := 0; p < 12; p++ {
					t.vi[p][n] = ev[tlmPorts[p][0]] * t.D / 2
				}
				if t.stubs {
					for a := 0; a < 3; a++ {
						t.vs[a][n] = ev[a] * t.D / 2
					}
				}
			}
		}
	}
	w := t.Energy()
	t.led = FieldLedger{W0: w, W: w}
}

// Inject adds v [V] to the incident pulse on port (a, b, s) of node
// (i, j, k): a wave entering through that face. Its work on the field is
// booked as SourceWork (exactly the change in line energy).
func (t *TLM) Inject(i, j, k, a, b, s int, v float64) error {
	if i < 0 || j < 0 || k < 0 || i >= t.N[0] || j >= t.N[1] || k >= t.N[2] ||
		a < 0 || a > 2 || b < 0 || b > 2 || a == b || s < 0 || s > 1 {
		return fmt.Errorf("%w: inject at (%d, %d, %d) port (%d, %d, %d)", ErrTLMConfig, i, j, k, a, b, s)
	}
	n := t.index(i, j, k)
	p := tlmPort[a][b][s]
	old := t.vi[p][n]
	t.vi[p][n] += v
	dw := (t.vi[p][n]*t.vi[p][n] - old*old) * t.Dt / tlmEta0
	t.led.SourceWork += dw
	t.led.W += dw
	return nil
}

// nodeFields returns the shunt voltages V_a and loop voltages I_c of node n.
func (t *TLM) nodeFields(n int) (v, cur [3]float64) {
	for a := 0; a < 3; a++ {
		s := 0.0
		for b := 0; b < 3; b++ {
			if b != a {
				s += t.vi[tlmPort[a][b][0]][n] + t.vi[tlmPort[a][b][1]][n]
			}
		}
		y := t.yStub[n]
		if t.stubs {
			s += y * t.vs[a][n]
		}
		v[a] = 2 * s / (4 + y + t.gStub[n])
	}
	for _, q := range tlmCyc {
		a, b, c := q[0], q[1], q[2]
		cur[c] = (-t.vi[tlmPort[a][b][0]][n] + t.vi[tlmPort[a][b][1]][n] +
			t.vi[tlmPort[b][a][0]][n] - t.vi[tlmPort[b][a][1]][n]) / 2
	}
	return v, cur
}

// Step scatters at every node and moves the reflected pulses to their
// neighbours (or back from the walls).
func (t *TLM) Step() {
	total := len(t.vi[0])
	loss := 0.0
	for n := 0; n < total; n++ {
		v, cur := t.nodeFields(n)
		for _, q := range tlmCyc {
			a, b, c := q[0], q[1], q[2]
			t.vr[tlmPort[a][b][0]][n] = v[a] + cur[c] - t.vi[tlmPort[a][b][1]][n]
			t.vr[tlmPort[a][b][1]][n] = v[a] - cur[c] - t.vi[tlmPort[a][b][0]][n]
			t.vr[tlmPort[b][a][0]][n] = v[b] - cur[c] - t.vi[tlmPort[b][a][1]][n]
			t.vr[tlmPort[b][a][1]][n] = v[b] + cur[c] - t.vi[tlmPort[b][a][0]][n]
		}
		if t.stubs {
			for a := 0; a < 3; a++ {
				t.vs[a][n] = v[a] - t.vs[a][n] // reflected, and back at the node next step (open stub)
			}
		}
		if g := t.gStub[n]; g != 0 {
			loss += g * (v[0]*v[0] + v[1]*v[1] + v[2]*v[2])
		}
	}
	// Connect: the pulse leaving port (a, b, s) of node n enters port
	// (a, b, 1−s) of the neighbour on side s of axis b.
	absorbed := 0.0
	nx, ny, nz := t.N[0], t.N[1], t.N[2]
	stride := [3]int{1, nx, nx * ny}
	for k := 0; k < nz; k++ {
		for j := 0; j < ny; j++ {
			for i := 0; i < nx; i++ {
				n := i + nx*(j+ny*k)
				c := [3]int{i, j, k}
				for p := 0; p < 12; p++ {
					a, b, s := tlmPorts[p][0], tlmPorts[p][1], tlmPorts[p][2]
					vr := t.vr[p][n]
					if s == 0 && c[b] == 0 || s == 1 && c[b] == t.N[b]-1 {
						r := t.rho[2*b+s]
						t.vi[p][n] = r * vr
						absorbed += (1 - r*r) * vr * vr
						continue
					}
					m := n + stride[b]
					if s == 0 {
						m = n - stride[b]
					}
					t.vi[tlmPort[a][b][1-s]][m] = vr
				}
			}
		}
	}
	k := t.Dt / tlmEta0
	t.led.MaterialLoss += loss * k
	t.led.Absorbed += absorbed * k
	t.led.W = t.Energy()
	t.Steps++
}

// Run steps until Time() ≥ tEnd.
func (t *TLM) Run(tEnd float64) {
	for t.Time() < tEnd-0.5*t.Dt {
		t.Step()
	}
}

// NodeField returns E [V/m] and B [T] at node (i, j, k).
func (t *TLM) NodeField(i, j, k int) (E, B [3]float64) {
	v, cur := t.nodeFields(t.index(i, j, k))
	for a := 0; a < 3; a++ {
		E[a] = v[a] / t.D
		B[a] = Mu0 * cur[a] / (tlmEta0 * t.D)
	}
	return E, B
}

// FieldAt returns E and B at a point, interpolated trilinearly between node
// centres (clamped to the outermost nodes).
func (t *TLM) FieldAt(x, y, z float64) (E, B [3]float64) {
	p := [3]float64{x, y, z}
	var i0 [3]int
	var f [3]float64
	for a := 0; a < 3; a++ {
		u := (p[a]-t.Origin[a])/t.D - 0.5
		if t.N[a] == 1 || u <= 0 {
			i0[a], f[a] = 0, 0
			continue
		}
		if u >= float64(t.N[a]-1) {
			i0[a], f[a] = t.N[a]-2, 1
			continue
		}
		i0[a] = int(u)
		f[a] = u - float64(i0[a])
	}
	for d := 0; d < 8; d++ {
		w := 1.0
		var c [3]int
		for a := 0; a < 3; a++ {
			bit := d >> a & 1
			c[a] = i0[a] + bit
			if bit == 1 {
				w *= f[a]
			} else {
				w *= 1 - f[a]
			}
			if c[a] >= t.N[a] {
				c[a] = t.N[a] - 1
			}
		}
		if w == 0 {
			continue
		}
		e, b := t.NodeField(c[0], c[1], c[2])
		for a := 0; a < 3; a++ {
			E[a] += w * e[a]
			B[a] += w * b[a]
		}
	}
	return E, B
}

// tlmEta0 is the impedance of free space √(μ₀/ε₀), the link-line impedance.
var tlmEta0 = Mu0 * SpeedOfLight
