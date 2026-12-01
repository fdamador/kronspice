// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package kron

import (
	"fmt"
	"math"
	"math/cmplx"

	"github.com/fdamador/kronspice/circuit"
)

// Machines at speed: Kron's reduction of the dynamical equations to
// stationary equivalent circuits, and his frames III and IV.
//
// Source: G. Kron, Equivalent Circuits of Electric Machinery, Wiley 1951,
// Epilogue, pp. 259–265 (HathiTrust scan mdp.39015000477441, printed page
// n = PDF page n + 23).
//
// Frames III and IV (p. 259, eq. 12; p. 260, eq. 13). When several
// machines are interconnected, some reference axes are no longer fixed to
// the iron they describe, and each freely rotating frame adds its own speed
// term: e = Ri + p(Li) + G·i·pθ_r + V·i·pθ_f. With L(θ) of the physical
// (holonomic) windings and a frame i = C(θ)·i′ that may depend on every
// coordinate θ_k, the transformed machine has
//
//	L′   = Cᵀ·L·C
//	G′_k = Cᵀ·(∂L/∂θ_k·C + L·∂C/∂θ_k) + Cᵀ·G_k·C
//
// one speed matrix per coordinate (the second form being the first's
// non-holonomic object V, Kron's "Φ produced by the currents passing
// through the freely rotating reference frame"). MultiFrame computes them
// and checks that L′ and every G′_k are constant (frame II(b) for several
// shafts). The torque on coordinate k is i′ᵀ·G′_k·i′, as for the N element.
//
// The absolute-frequency tensor (eqs. 18–34). In machines where every
// speed matrix is G_k = γ_k·L (eq. 19) with γ_k a rotation tensor,
// skew-symmetric along the d, q axes (eq. 20) and diagonal and imaginary
// along the sequence axes f, b (eq. 21), sinusoidal quantities at supply
// angular frequency ω turn the voltage equation into
//
//	e = R·i + n·jX·i,   n = I − j·Σ_k (pθ_k/ω)·γ_k      (eqs. 28–32)
//
// with X = ωL. Along the sequence axes n is real and diagonal (the slips),
// and dividing by n gives the stationary equivalent circuit
//
//	n⁻¹·e = (n⁻¹·R + jX)·i = Z·i,   T = iᵀ·jX_r·i = iᵀ·B   (eqs. 33–34)
//
// whose resistances and impressed voltages are divided by the slips, the
// R_r/s of the induction motor. MachineAC is the physical-axes impedance
// R + jωL + Σ pθ_k·G_k that the N element's AC model stamps at constant
// speed (device.Machine.LoadAC with L′ = 0), and Absolute builds n and Z.

// ErrNotReducible is returned when a machine has no equivalent circuit of
// Kron's eq. 34 form: a speed matrix is not γ·L with γ diagonal along the
// sequence axes (Epilogue p. 263, "restrictions on the equations").
var ErrNotReducible = fmt.Errorf("%w: no stationary equivalent circuit (G ≠ γ·L with diagonal sequence γ)", ErrUnsupported)

// MultiMachine is a machine whose winding inductances depend on several
// mechanical coordinates (shafts): L(θ⃗) and its derivatives.
type MultiMachine struct {
	// N windings, M coordinates.
	N, M int
	// Inductance fills l = L(θ⃗) and dl[k] = ∂L/∂θ_k.
	Inductance func(theta []float64, l [][]float64, dl [][][]float64)
	// G is an optional constant speed matrix per coordinate (frame II
	// machines given already in a rotating frame); nil entries are zero.
	G [][][]float64
}

// OnShafts places frame-I machines (N elements with L(θ)) on shafts: machine
// i turns with coordinate shaft[i], and its windings follow those of the
// machines before it. The result is the primitive (unconnected) network of
// the group, Kron's first step in Ch. 9.
func OnShafts(specs []*circuit.MachineSpec, shaft []int, shafts int) (*MultiMachine, error) {
	if len(specs) != len(shaft) || shafts < 1 {
		return nil, fmt.Errorf("%w: %d machines, %d shaft indices, %d shafts", ErrDimension, len(specs), len(shaft), shafts)
	}
	off := make([]int, len(specs)+1)
	for i, s := range specs {
		if shaft[i] < 0 || shaft[i] >= shafts {
			return nil, fmt.Errorf("%w: machine %d on shaft %d of %d", ErrDimension, i, shaft[i], shafts)
		}
		off[i+1] = off[i] + s.N
	}
	n := off[len(specs)]
	mm := &MultiMachine{N: n, M: shafts, G: make([][][]float64, shafts)}
	for k := range mm.G {
		mm.G[k] = square(n)
	}
	for i, s := range specs {
		for a := 0; a < s.N; a++ {
			for b := 0; b < s.N; b++ {
				mm.G[shaft[i]][off[i]+a][off[i]+b] += s.G[a][b]
			}
		}
	}
	mm.Inductance = func(theta []float64, l [][]float64, dl [][][]float64) {
		for a := range l {
			for b := range l[a] {
				l[a][b] = 0
				for k := range dl {
					dl[k][a][b] = 0
				}
			}
		}
		for i, s := range specs {
			li, d1 := square(s.N), square(s.N)
			s.Inductance(theta[shaft[i]], li, d1, nil)
			for a := 0; a < s.N; a++ {
				for b := 0; b < s.N; b++ {
					l[off[i]+a][off[i]+b] = li[a][b]
					dl[shaft[i]][off[i]+a][off[i]+b] = d1[a][b]
				}
			}
		}
	}
	return mm, nil
}

// MultiFrameC is a change of axes i = C(θ⃗)·i′ that may depend on every
// coordinate; D(θ⃗)[k] = ∂C/∂θ_k. C is b × b′ (b′ ≤ b: an interconnection
// of windings, Kron's C of Ch. 9, combined with a rotation of axes).
type MultiFrameC struct {
	C func(theta []float64) [][]float64
	D func(theta []float64) [][][]float64
}

// FrameII is a machine in a frame where every inductance is constant: L′
// and one speed matrix per coordinate.
type FrameII struct {
	L [][]float64
	G [][][]float64
}

// MultiFrame transforms m to the frame f (Epilogue eqs. 12–13): L′ = CᵀLC,
// G′_k = Cᵀ(∂_kL·C + L·∂_kC) + CᵀG_kC, checked constant over samples of
// every coordinate. C must have orthonormal columns where it rotates axes;
// a pure interconnection (0, ±1 entries) is also accepted, being power
// invariant in Kron's sense (e′ = Cᵀe).
func MultiFrame(m *MultiMachine, f MultiFrameC) (*FrameII, error) {
	n, nc := m.N, m.M
	const samples = 7
	l := square(n)
	dl := make([][][]float64, nc)
	for k := range dl {
		dl[k] = square(n)
	}
	var out *FrameII
	scale := 0.0
	theta := make([]float64, nc)
	// Samples: a grid of irrational multiples so that no coordinate
	// combination repeats.
	for s := 0; s < samples*nc+3; s++ {
		for k := range theta {
			theta[k] = math.Mod(float64(s+1)*(0.7853981+0.61803398*float64(k)), 2*math.Pi)
		}
		m.Inductance(theta, l, dl)
		c, dc := f.C(theta), f.D(theta)
		if len(c) != n || len(dc) != nc {
			return nil, fmt.Errorf("%w: frame of %d rows and %d derivatives for %d windings, %d coordinates", ErrDimension, len(c), len(dc), n, nc)
		}
		ct := rtranspose(c)
		lp := rmul(ct, rmul(l, c))
		gs := make([][][]float64, nc)
		for k := 0; k < nc; k++ {
			g := rmul(ct, radd(rmul(dl[k], c), rmul(l, dc[k])))
			if m.G != nil && m.G[k] != nil {
				g = radd(g, rmul(ct, rmul(m.G[k], c)))
			}
			gs[k] = g
		}
		for i := range lp {
			for j := range lp[i] {
				scale = math.Max(scale, math.Abs(lp[i][j]))
			}
		}
		if out == nil {
			out = &FrameII{L: lp, G: gs}
			continue
		}
		for i := range lp {
			for j := range lp[i] {
				if math.Abs(lp[i][j]-out.L[i][j]) > 1e-9*scale {
					return nil, fmt.Errorf("%w: in this frame L′ still depends on the coordinates (entry %d,%d)", ErrUnsupported, i+1, j+1)
				}
				for k := range gs {
					if math.Abs(gs[k][i][j]-out.G[k][i][j]) > 1e-9*scale*8 {
						return nil, fmt.Errorf("%w: in this frame G′ of coordinate %d still depends on the coordinates (entry %d,%d)", ErrUnsupported, k+1, i+1, j+1)
					}
				}
			}
		}
	}
	for i := range out.L {
		for j := range out.L[i] {
			if math.Abs(out.L[i][j]) < 1e-14*scale {
				out.L[i][j] = 0
			}
			for k := range out.G {
				if math.Abs(out.G[k][i][j]) < 1e-14*scale {
					out.G[k][i][j] = 0
				}
			}
		}
		for j := i + 1; j < len(out.L); j++ {
			v := 0.5 * (out.L[i][j] + out.L[j][i])
			out.L[i][j], out.L[j][i] = v, v
		}
	}
	return out, nil
}

// PairRotation refers one pair of axes to axes turned by the electrical
// angle φ(θ⃗) = Σ_k P[k]·θ_k: the pair's block of C is R(−φ), as in
// RotorFrame.
type PairRotation struct {
	Pair [2]int
	// P[k] is the electrical angle per radian of coordinate k.
	P []float64
}

// Rotation builds the frame of a set of pair rotations on n axes; every
// other axis is unchanged. Compose(conn, Rotation(…)) puts it after an
// interconnection.
func Rotation(n, coords int, rot []PairRotation) MultiFrameC {
	build := func(theta []float64) ([][]float64, [][][]float64) {
		c := square(n)
		for i := range c {
			c[i][i] = 1
		}
		d := make([][][]float64, coords)
		for k := range d {
			d[k] = square(n)
		}
		for _, r := range rot {
			phi := 0.0
			for k, p := range r.P {
				phi += p * theta[k]
			}
			a := -phi
			co, si := math.Cos(a), math.Sin(a)
			x, y := r.Pair[0], r.Pair[1]
			c[x][x], c[x][y], c[y][x], c[y][y] = co, -si, si, co
			for k, p := range r.P {
				// d/dθ_k of R(a), a = −φ: −p·R′(a).
				d[k][x][x], d[k][x][y], d[k][y][x], d[k][y][y] = p*si, p*co, -p*co, p*si
			}
		}
		return c, d
	}
	return MultiFrameC{
		C: func(t []float64) [][]float64 { c, _ := build(t); return c },
		D: func(t []float64) [][][]float64 { _, d := build(t); return d },
	}
}

// Compose returns the frame i = A·F(θ⃗)·i″: a constant interconnection A
// (Kron's C of Ch. 9, b × b′) followed by the moving frame F on the b′
// interconnected axes.
func Compose(a [][]float64, f MultiFrameC) MultiFrameC {
	return MultiFrameC{
		C: func(t []float64) [][]float64 { return rmul(a, f.C(t)) },
		D: func(t []float64) [][][]float64 {
			d := f.D(t)
			out := make([][][]float64, len(d))
			for k := range d {
				out[k] = rmul(a, d[k])
			}
			return out
		},
	}
}

// MachineAC is the impedance of a frame-II machine at constant speeds
// along its physical axes, Z = R + jωL + Σ_k pθ_k·G_k (Epilogue eq. 18
// with sinusoidal currents at ω), and R a diagonal resistance per axis.
// It is the matrix the N element's AC model stamps at speed.
func MachineAC(m *FrameII, r []float64, omega float64, speeds []float64) ([][]complex128, error) {
	n := len(m.L)
	if len(r) != n || len(speeds) != len(m.G) {
		return nil, fmt.Errorf("%w: %d resistances, %d speeds for %d axes, %d coordinates", ErrDimension, len(r), len(speeds), n, len(m.G))
	}
	z := csquare(n)
	for i := 0; i < n; i++ {
		z[i][i] += complex(r[i], 0)
		for j := 0; j < n; j++ {
			z[i][j] += complex(0, omega*m.L[i][j])
			for k, w := range speeds {
				z[i][j] += complex(w*m.G[k][i][j], 0)
			}
		}
	}
	return z, nil
}

// Torques returns the time-averaged torque on every coordinate for
// sinusoidal currents of phasor amplitude i (peak): ½·Re(iᴴ·G_k·i).
func (m *FrameII) Torques(i []complex128) []float64 {
	out := make([]float64, len(m.G))
	for k, g := range m.G {
		var s complex128
		for a := range i {
			for b := range i {
				s += cmplx.Conj(i[a]) * complex(g[a][b], 0) * i[b]
			}
		}
		out[k] = 0.5 * real(s)
	}
	return out
}

// Sequence is the power-invariant change to sequence axes: every listed
// pair (d, q) becomes (f, b) with i_d = (i_f + i_b)/√2,
// i_q = j(i_f − i_b)/√2 (S unitary, Zₛ = Sᴴ·Z·S); other axes stay. Along
// f, b the rotation tensor [[0, 1], [−1, 0]] of eq. 20 is diagonal,
// diag(j, −j) (eq. 21).
func Sequence(n int, pairs [][2]int) [][]complex128 {
	s := csquare(n)
	for i := range s {
		s[i][i] = 1
	}
	h := complex(1/math.Sqrt2, 0)
	for _, p := range pairs {
		d, q := p[0], p[1]
		s[d][d], s[d][q] = h, h
		s[q][d], s[q][q] = 1i*h, -1i*h
	}
	return s
}

// RotationTensor is γ = G·L⁻¹ (eq. 19).
func RotationTensor(g, l [][]float64) ([][]float64, error) {
	n := len(l)
	inv, err := invert(l)
	if err != nil {
		return nil, err
	}
	out := square(n)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			for k := 0; k < n; k++ {
				out[i][j] += g[i][k] * inv[k][j]
			}
		}
	}
	return out, nil
}

// Equivalent is Kron's stationary equivalent circuit of a machine at speed
// along the sequence axes (eqs. 29, 33, 34).
type Equivalent struct {
	// S is the change to sequence axes, i = S·iₛ.
	S [][]complex128
	// Slip is the diagonal of the absolute-frequency tensor n (real).
	Slip []float64
	// X is ω·L along the sequence axes, Z = n⁻¹R + jX.
	X, Z [][]complex128
}

// Absolute builds the absolute-frequency tensor n = I − jΣ_k ν_k·γ_k with
// ν_k = pθ_k/ω (eq. 29) and the equivalent circuit Z = n⁻¹·R + jX (eq. 34)
// along the sequence axes of the given pairs. It returns ErrNotReducible
// unless every G_k = γ_k·L has a γ_k that is diagonal along those axes, so
// that n is real and diagonal.
func Absolute(m *FrameII, r []float64, omega float64, speeds []float64, pairs [][2]int) (*Equivalent, error) {
	n := len(m.L)
	if len(r) != n || len(speeds) != len(m.G) || omega == 0 {
		return nil, fmt.Errorf("%w: %d resistances, %d speeds, ω = %g", ErrDimension, len(r), len(speeds), omega)
	}
	s := Sequence(n, pairs)
	sh := cconjT(s)
	nt := csquare(n)
	for i := range nt {
		nt[i][i] = 1
	}
	for k, g := range m.G {
		gam, err := RotationTensor(g, m.L)
		if err != nil {
			return nil, err
		}
		nu := complex(speeds[k]/omega, 0)
		for i := 0; i < n; i++ {
			for j := 0; j < n; j++ {
				nt[i][j] -= 1i * nu * complex(gam[i][j], 0)
			}
		}
	}
	ns := cmul(sh, cmul(nt, s))
	eq := &Equivalent{S: s, Slip: make([]float64, n)}
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			v := ns[i][j]
			if i == j {
				if math.Abs(imag(v)) > 1e-9*(1+cmplx.Abs(v)) {
					return nil, ErrNotReducible
				}
				eq.Slip[i] = real(v)
			} else if cmplx.Abs(v) > 1e-9 {
				return nil, ErrNotReducible
			}
		}
	}
	lc := csquare(n)
	for i := range lc {
		for j := range lc[i] {
			lc[i][j] = complex(omega*m.L[i][j], 0)
		}
	}
	eq.X = cmul(sh, cmul(lc, s))
	// R is diagonal and equal on the two axes of each pair, so it is the
	// same along the sequence axes.
	rs := csquare(n)
	for i := range rs {
		rs[i][i] = complex(r[i], 0)
	}
	rs = cmul(sh, cmul(rs, s))
	eq.Z = csquare(n)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			z := 1i * eq.X[i][j]
			if rs[i][j] != 0 {
				if eq.Slip[i] == 0 {
					return nil, fmt.Errorf("%w: axis %d at zero slip carries resistance", ErrNotReducible, i+1)
				}
				z += rs[i][j] / complex(eq.Slip[i], 0)
			}
			eq.Z[i][j] = z
		}
	}
	return eq, nil
}

// ConnectMachine applies a constant connection i = C·i′ (b × b′) to a
// machine spec: every inductance matrix and the speed matrix become
// Cᵀ·X·C. With a frame-II spec and C selecting brush axes it gives a
// commutator machine (Kron 1951 Ch. 7: brushes fixed in space on a
// rotating winding are axes fixed to the stator, so the armature is the
// rotating-frame winding with the brush axis kept).
func ConnectMachine(s *circuit.MachineSpec, c [][]float64) (*circuit.MachineSpec, error) {
	if len(c) != s.N || len(c) == 0 {
		return nil, fmt.Errorf("%w: connection of %d rows for %d windings", ErrDimension, len(c), s.N)
	}
	nb := len(c[0])
	ct := rtranspose(c)
	out := circuit.NewMachineSpec(nb)
	out.Theta0 = s.Theta0
	out.L0 = rmul(ct, rmul(s.L0, c))
	out.G = rmul(ct, rmul(s.G, c))
	for _, h := range s.Harmonics {
		nh := out.Harmonic(h.K)
		nh.Cos, nh.Sin = rmul(ct, rmul(h.Cos, c)), rmul(ct, rmul(h.Sin, c))
	}
	// Initial currents: least-squares through Cᵀ (exact for selections).
	for a := 0; a < nb; a++ {
		for b := 0; b < s.N; b++ {
			out.IC[a] += ct[a][b] * s.IC[b]
		}
	}
	if err := out.CheckPositive(); err != nil {
		return nil, err
	}
	return out, nil
}

func csquare(n int) [][]complex128 {
	a := make([][]complex128, n)
	for i := range a {
		a[i] = make([]complex128, n)
	}
	return a
}

func cmul(a, b [][]complex128) [][]complex128 {
	out := make([][]complex128, len(a))
	for i := range a {
		out[i] = make([]complex128, len(b[0]))
		for k := range b {
			if a[i][k] == 0 {
				continue
			}
			for j := range b[0] {
				out[i][j] += a[i][k] * b[k][j]
			}
		}
	}
	return out
}

func cconjT(a [][]complex128) [][]complex128 {
	out := csquare(len(a))
	for i := range a {
		for j := range a[i] {
			out[j][i] = cmplx.Conj(a[i][j])
		}
	}
	return out
}

// invert inverts a small dense matrix by Gauss–Jordan with partial
// pivoting.
func invert(a [][]float64) ([][]float64, error) {
	n := len(a)
	m := make([][]float64, n)
	for i := range a {
		m[i] = make([]float64, 2*n)
		copy(m[i], a[i])
		m[i][n+i] = 1
	}
	for k := 0; k < n; k++ {
		p := k
		for i := k + 1; i < n; i++ {
			if math.Abs(m[i][k]) > math.Abs(m[p][k]) {
				p = i
			}
		}
		if m[p][k] == 0 {
			return nil, fmt.Errorf("%w: singular inductance matrix", ErrUnsupported)
		}
		m[k], m[p] = m[p], m[k]
		piv := m[k][k]
		for j := range m[k] {
			m[k][j] /= piv
		}
		for i := 0; i < n; i++ {
			if i == k || m[i][k] == 0 {
				continue
			}
			f := m[i][k]
			for j := range m[i] {
				m[i][j] -= f * m[k][j]
			}
		}
	}
	out := make([][]float64, n)
	for i := range out {
		out[i] = append([]float64(nil), m[i][n:]...)
	}
	return out, nil
}

// SolveC solves Z·x = b for a small complex system.
func SolveC(z [][]complex128, b []complex128) ([]complex128, error) {
	n := len(z)
	m := make([][]complex128, n)
	for i := range z {
		m[i] = append(append([]complex128(nil), z[i]...), b[i])
	}
	for k := 0; k < n; k++ {
		p := k
		for i := k + 1; i < n; i++ {
			if cmplx.Abs(m[i][k]) > cmplx.Abs(m[p][k]) {
				p = i
			}
		}
		if m[p][k] == 0 {
			return nil, fmt.Errorf("%w: singular impedance", ErrUnsupported)
		}
		m[k], m[p] = m[p], m[k]
		for i := k + 1; i < n; i++ {
			f := m[i][k] / m[k][k]
			for j := k; j <= n; j++ {
				m[i][j] -= f * m[k][j]
			}
		}
	}
	x := make([]complex128, n)
	for i := n - 1; i >= 0; i-- {
		s := m[i][n]
		for j := i + 1; j < n; j++ {
			s -= m[i][j] * x[j]
		}
		x[i] = s / m[i][i]
	}
	return x, nil
}

// rmul, rtranspose and radd are the rectangular counterparts of mul,
// transpose and add (an interconnection C is b × b′).
func rmul(a, b [][]float64) [][]float64 {
	out := make([][]float64, len(a))
	for i := range a {
		out[i] = make([]float64, len(b[0]))
		for k := range b {
			if a[i][k] == 0 {
				continue
			}
			for j := range b[k] {
				out[i][j] += a[i][k] * b[k][j]
			}
		}
	}
	return out
}

func rtranspose(a [][]float64) [][]float64 {
	out := make([][]float64, len(a[0]))
	for j := range out {
		out[j] = make([]float64, len(a))
		for i := range a {
			out[j][i] = a[i][j]
		}
	}
	return out
}

func radd(a, b [][]float64) [][]float64 {
	out := make([][]float64, len(a))
	for i := range a {
		out[i] = make([]float64, len(a[i]))
		for j := range a[i] {
			out[i][j] = a[i][j] + b[i][j]
		}
	}
	return out
}
