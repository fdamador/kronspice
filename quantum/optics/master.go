// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package optics

// The Lindblad master equation for any small open system:
//
//	dρ/dt = −i[H(t), ρ] + Σ_k ( L_k ρ L_k† − ½{L_k†L_k, ρ} ),   H in rad/s (H/ħ),
//
// (Lindblad, Commun. Math. Phys. 48, 119, 1976; Gorini, Kossakowski &
// Sudarshan, J. Math. Phys. 17, 821, 1976; Breuer & Petruccione 2002
// eq. 3.63), with H(t) = H₀ + Σ_d f_d(t)·X_d. Jump operators carry their
// rate: L = √γ·A. Thermal baths give the pair √(γ(n̄+1))a, √(γn̄)a†;
// pure dephasing √(2γ_φ)·n (or √(γ_φ/2)·σ_z).
//
// Energy ledger (Alicki, J. Phys. A 12, L103, 1979; Kosloff, Entropy 15,
// 2100, 2013): with E = Tr(ρH(t)),
//
//	dE/dt = Σ_k Tr(H D_k[ρ])  +  Σ_d ḟ_d(t)⟨X_d⟩
//	        (heat from channel k)   (work by drive d)
//
// — the unitary part contributes Tr(H[H, ρ]) = 0. Heat and work are
// integrated with the same RK4 stages as ρ, so the residual
// E(T) − E(0) − W − Q measures the integrator alone. Deterministic: no
// random numbers (§1 goal 5).

import (
	"fmt"
	"math"
	"math/cmplx"
)

// Jump is one dissipation channel: L includes √rate.
type Jump struct {
	Name string
	L    *Op
}

// Drive is a classical drive term f(t)·X added to H (rad/s).
type Drive struct {
	Name string
	X    *Op
	F    func(t float64) float64
	// DF is ḟ; nil means a centred difference of F.
	DF func(t float64) float64
}

func (d Drive) dF(t, h float64) float64 {
	if d.DF != nil {
		return d.DF(t)
	}
	return (d.F(t+h) - d.F(t-h)) / (2 * h)
}

// Master is an open quantum system.
type Master struct {
	H      *Op
	Jumps  []Jump
	Drives []Drive

	ldl  []*Op // L†L
	ld   []*Op // L†
	work []complex128
}

// NewMaster checks dimensions and prepares the operator products.
func NewMaster(H *Op, jumps []Jump, drives []Drive) (*Master, error) {
	if H == nil || H.N == 0 {
		return nil, fmt.Errorf("%w: no Hamiltonian", ErrParam)
	}
	m := &Master{H: H, Jumps: jumps, Drives: drives}
	for _, j := range jumps {
		if err := checkSame(H, j.L); err != nil {
			return nil, fmt.Errorf("jump %q: %w", j.Name, err)
		}
		d := j.L.Dag()
		m.ld = append(m.ld, d)
		m.ldl = append(m.ldl, d.Mul(j.L))
	}
	for _, d := range drives {
		if err := checkSame(H, d.X); err != nil || d.F == nil {
			return nil, fmt.Errorf("drive %q: %w", d.Name, ErrParam)
		}
	}
	return m, nil
}

// Hamiltonian returns H(t).
func (m *Master) Hamiltonian(t float64) *Op {
	if len(m.Drives) == 0 {
		return m.H
	}
	h := m.H.Clone()
	for _, d := range m.Drives {
		f := complex(d.F(t), 0)
		for i, v := range d.X.A {
			h.A[i] += f * v
		}
	}
	return h
}

// deriv writes dρ/dt into out, the heat rate per jump into heat and the
// work rate per drive into work. h is the finite-difference step for ḟ.
func (m *Master) deriv(t float64, rho, out *Op, heat, work []float64, dt float64) {
	n := rho.N
	H := m.Hamiltonian(t)
	if len(m.work) != n*n {
		m.work = make([]complex128, n*n)
	}
	tmp := m.work
	// −i[H, ρ]
	mulInto(out.A, H.A, rho.A, n)
	mulInto(tmp, rho.A, H.A, n)
	for i := range out.A {
		out.A[i] = complex(0, -1) * (out.A[i] - tmp[i])
	}
	d := NewOp(n)
	for k, J := range m.Jumps {
		// D = LρL† − ½(L†Lρ + ρL†L)
		mulInto(tmp, J.L.A, rho.A, n)
		mulInto(d.A, tmp, m.ld[k].A, n)
		mulInto(tmp, m.ldl[k].A, rho.A, n)
		for i := range d.A {
			d.A[i] -= 0.5 * tmp[i]
		}
		mulInto(tmp, rho.A, m.ldl[k].A, n)
		for i := range d.A {
			d.A[i] -= 0.5 * tmp[i]
			out.A[i] += d.A[i]
		}
		heat[k] = real(H.Expect(d))
	}
	for di, dr := range m.Drives {
		work[di] = dr.dF(t, 1e-3*dt) * real(dr.X.Expect(rho))
	}
}

// Run is the result of Evolve.
type Run struct {
	Times  []float64
	Expect [][]float64 // Expect[k][s]: ⟨obs k⟩ at Times[s]
	Final  *Op
	// Energy[s] = Tr(ρH(t)) [rad/s; × ħ for joules] at each saved time.
	Energy []float64
	// Heat[k] is the energy channel k put into the system over the run,
	// Work[d] the work done by drive d (rad/s units, × ħ for joules).
	Heat, Work []float64
	// Residual = |E(T) − E(0) − ΣW − ΣQ| / max(|E|, Σ|Q|, Σ|W|, tiny).
	Residual float64
	// TraceError = |Tr ρ(T) − Tr ρ(0)|.
	TraceError float64
}

// Evolve integrates from ρ₀ at t = 0 to t with `steps` RK4 steps, saving
// the observables every `save` steps (and at the end).
func (m *Master) Evolve(rho0 *Op, t float64, steps, save int, obs []*Op) (*Run, error) {
	if err := checkSame(m.H, rho0); err != nil {
		return nil, err
	}
	if steps < 1 || !(t > 0) || math.IsInf(t, 0) {
		return nil, fmt.Errorf("%w: %d steps to t = %g", ErrParam, steps, t)
	}
	for _, o := range obs {
		if err := checkSame(m.H, o); err != nil {
			return nil, err
		}
	}
	if save < 1 {
		save = steps
	}
	n := rho0.N
	nj, nd := len(m.Jumps), len(m.Drives)
	dt := t / float64(steps)
	rho := rho0.Clone()
	run := &Run{Expect: make([][]float64, len(obs)), Heat: make([]float64, nj), Work: make([]float64, nd)}
	record := func(tt float64) {
		run.Times = append(run.Times, tt)
		for k, o := range obs {
			run.Expect[k] = append(run.Expect[k], real(o.Expect(rho)))
		}
		run.Energy = append(run.Energy, real(m.Hamiltonian(tt).Expect(rho)))
	}
	record(0)
	tr0 := real(rho.Trace())
	k := [4]*Op{NewOp(n), NewOp(n), NewOp(n), NewOp(n)}
	hq := [4][]float64{}
	wq := [4][]float64{}
	for s := range hq {
		hq[s] = make([]float64, nj)
		wq[s] = make([]float64, nd)
	}
	stage := NewOp(n)
	for step := 1; step <= steps; step++ {
		t0 := float64(step-1) * dt
		m.deriv(t0, rho, k[0], hq[0], wq[0], dt)
		for i := range stage.A {
			stage.A[i] = rho.A[i] + complex(dt/2, 0)*k[0].A[i]
		}
		m.deriv(t0+dt/2, stage, k[1], hq[1], wq[1], dt)
		for i := range stage.A {
			stage.A[i] = rho.A[i] + complex(dt/2, 0)*k[1].A[i]
		}
		m.deriv(t0+dt/2, stage, k[2], hq[2], wq[2], dt)
		for i := range stage.A {
			stage.A[i] = rho.A[i] + complex(dt, 0)*k[2].A[i]
		}
		m.deriv(t0+dt, stage, k[3], hq[3], wq[3], dt)
		for i := range rho.A {
			rho.A[i] += complex(dt/6, 0) * (k[0].A[i] + 2*k[1].A[i] + 2*k[2].A[i] + k[3].A[i])
		}
		for j := 0; j < nj; j++ {
			run.Heat[j] += dt / 6 * (hq[0][j] + 2*hq[1][j] + 2*hq[2][j] + hq[3][j])
		}
		for j := 0; j < nd; j++ {
			run.Work[j] += dt / 6 * (wq[0][j] + 2*wq[1][j] + 2*wq[2][j] + wq[3][j])
		}
		// Hermiticity is kept by the equation; re-symmetrize round-off.
		for i := 0; i < n; i++ {
			for j := i + 1; j < n; j++ {
				a := 0.5 * (rho.A[i*n+j] + cmplx.Conj(rho.A[j*n+i]))
				rho.A[i*n+j], rho.A[j*n+i] = a, cmplx.Conj(a)
			}
			rho.A[i*n+i] = complex(real(rho.A[i*n+i]), 0)
		}
		if cmplx.IsNaN(rho.A[0]) || cmplx.IsInf(rho.A[0]) {
			return nil, ErrNotFinite
		}
		if step%save == 0 || step == steps {
			record(float64(step) * dt)
		}
	}
	run.Final = rho
	E0, E1 := run.Energy[0], run.Energy[len(run.Energy)-1]
	sum, scale := 0.0, math.Max(math.Abs(E0), math.Abs(E1))
	for _, q := range run.Heat {
		sum += q
		scale = math.Max(scale, math.Abs(q))
	}
	for _, w := range run.Work {
		sum += w
		scale = math.Max(scale, math.Abs(w))
	}
	run.Residual = math.Abs(E1-E0-sum) / math.Max(scale, 1e-300)
	run.TraceError = math.Abs(real(rho.Trace()) - tr0)
	return run, nil
}

// Steady returns the steady state of the time-independent master equation
// (drives ignored) by solving L[ρ] = 0 with Tr ρ = 1 replacing one row,
// complex Gaussian elimination with partial pivoting. Dimension ≤ 40.
func (m *Master) Steady() (*Op, error) {
	n := m.H.N
	if n > 40 {
		return nil, fmt.Errorf("%w: dimension %d too large for the dense Liouvillian", ErrParam, n)
	}
	N := n * n
	A := make([][]complex128, N)
	for i := range A {
		A[i] = make([]complex128, N+1)
	}
	// Column c of the Liouvillian is L[E_c] with E_c the unit matrix c.
	e := NewOp(n)
	out := NewOp(n)
	heat := make([]float64, len(m.Jumps))
	saved := m.Drives
	m.Drives = nil
	for c := 0; c < N; c++ {
		for i := range e.A {
			e.A[i] = 0
		}
		e.A[c] = 1
		m.deriv(0, e, out, heat, nil, 1)
		for r := 0; r < N; r++ {
			A[r][c] = out.A[r]
		}
	}
	m.Drives = saved
	for c := 0; c < N; c++ {
		A[0][c] = 0
	}
	for i := 0; i < n; i++ {
		A[0][i*n+i] = 1
	}
	A[0][N] = 1
	for col := 0; col < N; col++ {
		p, best := col, cmplx.Abs(A[col][col])
		for r := col + 1; r < N; r++ {
			if v := cmplx.Abs(A[r][col]); v > best {
				p, best = r, v
			}
		}
		if best < 1e-14 {
			return nil, ErrSingular
		}
		A[col], A[p] = A[p], A[col]
		for r := 0; r < N; r++ {
			if r == col || A[r][col] == 0 {
				continue
			}
			f := A[r][col] / A[col][col]
			for c := col; c <= N; c++ {
				A[r][c] -= f * A[col][c]
			}
		}
	}
	rho := NewOp(n)
	for i := 0; i < N; i++ {
		rho.A[i] = A[i][N] / A[i][i]
	}
	return rho, nil
}

// Thermal returns the jump pair of a bosonic (or two-level) bath of rate γ
// and mean occupation n̄ on operator a: √(γ(n̄+1))·a and √(γn̄)·a†.
func Thermal(name string, a *Op, gamma, nbar float64) []Jump {
	js := []Jump{{name + " emit", a.Scale(complex(math.Sqrt(gamma*(nbar+1)), 0))}}
	if nbar > 0 {
		js = append(js, Jump{name + " absorb", a.Dag().Scale(complex(math.Sqrt(gamma*nbar), 0))})
	}
	return js
}

// Bose returns n̄ = 1/(e^(ħω/kT) − 1); 0 at T = 0.
func Bose(omega, T float64) float64 {
	if T <= 0 {
		return 0
	}
	const hbar, kB = 1.054571817e-34, 1.380649e-23
	return 1 / math.Expm1(hbar*omega/(kB*T))
}
