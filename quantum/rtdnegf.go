// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

// Non-equilibrium Green's function (NEGF) model of a layered tunnelling
// device with scattering, self-consistent with Poisson's equation: the
// model of Device.Solve with the coherent scattering states replaced by
// Keldysh Green's functions that carry phonon and interface-roughness
// self-energies in the self-consistent Born approximation. Scattering
// broadens the resonance and lets electrons reach it from energies where
// coherent tunnelling cannot, which is where an RTD's valley current
// comes from.
//
// Sources: R. Lake, S. Datta, Phys. Rev. B 45, 6670 (1992) (NEGF for the
// double-barrier RTD with phonons); R. Lake, G. Klimeck, R. C. Bowen,
// D. Jovanovic, J. Appl. Phys. 81, 7845 (1997) (recursive Green's
// functions on a layered grid, local self-energies with the transverse
// momentum summed, the scattering mechanisms of NEMO); S. Datta,
// Electronic Transport in Mesoscopic Systems (Cambridge, 1995), ch. 8
// (in- and out-scattering functions, current conservation); Meir–Wingreen
// lead current, Y. Meir, N. S. Wingreen, Phys. Rev. Lett. 68, 2512 (1992).
//
// The approximations, all stated so a result can be read against them:
//   - one band, effective mass; the transverse dispersion uses the
//     contact mass everywhere (as Tsu–Esaki and Device.Solve do), so
//     H(k) = H(0) + E_t and the coherent limit is exactly Device.Solve's;
//   - scattering self-energies are local in z and independent of the
//     transverse momentum (momentum-randomizing), so they depend on the
//     total energy E only; each mode sees them at E = E_z + E_t;
//   - final states are Pauli-blocked through the local hole density
//     a − n at the final total energy (exact for local, k-summed
//     self-energies); the real part of the retarded self-energy is
//     dropped;
//   - polar optical phonons as a local coupling fitted to the bulk
//     Fröhlich emission rate at kinetic energy 2ħω (the Fröhlich matrix
//     element falls as 1/q², which a local self-energy cannot carry);
//   - interface roughness local in-plane (Gaussian correlation πΛ²δ²(ρ)),
//     its potential a step ΔU·δh at the interface node; momentum-
//     randomizing, which overstates it badly (see GaAsScattering), so it
//     is off by default.
//
// Energies are put on cells of width ħω/K so phonon emission and
// absorption move exactly K cells. Within a cell the scattering self-energy
// is constant; the lead supply is integrated exactly over the part of the
// cell above each longitudinal energy, so the coherent limit is exact up to
// the longitudinal quadrature.

import (
	"errors"
	"fmt"
	"math"
	"runtime"
	"sync"
)

// ErrNoSCBA reports a self-consistent Born loop that did not converge.
var ErrNoSCBA = errors.New("quantum: self-consistent Born approximation did not converge")

// Scattering holds the local scattering strengths of the NEGF model. Each
// D is the square of a local matrix element times volume [J²·m³]; a bulk
// electron's rate is Γ = 2π·D·ρ(E') with ρ the one-spin density of states
// per volume at the final energy E'.
type Scattering struct {
	// PhononEnergy is ħω of the polar optical phonon [J].
	PhononEnergy float64
	Polar        float64 // D of the polar optical phonon
	Acoustic     float64 // D of the acoustic phonon (elastic, equipartition)
	// RoughnessRMS Δ and RoughnessLength Λ [m] of every interface between
	// regions of different band offset; 0 for none.
	RoughnessRMS, RoughnessLength float64
}

// GaAsScattering returns the GaAs polar optical and acoustic phonon
// couplings at temperature T [K]. Interface roughness is left at zero:
// in this model's local, momentum-randomizing form it lets every emitter
// electron with total energy above the well's subband reach it (transverse
// energy turned into longitudinal at no cost), which removes the negative
// resistance altogether (Wolak wafer (iii) at 300 K with Δ = 0.283 nm,
// Λ = 6 nm: 35, 99, 150 kA/cm² at 0.3, 0.6, 0.9 V, against 27, 37, 20
// with phonons alone). Real roughness, correlated over Λ, transfers
// momentum q ≲ 2/Λ only; that needs transverse-resolved self-energies,
// not modelled yet. Set RoughnessRMS and RoughnessLength to use it.
//
// Constants: ħω_LO 36.25 meV, ε∞ 10.89, εs 12.90, c11 1.188e11 Pa
// (J. S. Blakemore, J. Appl. Phys. 53, R123, 1982); acoustic deformation
// potential 7 eV (M. Lundstrom, Fundamentals of Carrier Transport, 2nd ed.,
// Cambridge 2000, table 2.2 range). The polar coupling matches the
// Fröhlich emission rate 2αω0·√(ħω/E)·cosh⁻¹√(E/ħω) (B. K. Ridley,
// Quantum Processes in Semiconductors, 4th ed., §3.10) at E = 2ħω.
func GaAsScattering(T float64) Scattering {
	m := 0.067 * ElectronMass
	hw := 36.25e-3 * Charge
	w0 := hw / HBar
	epsInf, epsS := 10.89, 12.90
	alpha := Charge * Charge / (4 * math.Pi * vacuumPermittivity * HBar) * math.Sqrt(m/(2*hw)) * (1/epsInf - 1/epsS)
	rate := 2 * alpha * w0 * math.Sqrt(0.5) * math.Acosh(math.Sqrt2) // per (N+1), E = 2ħω
	dpop := HBar * rate / (2 * math.Pi * dos3(m, hw))
	xi := 7.0 * Charge
	dac := xi * xi * Boltzmann * T / 1.188e11
	return Scattering{PhononEnergy: hw, Polar: dpop, Acoustic: dac}
}

// dos3 is the one-spin parabolic density of states per volume [1/(J·m³)].
func dos3(m, E float64) float64 {
	if E <= 0 {
		return 0
	}
	return math.Pow(2*m/(HBar*HBar), 1.5) * math.Sqrt(E) / (4 * math.Pi * math.Pi)
}

// NEGFOptions sets the NEGF model.
type NEGFOptions struct {
	Scattering
	// Margin and CollectorMargin are how far the Green's-function window
	// reaches past the outer barriers on the emitter and collector sides
	// [m] (default 1 nm each); beyond them the electrons are in local
	// equilibrium with their contact (Thomas–Fermi, as in Device.Solve)
	// and the window's ends are the leads.
	Margin, CollectorMargin float64
	// ContactRelaxation η [J] (0: none) relaxes the electrons in the
	// window outside the barriers toward their own contact's Fermi
	// level: a local self-energy −iη/2 with in-scattering η·f_contact
	// (an optical-potential reservoir, the device used to fill an
	// emitter's quasi-bound notch states: G. Klimeck, R. Lake, R. C.
	// Bowen, W. R. Frensley, T. S. Moise, Appl. Phys. Lett. 67, 2539,
	// 1995). With it the window can hold the whole accumulation layer
	// and its 2-D notch states; without it only the phonons fill them and
	// the Born loop is slow. Its current counts with its side's lead.
	ContactRelaxation float64
	// Cells is the number of energy cells per phonon energy (default 36,
	// about 1 meV for GaAs).
	Cells int
	// Tol is the relative longitudinal-quadrature tolerance (default
	// 1e-4); SCBATol the relative change of the self-energies at which
	// the Born loop stops (default 1e-4), within SCBAMaxIter (default 200).
	Tol, SCBATol float64
	SCBAMaxIter  int
	// Workers bounds the goroutines (default NumCPU).
	Workers int
}

// NEGFResult is one self-consistent NEGF bias point.
type NEGFResult struct {
	SPResult
	// JLeft and JRight are the currents into the window through each lead
	// [A/m²]; at convergence JLeft = −JRight, and Current = JLeft.
	JLeft, JRight float64
	// Heat is the power given to the lattice inside the window [W/m²]:
	// the electrons' energy flux in minus out. Phonon emission minus
	// absorption counted directly gives the same number (HeatPhonons).
	Heat, HeatPhonons float64
	// SCBAIter counts the Born iterations over the whole Poisson loop.
	SCBAIter int
	// Energies [J] and Spectrum [A/(m²·J)]: the left lead's current per
	// unit total energy.
	Energies, Spectrum []float64
	negfWarm
}

// negf is the Born loop's state, carried from one Poisson iteration (and
// bias point) to the next.
type negf struct {
	opt    NEGFOptions
	d      Device
	dE     float64
	k0     int         // first cell index (E_k = k·dE)
	aE, nE [][]float64 // per cell: one-spin LDOS and electron density per energy [1/(J·m³)], window nodes
	jl, jr []float64   // per cell lead currents [A/m²]
	el, er []float64   // per cell energy currents [W/m²]
	iter   int
	total  int // Born iterations over the whole Poisson loop
	w0, w1 int // window
	heatPh float64
}

func (o *NEGFOptions) defaults() {
	if o.Margin == 0 {
		o.Margin = 1e-9
	}
	if o.CollectorMargin == 0 {
		o.CollectorMargin = 1e-9
	}
	if o.Cells == 0 {
		o.Cells = 36
	}
	if o.Tol == 0 {
		o.Tol = 1e-4
	}
	if o.SCBATol == 0 {
		o.SCBATol = 1e-4
	}
	if o.SCBAMaxIter == 0 {
		o.SCBAMaxIter = 200
	}
	if o.Workers == 0 {
		o.Workers = runtime.NumCPU()
	}
}

// SolveNEGF finds the self-consistent band profile, density and current at
// bias V with the NEGF model, starting from guess (nil: a linear drop).
func (d Device) SolveNEGF(V float64, guess *NEGFResult, opt NEGFOptions) (*NEGFResult, error) {
	opt.defaults()
	if opt.Scattering.PhononEnergy <= 0 || opt.Cells < 1 || opt.Polar < 0 || opt.Acoustic < 0 ||
		opt.RoughnessRMS < 0 || opt.RoughnessLength < 0 || !(opt.Margin > 0) || !(opt.CollectorMargin > 0) || opt.ContactRelaxation < 0 {
		return nil, fmt.Errorf("%w: NEGF options %+v", ErrBadStructure, opt)
	}
	s := &negf{opt: opt, d: d, dE: opt.PhononEnergy / float64(opt.Cells)}
	var sp *SPResult
	if guess != nil {
		sp = &guess.SPResult
		// Warm start: the last bias point's self-energies.
		s.k0 = guess.k0
		s.aE, s.nE = guess.aE, guess.nE
		s.w0, s.w1 = guess.w0, guess.w1
	}
	r, err := d.solveWith(V, sp, s.density)
	if err != nil {
		return nil, err
	}
	out := &NEGFResult{SPResult: *r, SCBAIter: s.total, HeatPhonons: s.heatPh}
	for k := range s.jl {
		out.JLeft += s.jl[k]
		out.JRight += s.jr[k]
		out.Heat += s.el[k] + s.er[k]
		out.Energies = append(out.Energies, float64(s.k0+k)*s.dE)
		out.Spectrum = append(out.Spectrum, s.jl[k]/s.dE)
	}
	out.negfWarm = negfWarm{s.k0, s.aE, s.nE, s.w0, s.w1}
	return out, nil
}

// warm-start fields, unexported on the result.
type negfWarm struct {
	k0     int
	aE, nE [][]float64
	w0, w1 int
}

// IVNEGF solves the bias points in order, each started from the last.
func (d Device) IVNEGF(vs []float64, opt NEGFOptions) ([]*NEGFResult, error) {
	var out []*NEGFResult
	var prev *NEGFResult
	for _, v := range vs {
		r, err := d.SolveNEGF(v, prev, opt)
		if err != nil {
			return out, err
		}
		out = append(out, r)
		prev = r
	}
	return out, nil
}

// window is the Green's-function region: the quantum region qa..qb and the
// margin on each side.
func (s *negf) window(g *spGrid, qa, qb int) (int, int) {
	w0 := qa - int(math.Round(s.opt.Margin/g.a))
	w1 := qb + int(math.Round(s.opt.CollectorMargin/g.a))
	if w0 < 0 {
		w0 = 0
	}
	if w1 > len(g.z)-1 {
		w1 = len(g.z) - 1
	}
	return w0, w1
}

// rgf holds one worker's recursive-Green's-function scratch.
type rgf struct {
	gL, G      []complex128
	gn, Gn     []float64
	A          []float64
	diag       []complex128
	sin        []float64
	vec, l, r  []float64
	fa, fm, fb []float64
}

// rgfSolve computes the diagonals of G^r and G^n = G^r·Σ^in·G^a of the
// tridiagonal M = E − H − Σ (diag M, off-diagonals t[j] between j and
// j+1, real), with the local in-scattering sin (Lake et al. 1997,
// recursive algorithm: left-connected functions, then the backward sweep
// G_jj = g_j + g_j t G_{j+1} t g_j and
// G^n_jj = g^n_j + |g_j|² t² G^n_{j+1} + 2 Re(g_j t² G_{j+1}) g^n_j).
func rgfSolve(M []complex128, t []float64, sin []float64, gL, G []complex128, gn, Gn []float64) {
	n := len(M)
	gL[0] = 1 / M[0]
	gn[0] = abs2(gL[0]) * sin[0]
	for j := 1; j < n; j++ {
		t2 := t[j-1] * t[j-1]
		gL[j] = 1 / (M[j] - complex(t2, 0)*gL[j-1])
		gn[j] = abs2(gL[j]) * (sin[j] + t2*gn[j-1])
	}
	G[n-1], Gn[n-1] = gL[n-1], gn[n-1]
	for j := n - 2; j >= 0; j-- {
		t2 := t[j] * t[j]
		G[j] = gL[j] + gL[j]*gL[j]*complex(t2, 0)*G[j+1]
		Gn[j] = gn[j] + abs2(gL[j])*t2*Gn[j+1] + 2*real(gL[j]*complex(t2, 0)*G[j+1])*gn[j]
	}
}

func abs2(z complex128) float64 { return real(z)*real(z) + imag(z)*imag(z) }

// density is the quantum density of the NEGF model: the Born loop on the
// band U, n on qa..qb, and the left lead's current.
func (s *negf) density(g *spGrid, U []float64, muL, muR float64, n []float64, qa, qb int) (float64, int, int, error) {
	w0, w1 := s.window(g, qa, qb)
	nw := w1 - w0 + 1
	kT := Boltzmann * s.d.Temperature
	a := g.a
	a2 := a * a
	hop := func(j int) float64 { return HBar * HBar / (2 * g.mh[j] * a2) } // j, j+1
	// Leads: the band edge of the window's end nodes, the hopping across
	// the cut (or the contact's own at the device ends).
	tL := HBar * HBar / (2 * g.mass[0] * a2)
	if w0 > 0 {
		tL = hop(w0 - 1)
	}
	tR := HBar * HBar / (2 * g.mass[len(U)-1] * a2)
	if w1 < len(U)-1 {
		tR = hop(w1)
	}
	UL, UR := U[w0], U[w1]
	t := make([]float64, nw-1)
	onsite := make([]float64, nw)
	for i := 0; i < nw; i++ {
		j := w0 + i
		h := U[j]
		if i > 0 {
			h += hop(j - 1)
		} else {
			h += tL
		}
		if i < nw-1 {
			h += hop(j)
			t[i] = hop(j)
		} else {
			h += tR
		}
		onsite[i] = h
	}
	// Elastic strength per node: acoustic, plus roughness on the two
	// nodes beside each interface (half each): D = ΔU²Δ²πΛ²/a.
	del := make([]float64, nw)
	for i := range del {
		del[i] = s.opt.Acoustic
	}
	if s.opt.RoughnessRMS > 0 && s.opt.RoughnessLength > 0 {
		for i := 0; i+1 < nw; i++ {
			dU := g.offset[w0+i+1] - g.offset[w0+i]
			if dU != 0 {
				D := dU * dU * s.opt.RoughnessRMS * s.opt.RoughnessRMS * math.Pi * s.opt.RoughnessLength * s.opt.RoughnessLength / a
				del[i] += D / 2
				del[i+1] += D / 2
			}
		}
	}
	// Contact relaxation outside the barriers: side −1 emitter, +1 collector.
	res := make([]float64, nw)
	side := make([]int, nw)
	for i := range res {
		switch j := w0 + i; {
		case j < qa:
			res[i], side[i] = s.opt.ContactRelaxation, -1
		case j > qb:
			res[i], side[i] = s.opt.ContactRelaxation, 1
		}
	}
	// Energy cells.
	minU := math.Inf(1)
	for _, u := range U[w0 : w1+1] {
		minU = math.Min(minU, u)
	}
	dE := s.dE
	top := math.Max(muL, muR) + 14*kT + 2*s.opt.PhononEnergy
	k0 := int(math.Floor(minU/dE + 0.5))
	k1 := int(math.Ceil(top/dE + 0.5))
	nk := k1 - k0 + 1
	// Re-index the warm start onto the new cells.
	aOld, nOld, kOld := s.aE, s.nE, s.k0
	s.aE, s.nE = make([][]float64, nk), make([][]float64, nk)
	sameWindow := s.w0 == w0 && s.w1 == w1
	for k := range s.aE {
		s.aE[k] = make([]float64, nw)
		s.nE[k] = make([]float64, nw)
		if o := k + k0 - kOld; o >= 0 && o < len(aOld) && len(aOld[o]) == nw && sameWindow {
			copy(s.aE[k], aOld[o])
			copy(s.nE[k], nOld[o])
		}
	}
	s.k0, s.w0, s.w1 = k0, w0, w1
	s.jl, s.jr = make([]float64, nk), make([]float64, nk)
	s.el, s.er = make([]float64, nk), make([]float64, nk)
	mt := g.mass[0] // transverse (contact) mass
	conv := mt / (2 * math.Pi * HBar * HBar) / (2 * math.Pi * a)
	jconv := Charge / (2 * math.Pi * HBar) * mt / (math.Pi * HBar * HBar)
	K := s.opt.Cells
	hw := s.opt.PhononEnergy
	N := 0.0
	if kT > 0 {
		N = 1 / math.Expm1(hw/kT)
	}
	gam := make([][]float64, nk)
	sin := make([][]float64, nk)
	for k := range gam {
		gam[k] = make([]float64, nw)
		sin[k] = make([]float64, nw)
	}
	selfEnergies := func() {
		at := func(v [][]float64, k, i int) float64 {
			if k < 0 || k >= nk {
				return 0
			}
			return v[k][i]
		}
		// Holes per energy p = a − n (the k-summed G^p at total energy E,
		// so final states are Pauli-blocked).
		hole := func(k, i int) float64 {
			if k < 0 || k >= nk {
				return 0
			}
			return math.Max(0, s.aE[k][i]-s.nE[k][i])
		}
		for k := 0; k < nk; k++ {
			for i := 0; i < nw; i++ {
				// In: emission from E + ħω (N + 1), absorption from E − ħω (N).
				in := s.opt.Polar*((N+1)*at(s.nE, k+K, i)+N*at(s.nE, k-K, i)) + del[i]*s.nE[k][i]
				// Out: emission to E − ħω, absorption to E + ħω.
				out := s.opt.Polar*((N+1)*hole(k-K, i)+N*hole(k+K, i)) + del[i]*hole(k, i)
				sin[k][i] = 2 * math.Pi * in
				gam[k][i] = 2 * math.Pi * (in + out)
			}
		}
	}
	fermi := func(mu float64) func(lo, hi float64) float64 {
		// ∫_lo^hi f dE = soft(μ − lo) − soft(μ − hi).
		return func(lo, hi float64) float64 { return soft(mu-lo, kT) - soft(mu-hi, kT) }
	}
	FL, FR := fermi(muL), fermi(muR)
	scattering := s.opt.Polar > 0 || s.opt.ContactRelaxation > 0 || s.opt.Acoustic > 0 || (s.opt.RoughnessRMS > 0 && s.opt.RoughnessLength > 0)
	// One cell: integrate the longitudinal energy E_z from minU to the
	// cell's top; returns the cell-integrated len·A, G^n and lead currents.
	cell := func(w *rgf, k int, newA, newN []float64) (jl, jr, el, er float64) {
		Ek := float64(k0+k) * dE
		lo, hi := Ek-dE/2, Ek+dE/2
		M := w.diag
		// Integrand vector: [len·A (nw), Gn (nw), jL, jR].
		eval := func(Ez float64, out []float64) {
			pL, pR := leadPhase(Ez, UL, tL), leadPhase(Ez, UR, tR)
			sL, sR := complex(-tL, 0)*pL, complex(-tR, 0)*pR // Σ = −t·e^(ika)
			gl, gr := -2*imag(sL), -2*imag(sR)
			ln := hi - math.Max(Ez, lo)
			fl, fr := FL(math.Max(Ez, lo), hi), FR(math.Max(Ez, lo), hi)
			for i := 0; i < nw; i++ {
				M[i] = complex(Ez-onsite[i], (gam[k][i]+res[i])/2)
				w.sin[i] = sin[k][i] * ln
				switch side[i] {
				case -1:
					w.sin[i] += res[i] * fl
				case 1:
					w.sin[i] += res[i] * fr
				}
			}
			M[0] -= sL
			M[nw-1] -= sR
			w.sin[0] += gl * fl
			w.sin[nw-1] += gr * fr
			rgfSolve(M, t, w.sin, w.gL, w.G, w.gn, w.Gn)
			for i := 0; i < nw; i++ {
				A := -2 * imag(w.G[i])
				out[i] = ln * A
				out[nw+i] = w.Gn[i]
			}
			out[2*nw] = gl * (fl*(-2*imag(w.G[0])) - w.Gn[0])
			out[2*nw+1] = gr * (fr*(-2*imag(w.G[nw-1])) - w.Gn[nw-1])
			for i := 0; i < nw; i++ {
				switch side[i] {
				case -1:
					out[2*nw] += res[i] * (fl*(-2*imag(w.G[i])) - w.Gn[i])
				case 1:
					out[2*nw+1] += res[i] * (fr*(-2*imag(w.G[i])) - w.Gn[i])
				}
			}
		}
		L := 2*nw + 2
		acc := w.vec
		for i := range acc[:L] {
			acc[i] = 0
		}
		// Breaks: the lead band edges and the cell's bottom.
		bps := []float64{minU, hi}
		for _, b := range []float64{UL, UR, lo} {
			if b > minU && b < hi {
				bps = append(bps, b)
			}
		}
		sortFloats(bps)
		// Scale for the absolute tolerance: a coarse pass.
		norm := func(v []float64) (float64, float64) {
			sa, sn := 0.0, 0.0
			for i := 0; i < nw; i++ {
				sa += math.Abs(v[i])
				sn += math.Abs(v[nw+i])
			}
			return sa, sn
		}
		// Each interval between breaks is mapped by the smoothstep
		// E = p + (q − p)(3u² − 2u³), whose zero slope at both ends removes
		// the √ edges of the leads' self-energies; x = i + u runs over
		// interval i.
		var ivs [][2]float64
		for i := 0; i+1 < len(bps); i++ {
			if bps[i+1] > bps[i] {
				ivs = append(ivs, [2]float64{bps[i], bps[i+1]})
			}
		}
		ev := func(x float64, out []float64) {
			i := int(x)
			if i >= len(ivs) {
				i = len(ivs) - 1
			}
			u := x - float64(i)
			p, q := ivs[i][0], ivs[i][1]
			eval(p+(q-p)*u*u*(3-2*u), out)
			wt := 6 * (q - p) * u * (1 - u)
			for j := range out {
				out[j] *= wt
			}
		}
		type seg struct{ a, b float64 }
		var segs []seg
		const n0 = 6
		for i := range ivs {
			for p := 0; p < n0; p++ {
				segs = append(segs, seg{float64(i) + float64(p)/n0, float64(i) + float64(p+1)/n0})
			}
		}
		scA, scN := 0.0, 0.0
		fa, fm, fb := w.fa[:L], w.fm[:L], w.fb[:L]
		for _, sg := range segs {
			ev((sg.a+sg.b)/2, fm)
			x, y := norm(fm)
			scA += x * (sg.b - sg.a)
			scN += y * (sg.b - sg.a)
		}
		tol := s.opt.Tol
		tolA, tolN := tol*scA, tol*scN
		span := float64(len(ivs))
		const maxDepth = 12
		var rec func(a, b float64, fa, fm, fb []float64, depth int)
		rec = func(a, b float64, fa, fm, fb []float64, depth int) {
			m := (a + b) / 2
			l := make([]float64, L)
			r := make([]float64, L)
			ev((a+m)/2, l)
			ev((m+b)/2, r)
			ok := depth <= 0
			if !ok {
				var ea, en float64
				for i := 0; i < 2*nw; i++ {
					whole := (b - a) / 6 * (fa[i] + 4*fm[i] + fb[i])
					split := (b-a)/12*(fa[i]+4*l[i]+fm[i]) + (b-a)/12*(fm[i]+4*r[i]+fb[i])
					if i < nw {
						ea += math.Abs(split - whole)
					} else {
						en += math.Abs(split - whole)
					}
				}
				// The current is a small difference of the end nodes'
				// supply and occupation; it follows A and G^n, which are
				// positive, so the error is judged on those.
				f := 15 * (b - a) / span
				ok = ea <= f*tolA && (tolN == 0 || en <= f*tolN)
			}
			if ok {
				for i := 0; i < L; i++ {
					acc[i] += (b-a)/12*(fa[i]+4*l[i]+fm[i]) + (b-a)/12*(fm[i]+4*r[i]+fb[i])
				}
				return
			}
			rec(a, m, fa, l, fm, depth-1)
			rec(m, b, fm, r, fb, depth-1)
		}
		for _, sg := range segs {
			ev(sg.a, fa)
			ev((sg.a+sg.b)/2, fm)
			ev(sg.b, fb)
			rec(sg.a, sg.b, append([]float64(nil), fa...), append([]float64(nil), fm...), append([]float64(nil), fb...), maxDepth)
		}
		for i := 0; i < nw; i++ {
			newA[i] = conv * acc[i] / dE
			newN[i] = conv * acc[nw+i] / dE
		}
		jl, jr = jconv*acc[2*nw], jconv*acc[2*nw+1]
		return jl, jr, Ek * jl / Charge, Ek * jr / Charge
	}
	newA := make([][]float64, nk)
	newN := make([][]float64, nk)
	for k := range newA {
		newA[k] = make([]float64, nw)
		newN[k] = make([]float64, nw)
	}
	workers := s.opt.Workers
	maxIter := s.opt.SCBAMaxIter
	if !scattering {
		maxIter = 1
	}
	converged := false
	acc := &anderson{m: 6}
	for it := 1; it <= maxIter; it++ {
		selfEnergies()
		var wg sync.WaitGroup
		next := make(chan int, nk)
		for k := 0; k < nk; k++ {
			next <- k
		}
		close(next)
		for wk := 0; wk < workers; wk++ {
			wg.Add(1)
			go func() {
				defer wg.Done()
				w := &rgf{gL: make([]complex128, nw), G: make([]complex128, nw), gn: make([]float64, nw), Gn: make([]float64, nw),
					diag: make([]complex128, nw), sin: make([]float64, nw), vec: make([]float64, 2*nw+2),
					fa: make([]float64, 2*nw+2), fm: make([]float64, 2*nw+2), fb: make([]float64, 2*nw+2)}
				for k := range next {
					s.jl[k], s.jr[k], s.el[k], s.er[k] = cell(w, k, newA[k], newN[k])
				}
			}()
		}
		wg.Wait()
		// Change of the self-energies' sources.
		// Summed over cells and nodes: a near-bound state's sharp,
		// quadrature-limited line can move from one iteration to the next
		// without changing anything the self-energies carry.
		var dmax, amax, nmax, dnmax, dsum, asum, dnsum, nsum float64
		for k := 0; k < nk; k++ {
			for i := 0; i < nw; i++ {
				da, dn := math.Abs(newA[k][i]-s.aE[k][i]), math.Abs(newN[k][i]-s.nE[k][i])
				dmax, dnmax = math.Max(dmax, da), math.Max(dnmax, dn)
				amax, nmax = math.Max(amax, newA[k][i]), math.Max(nmax, newN[k][i])
				dsum, asum = dsum+da, asum+newA[k][i]
				dnsum, nsum = dnsum+dn, nsum+newN[k][i]
			}
		}
		s.iter = it
		s.total++
		// Stop when the self-energies' sources have settled and the two
		// leads' currents agree (exact at the Born fixed point).
		jl, jr, jabs := 0.0, 0.0, 0.0
		for k := range s.jl {
			jl += s.jl[k]
			jr += s.jr[k]
			jabs += math.Abs(s.jl[k])
		}
		cons := math.Abs(jl+jr) <= 10*s.opt.SCBATol*jabs
		if !scattering || (dsum <= s.opt.SCBATol*asum && dnsum <= s.opt.SCBATol*nsum && cons) {
			for k := 0; k < nk; k++ {
				copy(s.aE[k], newA[k])
				copy(s.nE[k], newN[k])
			}
			converged = true
			break
		}
		// The Born map converges linearly and slowly where scattering
		// fills long-lived states (the emitter notch); Anderson mixing
		// on (a, n), each scaled by its largest value.
		acc.step(s.aE, s.nE, newA, newN, 1/amax, 1/math.Max(nmax, 1e-300))
	}
	if !converged {
		return 0, 0, 0, fmt.Errorf("%w: %d iterations", ErrNoSCBA, maxIter)
	}
	// Heat to phonons counted by process: emission ħω·(N+1)·…, absorption.
	selfEnergies()
	s.heatPh = 0
	if s.opt.Polar > 0 {
		for k := 0; k < nk; k++ {
			for i := 0; i < nw; i++ {
				em, ab := 0.0, 0.0
				if k-K >= 0 {
					em = (N + 1) * math.Max(0, s.aE[k-K][i]-s.nE[k-K][i])
				}
				if k+K < nk {
					ab = N * math.Max(0, s.aE[k+K][i]-s.nE[k+K][i])
				}
				// Rate per volume per energy: 2πD·(out-rate)·n/ħ, in ħω.
				s.heatPh += 2 * math.Pi * s.opt.Polar * (em - ab) * s.nE[k][i] * dE * 2 * a / HBar * hw
			}
		}
	}
	// Density on the window (two spins), and the left side's current.
	for j := w0; j <= w1; j++ {
		v := 0.0
		for k := 0; k < nk; k++ {
			v += s.nE[k][j-w0]
		}
		n[j] = 2 * v * dE
	}
	J := 0.0
	for _, v := range s.jl {
		J += v
	}
	return J, w0, w1, nil
}

func sortFloats(v []float64) {
	for i := 1; i < len(v); i++ {
		for j := i; j > 0 && v[j] < v[j-1]; j-- {
			v[j], v[j-1] = v[j-1], v[j]
		}
	}
}

// anderson is Anderson mixing (type II, D. G. Anderson, J. ACM 12, 547,
// 1965; H. F. Walker, P. Ni, SIAM J. Numer. Anal. 49, 1715, 2011) for the
// Born fixed point x = F(x), x = (a, n): the next iterate is
// F(x_k) − ΔF·γ with γ minimizing the weighted |r_k − ΔR·γ|, r = F(x) − x.
type anderson struct {
	m      int
	xs, fs [][]float64
}

func (an *anderson) step(aE, nE, newA, newN [][]float64, wa, wn float64) {
	nk, nw := len(aE), len(aE[0])
	L := 2 * nk * nw
	x := make([]float64, L)
	f := make([]float64, L)
	wt := make([]float64, L)
	for k := 0; k < nk; k++ {
		for i := 0; i < nw; i++ {
			p := k*nw + i
			x[p], f[p], wt[p] = aE[k][i], newA[k][i], wa
			q := nk*nw + p
			x[q], f[q], wt[q] = nE[k][i], newN[k][i], wn
		}
	}
	an.xs = append(an.xs, x)
	an.fs = append(an.fs, f)
	if len(an.xs) > an.m+1 {
		an.xs, an.fs = an.xs[1:], an.fs[1:]
	}
	h := len(an.xs) - 1
	next := append([]float64(nil), f...)
	if h > 0 {
		// Differences of residuals and of images.
		dR := make([][]float64, h)
		dF := make([][]float64, h)
		for j := 0; j < h; j++ {
			dR[j] = make([]float64, L)
			dF[j] = make([]float64, L)
			for p := 0; p < L; p++ {
				r1 := (an.fs[j+1][p] - an.xs[j+1][p]) * wt[p]
				r0 := (an.fs[j][p] - an.xs[j][p]) * wt[p]
				dR[j][p] = r1 - r0
				dF[j][p] = an.fs[j+1][p] - an.fs[j][p]
			}
		}
		// Normal equations (ΔRᵀΔR + εI)γ = ΔRᵀ r_k.
		G := make([][]float64, h)
		b := make([]float64, h)
		tr := 0.0
		for i := 0; i < h; i++ {
			G[i] = make([]float64, h)
			for j := 0; j < h; j++ {
				s := 0.0
				for p := 0; p < L; p++ {
					s += dR[i][p] * dR[j][p]
				}
				G[i][j] = s
			}
			tr += G[i][i]
			for p := 0; p < L; p++ {
				b[i] += dR[i][p] * (f[p] - x[p]) * wt[p]
			}
		}
		for i := 0; i < h; i++ {
			G[i][i] += 1e-10 * tr / float64(h)
		}
		if gam, ok := solveSmall(G, b); ok {
			for j := 0; j < h; j++ {
				for p := 0; p < L; p++ {
					next[p] -= gam[j] * dF[j][p]
				}
			}
		}
	}
	for k := 0; k < nk; k++ {
		for i := 0; i < nw; i++ {
			p := k*nw + i
			aE[k][i] = math.Max(0, next[p])
			nE[k][i] = math.Min(aE[k][i], math.Max(0, next[nk*nw+p]))
		}
	}
}

// solveSmall solves a small dense system by Gaussian elimination with
// partial pivoting; ok is false if it is singular.
func solveSmall(A [][]float64, b []float64) ([]float64, bool) {
	n := len(b)
	M := make([][]float64, n)
	for i := range M {
		M[i] = append(append([]float64(nil), A[i]...), b[i])
	}
	for c := 0; c < n; c++ {
		p := c
		for r := c + 1; r < n; r++ {
			if math.Abs(M[r][c]) > math.Abs(M[p][c]) {
				p = r
			}
		}
		if M[p][c] == 0 {
			return nil, false
		}
		M[c], M[p] = M[p], M[c]
		for r := c + 1; r < n; r++ {
			f := M[r][c] / M[c][c]
			for j := c; j <= n; j++ {
				M[r][j] -= f * M[c][j]
			}
		}
	}
	x := make([]float64, n)
	for i := n - 1; i >= 0; i-- {
		v := M[i][n]
		for j := i + 1; j < n; j++ {
			v -= M[i][j] * x[j]
		}
		x[i] = v / M[i][i]
	}
	return x, true
}
