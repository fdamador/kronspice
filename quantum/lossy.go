// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package quantum

// Q4: losses from the circuit's own resistors.
//
// A resistor is a bath. Its Johnson–Nyquist current noise, in the quantum
// (Callen–Welton) form, has the emission and absorption spectra
//
//	S_I(+ω) = (2ħω/R)(n̄(ω) + 1),   S_I(−ω) = (2ħω/R) n̄(ω),   n̄ = 1/(e^(ħω/kT) − 1)
//
// (Callen & Welton, Phys. Rev. 83, 34, 1951; Clerk et al., Rev. Mod. Phys.
// 82, 1155, 2010, eq. 2.18 and §II.C), and it couples to the circuit
// through the flux across it, H_int = −Φ_R·δI. Weak coupling and the
// secular approximation give the Davies–Lindblad master equation
// (Breuer & Petruccione, The Theory of Open Quantum Systems, 2002,
// §3.3.1–3.3.2, eqs. 3.140–3.141): for each Bohr frequency ω the jump
// operator A(ω) = Σ_{E_i − E_j = ħω} ⟨j|Φ_R|i⟩ |j⟩⟨i| with rate S_I(ω)/ħ².
// For a linear mode this is the familiar κ(n̄ + 1)D[a] + κn̄D[a†] with
// κ = 1/(RC) (energy decay of a parallel RLC).
//
// The energy ledger is Alicki's (J. Phys. A 12, L103, 1979): the heat into
// resistor R is J_R = −Tr(H·D_R[ρ]), so dE/dt + Σ_R J_R = 0 exactly, the
// quantum form of §3c's open-system ledger.

import (
	"errors"
	"fmt"
	"math"
	"math/cmplx"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/device"
)

// ErrLossTopology reports a resistor the loss model cannot place: one
// whose removal leaves a node with no capacitance (the mode it damps is
// then not a weakly damped mode of the lossless circuit).
var ErrLossTopology = errors.New("quantum: resistor topology not supported")

// ModeLoss is one mode's first-order damping by the circuit's resistors.
type ModeLoss struct {
	Omega float64 // lossless mode frequency [rad/s]
	// Kappa is the energy decay rate [1/s], Σ_R (Δx_R)²/R with the mode
	// shape normalized xᵀCx = 1 (the energy-participation formula; exact
	// to first order in 1/Q).
	Kappa float64
	Q     float64 // ω/κ
	// PerResistor is each resistor's share of Kappa.
	PerResistor map[string]float64
	// Occupation is the mean thermal photon number at the temperature of
	// each resistor, weighted by its share: n̄ = Σ κ_R n̄(ω, T_R)/κ.
	Occupation float64
}

// LossResult is Losses' answer.
type LossResult struct {
	Lossless *Result // Q1's modes with every resistor removed
	Modes    []ModeLoss
}

// LossOptions sets the temperature of each resistor (by lower-cased name);
// any resistor not listed is at Temperature.
type LossOptions struct {
	Temperature float64
	Resistor    map[string]float64
	// DriveStep and DriveStop stand in for a transient's print step and
	// stop time when a drive's waveform leaves SPICE3 defaults to them
	// (OpenNode; defaults 1 ns and 1 µs).
	DriveStep, DriveStop float64
}

func (o LossOptions) temp(name string) float64 {
	if t, ok := o.Resistor[lower(name)]; ok {
		return t
	}
	return o.Temperature
}

// bose is n̄(ω, T), 0 at T = 0.
func bose(w, T float64) float64 {
	if T <= 0 || w <= 0 {
		return 0
	}
	return 1 / math.Expm1(HBar*w/(Boltzmann*T))
}

// Losses gives every mode of a weakly damped linear circuit its damping
// rate from each resistor.
func Losses(c *circuit.Circuit, opt LossOptions) (*LossResult, error) {
	if c == nil {
		return nil, ErrNoModes
	}
	if opt.Temperature < 0 {
		return nil, ErrBadTemperature
	}
	d := *c
	d.Elements = nil
	var res []circuit.Element
	for _, e := range c.Elements {
		if e.Kind == circuit.Resistor {
			if !(e.Value > 0) {
				return nil, fmt.Errorf("%w: %s = %g Ω", ErrNotLossless, e.Name, e.Value)
			}
			if t := opt.temp(e.Name); t < 0 {
				return nil, ErrBadTemperature
			}
			res = append(res, e)
			continue
		}
		d.Elements = append(d.Elements, e)
	}
	lin, err := Quantize(&d, Options{})
	if err != nil {
		return nil, fmt.Errorf("%w: lossless part: %v", ErrLossTopology, err)
	}
	out := &LossResult{Lossless: lin}
	for _, m := range lin.Modes {
		ml := ModeLoss{Omega: m.Omega, PerResistor: map[string]float64{}}
		occ := 0.0
		for _, r := range res {
			dx := m.Shape[r.Nodes[0]] - m.Shape[r.Nodes[1]]
			k := dx * dx / r.Value
			ml.PerResistor[r.Name] += k
			ml.Kappa += k
			occ += k * bose(m.Omega, opt.temp(r.Name))
		}
		if ml.Kappa > 0 {
			ml.Q = m.Omega / ml.Kappa
			ml.Occupation = occ / ml.Kappa
		} else {
			ml.Q = math.Inf(1)
		}
		out.Modes = append(out.Modes, ml)
	}
	return out, nil
}

// Bath is one resistor seen by an open quantum system: its resistance and
// temperature and the flux across it as an operator on the system's levels.
type Bath struct {
	Name        string
	R           float64
	Temperature float64
	Flux        [][]complex128 // ⟨i|Φ_R|j⟩ [Wb]
}

// spectrum is S_I(ω)/ħ², the rate per Wb² of a transition that hands ħω to
// the bath (ω > 0 emission, ω < 0 absorption, ω = 0 dephasing, 2kT/R).
func (b Bath) spectrum(w float64) float64 {
	switch {
	case w > 0:
		return 2 * w / (HBar * b.R) * (bose(w, b.Temperature) + 1)
	case w < 0:
		return 2 * -w / (HBar * b.R) * bose(-w, b.Temperature)
	default:
		return 2 * Boltzmann * b.Temperature / (b.R * HBar * HBar)
	}
}

// Drive is a current source acting on the levels: H_d(t) = −I(t)·Φ, with
// I(t) the current it injects into the node whose flux Φ is (⟨i|Φ|j⟩ in
// the energy basis). Its power into the circuit is I·⟨V⟩ = I·d⟨Φ⟩/dt, the
// source's own power, and it is booked as the drive's work on the ledger.
type Drive struct {
	Name string
	I    func(t float64) float64 // injected current [A]
	Flux [][]complex128          // ⟨i|Φ|j⟩ [Wb]
}

// Open is a system of levels damped by resistor baths and driven by
// current sources. It keeps scratch space, so one Open must not run two
// Evolve calls at once (build one per goroutine).
type Open struct {
	Energies []float64 // [J]
	Baths    []Bath
	// Drives add −I(t)Φ to H (coherent part, interaction picture). The
	// dissipators stay those of the undriven levels, valid while the drive
	// is weak against the level spacings (the usual driven Lindblad form;
	// Breuer & Petruccione 2002 §3.3).
	Drives []Drive
	jumps  []jump
	hd     [][]complex128 // scratch: the drive in the interaction picture
}

type entry struct {
	i, j int
	v    complex128
}

type jump struct {
	bath int
	rate float64        // S/ħ²
	op   [][]complex128 // A(ω), dense (kept for Steady and inspection)
	a    []entry        // A's non-zeros
	aa   []entry        // A†A's non-zeros
}

func newJump(bath int, rate float64, op [][]complex128) jump {
	J := jump{bath: bath, rate: rate, op: op}
	n := len(op)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			if op[i][j] != 0 {
				J.a = append(J.a, entry{i, j, op[i][j]})
			}
		}
	}
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			var s complex128
			for k := 0; k < n; k++ {
				s += cmplx.Conj(op[k][i]) * op[k][j]
			}
			if s != 0 {
				J.aa = append(J.aa, entry{i, j, s})
			}
		}
	}
	return J
}

// NewOpen builds the Davies–Lindblad generator: one jump operator per bath
// and Bohr frequency (frequencies within 1e-9 of the level span are one,
// so an equally spaced ladder gets the collective operator a).
func NewOpen(energies []float64, baths []Bath) (*Open, error) {
	n := len(energies)
	if n < 2 {
		return nil, ErrNoModes
	}
	for _, b := range baths {
		if !(b.R > 0) || b.Temperature < 0 || len(b.Flux) != n {
			return nil, fmt.Errorf("%w: bath %s", ErrLossTopology, b.Name)
		}
	}
	span := energies[n-1] - energies[0]
	o := &Open{Energies: energies, Baths: baths}
	for bi, b := range baths {
		type group struct {
			w  float64
			op [][]complex128
		}
		var gs []group
		for i := 0; i < n; i++ { // from i to j
			for j := 0; j < n; j++ {
				a := b.Flux[j][i]
				if cmplx.Abs(a) == 0 {
					continue
				}
				w := (energies[i] - energies[j]) / HBar
				if math.Abs(w)*HBar < 1e-12*span {
					w = 0
				}
				k := -1
				for g := range gs {
					if math.Abs(gs[g].w-w)*HBar <= 1e-9*span {
						k = g
						break
					}
				}
				if k < 0 {
					gs = append(gs, group{w: w, op: zerosC(n)})
					k = len(gs) - 1
				}
				gs[k].op[j][i] += a
			}
		}
		for _, g := range gs {
			if r := b.spectrum(g.w); r > 0 {
				o.jumps = append(o.jumps, newJump(bi, r, g.op))
			}
		}
	}
	return o, nil
}

func zerosC(n int) [][]complex128 {
	m := make([][]complex128, n)
	for i := range m {
		m[i] = make([]complex128, n)
	}
	return m
}

// derivative returns dρ/dt in the interaction picture (the secular
// dissipator commutes with the free rotation) and each bath's heat flow,
// −Tr(H·D_b[ρ]) with H diagonal.
//
// work[d] receives drive d's power into the levels, Tr(H₀·ρ̇_d).
func (o *Open) derivative(t float64, rho [][]complex128, d [][]complex128, heat, work []float64) {
	for i := range d {
		for j := range d[i] {
			d[i][j] = 0
		}
	}
	for k := range heat {
		heat[k] = 0
	}
	E := o.Energies
	n := len(rho)
	for di, D := range o.Drives {
		work[di] = 0
		I := D.I(t)
		if I == 0 {
			continue
		}
		// H̃_ij = −I Φ_ij e^(i(E_i − E_j)t/ħ); ρ̇ = −(i/ħ)[H̃, ρ].
		if o.hd == nil || len(o.hd) != n {
			o.hd = zerosC(n)
		}
		H := o.hd
		for i := 0; i < n; i++ {
			for j := 0; j < n; j++ {
				H[i][j] = 0
				if D.Flux[i][j] != 0 {
					H[i][j] = complex(-I, 0) * D.Flux[i][j] * cmplx.Exp(complex(0, (E[i]-E[j])*t/HBar))
				}
			}
		}
		for i := 0; i < n; i++ {
			for j := 0; j < n; j++ {
				var c complex128
				for k := 0; k < n; k++ {
					c += H[i][k]*rho[k][j] - rho[i][k]*H[k][j]
				}
				v := complex(0, -1/HBar) * c
				d[i][j] += v
				if i == j {
					work[di] += E[i] * real(v)
				}
			}
		}
	}
	for _, J := range o.jumps {
		g := complex(J.rate, 0)
		h := 0.0
		// γ A ρ A†: (AρA†)_{ik} = Σ A_ij ρ_jl conj(A_kl).
		for _, x := range J.a {
			for _, y := range J.a {
				v := g * x.v * rho[x.j][y.j] * cmplx.Conj(y.v)
				d[x.i][y.i] += v
				if x.i == y.i {
					h -= E[x.i] * real(v)
				}
			}
		}
		// −½γ(A†Aρ + ρA†A).
		for _, x := range J.aa {
			for l := range rho {
				d[x.i][l] -= 0.5 * g * x.v * rho[x.j][l]
				d[l][x.j] -= 0.5 * g * rho[l][x.i] * x.v
			}
			h += E[x.i] * real(g*x.v*rho[x.j][x.i])
		}
		heat[J.bath] += h
	}
}

// Trajectory is a run of the master equation.
type Trajectory struct {
	Time []float64
	// Rho[k] is the density matrix at Time[k] in the interaction picture
	// (populations are the same in the lab frame; use Expect for others).
	Rho [][][]complex128
	// Energy is Tr(ρH₀) [J]; Heat[b] the heat delivered to bath b by then;
	// Work[d] the work drive d has done on the levels by then [J].
	Energy []float64
	Heat   [][]float64
	Work   [][]float64
	// LedgerResidual is the largest |E(t) − E(0) + ΣQ_b(t) − ΣW_d(t)| over
	// the run, relative to the largest |E| (zero but for round-off and,
	// with drives, the Runge–Kutta error of the work integral).
	LedgerResidual float64
}

// Evolve integrates the master equation from rho0 for duration t with
// fixed classical fourth-order Runge–Kutta steps (deterministic); every
// `save` steps it records a point.
func (o *Open) Evolve(rho0 [][]complex128, t float64, steps, save int) (*Trajectory, error) {
	n := len(o.Energies)
	if len(rho0) != n || steps <= 0 || !(t > 0) {
		return nil, fmt.Errorf("%w: bad initial state or time span", ErrLossTopology)
	}
	if save <= 0 {
		save = 1
	}
	nb := len(o.Baths)
	rho := zerosC(n)
	for i := range rho {
		copy(rho[i], rho0[i])
	}
	energy := func(r [][]complex128) float64 {
		e := 0.0
		for i := 0; i < n; i++ {
			e += o.Energies[i] * real(r[i][i])
		}
		return e
	}
	tr := &Trajectory{}
	Q := make([]float64, nb)
	nd := len(o.Drives)
	W := make([]float64, nd)
	scale := math.Abs(o.Energies[n-1])
	E0 := energy(rho)
	record := func(time float64) {
		c := zerosC(n)
		for i := range c {
			copy(c[i], rho[i])
		}
		tr.Time = append(tr.Time, time)
		tr.Rho = append(tr.Rho, c)
		e := energy(rho)
		tr.Energy = append(tr.Energy, e)
		tr.Heat = append(tr.Heat, append([]float64(nil), Q...))
		tr.Work = append(tr.Work, append([]float64(nil), W...))
		s := e - E0
		for _, q := range Q {
			s += q
		}
		for _, w := range W {
			s -= w
		}
		tr.LedgerResidual = math.Max(tr.LedgerResidual, math.Abs(s)/scale)
	}
	record(0)
	h := t / float64(steps)
	k := [4][][]complex128{zerosC(n), zerosC(n), zerosC(n), zerosC(n)}
	hk := [4][]float64{make([]float64, nb), make([]float64, nb), make([]float64, nb), make([]float64, nb)}
	wk := [4][]float64{make([]float64, nd), make([]float64, nd), make([]float64, nd), make([]float64, nd)}
	stage := zerosC(n)
	for s := 1; s <= steps; s++ {
		t0 := float64(s-1) * h
		for st := 0; st < 4; st++ {
			if st == 0 {
				o.derivative(t0, rho, k[0], hk[0], wk[0])
				continue
			}
			f := 0.5
			if st == 3 {
				f = 1
			}
			for i := 0; i < n; i++ {
				for j := 0; j < n; j++ {
					stage[i][j] = rho[i][j] + complex(f*h, 0)*k[st-1][i][j]
				}
			}
			o.derivative(t0+f*h, stage, k[st], hk[st], wk[st])
		}
		for i := 0; i < n; i++ {
			for j := 0; j < n; j++ {
				rho[i][j] += complex(h/6, 0) * (k[0][i][j] + 2*k[1][i][j] + 2*k[2][i][j] + k[3][i][j])
			}
		}
		for b := range Q {
			Q[b] += h / 6 * (hk[0][b] + 2*hk[1][b] + 2*hk[2][b] + hk[3][b])
		}
		for b := range W {
			W[b] += h / 6 * (wk[0][b] + 2*wk[1][b] + 2*wk[2][b] + wk[3][b])
		}
		if s%save == 0 || s == steps {
			record(float64(s) * h)
		}
	}
	return tr, nil
}

// Expect is ⟨X⟩ at Time[k] in the lab frame for an operator given in the
// energy basis: Σ ρ̃_ij e^(−i(E_i − E_j)t/ħ) X_ji.
func (o *Open) Expect(tr *Trajectory, k int, X [][]complex128) float64 {
	t := tr.Time[k]
	r := tr.Rho[k]
	var s complex128
	for i := range r {
		for j := range r {
			s += r[i][j] * cmplx.Exp(complex(0, -(o.Energies[i]-o.Energies[j])*t/HBar)) * X[j][i]
		}
	}
	return real(s)
}

// Steady is the stationary populations of the rate (Pauli) equation the
// populations obey under the secular master equation, by power iteration on
// exp-free form: solves W p = 0 with Σp = 1 by Gaussian elimination.
func (o *Open) Steady() ([]float64, error) {
	n := len(o.Energies)
	W := newMat(n)
	for _, J := range o.jumps {
		for i := 0; i < n; i++ {
			for j := 0; j < n; j++ {
				if i == j {
					continue
				}
				g := J.rate * sq(cmplx.Abs(J.op[j][i])) // i → j
				W[j][i] += g
				W[i][i] -= g
			}
		}
	}
	// Replace the last equation by normalization.
	b := make([]float64, n)
	for j := 0; j < n; j++ {
		W[n-1][j] = 1
	}
	b[n-1] = 1
	p, err := gauss(W, b)
	if err != nil {
		return nil, fmt.Errorf("%w: %v", ErrSingular, err)
	}
	return p, nil
}

func sq(x float64) float64 { return x * x }

// gauss solves A x = b with partial pivoting (A, b overwritten).
func gauss(A [][]float64, b []float64) ([]float64, error) {
	n := len(b)
	for c := 0; c < n; c++ {
		p := c
		for r := c + 1; r < n; r++ {
			if math.Abs(A[r][c]) > math.Abs(A[p][c]) {
				p = r
			}
		}
		if A[p][c] == 0 {
			return nil, errors.New("singular rate matrix")
		}
		A[c], A[p] = A[p], A[c]
		b[c], b[p] = b[p], b[c]
		for r := c + 1; r < n; r++ {
			f := A[r][c] / A[c][c]
			for k := c; k < n; k++ {
				A[r][k] -= f * A[c][k]
			}
			b[r] -= f * b[c]
		}
	}
	x := make([]float64, n)
	for r := n - 1; r >= 0; r-- {
		s := b[r]
		for k := r + 1; k < n; k++ {
			s -= A[r][k] * x[k]
		}
		x[r] = s / A[r][r]
	}
	return x, nil
}

// OpenNode builds the open system of a one-node circuit (any nonlinear
// capacitors, inductors and junctions of QuantizeNonlinear) damped by the
// resistors from its node to ground, each at its temperature in opt, and
// driven by its current sources (PULSE, SIN, EXP, PWL or DC; SPICE3
// defaults resolved with opt.DriveStep and opt.DriveStop).
func OpenNode(c *circuit.Circuit, nopt NonlinearOptions, opt LossOptions) (*Open, *NonlinearResult, error) {
	if c == nil {
		return nil, nil, ErrNoModes
	}
	d := *c
	d.Elements = nil
	var baths []Bath
	var rs, is []circuit.Element
	for _, e := range c.Elements {
		if e.Kind == circuit.CurrentSource {
			is = append(is, e)
			continue
		}
		if e.Kind == circuit.Resistor {
			if !(e.Value > 0) {
				return nil, nil, fmt.Errorf("%w: %s = %g Ω", ErrNotLossless, e.Name, e.Value)
			}
			rs = append(rs, e)
			continue
		}
		d.Elements = append(d.Elements, e)
	}
	nr, err := QuantizeNonlinear(&d, nopt)
	if err != nil {
		return nil, nil, err
	}
	for _, e := range rs {
		T := opt.temp(e.Name)
		if T < 0 {
			return nil, nil, ErrBadTemperature
		}
		sign := complex(1, 0)
		if e.Nodes[0] == 0 {
			sign = -1
		}
		f := zerosC(len(nr.Flux))
		for i := range f {
			for j := range f {
				f[i][j] = sign * nr.Flux[i][j]
			}
		}
		baths = append(baths, Bath{Name: e.Name, R: e.Value, Temperature: T, Flux: f})
	}
	o, err := NewOpen(nr.Energies, baths)
	if err != nil {
		return nil, nil, err
	}
	for _, e := range is {
		// SPICE: the source's current leaves n+ and enters n−.
		sign := 1.0
		if e.Nodes[0] != 0 {
			sign = -1
		}
		f := device.WaveFunc(e.Wave, e.Value, opt.DriveStep, opt.DriveStop)
		o.Drives = append(o.Drives, Drive{Name: e.Name, I: func(t float64) float64 { return sign * f(t) }, Flux: nr.Flux})
	}
	return o, nr, nil
}
