// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package device

import (
	"errors"
	"fmt"
	"math"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/exchange"
)

// FluxQuantum is the superconducting flux quantum Φ₀ = h/2e [Wb], exact in
// the 2019 SI (h = 6.62607015e-34 J·s, e = 1.602176634e-19 C).
const FluxQuantum = 6.62607015e-34 / (2 * 1.602176634e-19)

// ErrOverCritical is returned when a DC operating point asks a junction to
// carry more than its critical current: no static phase exists, the
// junction is in its voltage state and only a transient describes it.
var ErrOverCritical = errors.New("device: junction current exceeds its critical current at DC")

// Josephson is a Josephson junction in the RCSJ model (Stewart 1968;
// McCumber 1968; Tinkham, Introduction to Superconductivity, 2nd ed.,
// §6.3): the supercurrent i_s = I_c·sin φ, with the phase following the
// voltage, dφ/dt = (2π/Φ₀)·v (the AC Josephson relation, Josephson 1962),
// in parallel with the shunt conductance 1/R_N and capacitance C.
//
// The junction is the flux-controlled nonlinear inductor of Kron's
// node-pair frame: with ψ = ∫v dt, i_s = I_c·sin(2πψ/Φ₀), so it stores
// E_J·(1 − cos φ), E_J = I_cΦ₀/2π (Devoret 1995; the potential energy that
// quantum.QuantizeNonlinear later quantizes). Its supercurrent is a branch
// unknown, so at DC it is a short circuit carrying any |i| ≤ I_c, the phase
// then being arcsin(i/I_c).
//
// Maxwell derivation (CLAUDE.md §3c): the shunt rows are Ohm's law and the
// displacement current; the supercurrent is the London–Josephson current
// across the barrier, whose phase is the line integral of the vector
// potential between the electrodes (gauge-invariant phase), so the AC
// relation is Faraday's law for the junction's flux ψ.
type Josephson struct {
	Base
	Ic, R, C float64
	ic       float64
	hasIC    bool
	branch   int

	// Linearization of the most recent transient Load: φ = phiA·v + phiB.
	phiA, phiB float64
	gC, iChist float64 // capacitor companion i_C = gC·v + iChist
	tran       bool
	opMode     bool
	omega      float64

	vPrev, phiPrev, iCPrev float64
	phiAcc                 float64
	hist, histC            history
}

// NewJosephson builds a junction from its element and JJ model.
func NewJosephson(e circuit.Element, m circuit.Model) *Josephson {
	area := e.Area
	if area == 0 {
		area = 1
	}
	j := &Josephson{Base: newBase(e), Ic: m.Params["icrit"] * area, C: m.Params["cap"] * area, ic: e.IC, hasIC: e.HasIC}
	if rn := m.Params["rn"]; rn > 0 {
		j.R = rn / area
	}
	_ = j.SetIntrinsic(exchange.Electrical, exchange.Both, "terminals connect inside the network; stores ½Cv² + E_J(1 − cos φ)")
	if j.R > 0 {
		_ = j.SetIntrinsic(exchange.Thermal, exchange.Out, "Joule heating of the shunt R_N, v²/R_N, to surroundings")
	}
	return j
}

// EJ is the Josephson energy I_cΦ₀/2π [J].
func (j *Josephson) EJ() float64 { return j.Ic * FluxQuantum / (2 * math.Pi) }

// Phase returns the accepted junction phase [rad].
func (j *Josephson) Phase() float64 { return j.phiAcc }

const kappaJ = 2 * math.Pi / FluxQuantum // dφ/dt per volt [rad/(V·s)]

// Setup maps nodes and allocates the supercurrent branch.
func (j *Josephson) Setup(ctx *SetupContext) error {
	j.setupNodes(ctx)
	j.branch = ctx.AllocBranch()
	return nil
}

// Load stamps the junction for the current mode.
func (j *Josephson) Load(ctx *LoadContext) error {
	p, n, k := j.u[0], j.u[1], j.branch
	ctx.M.Add(p, k, 1)
	ctx.M.Add(n, k, -1)
	if j.R > 0 {
		g := 1 / j.R
		ctx.M.Add(p, p, g)
		ctx.M.Add(n, n, g)
		ctx.M.Add(p, n, -g)
		ctx.M.Add(n, p, -g)
	}
	j.tran, j.opMode = false, false
	switch ctx.Mode {
	case ModeOP, ModeTranOP:
		// Short circuit: V(n+) − V(n−) = 0; the supercurrent is free.
		j.opMode = true
		if ix := at(ctx.X, k); math.Abs(ix) > j.Ic*(1+1e-9) && ctx.X != nil {
			return fmt.Errorf("%w: %s carries %g A, I_c = %g A", ErrOverCritical, j.name, ix, j.Ic)
		}
		ctx.M.Add(k, p, 1)
		ctx.M.Add(k, n, -1)
		return nil
	case ModeUICInit:
		ctx.M.Add(k, k, 1)
		ctx.AddRHS(k, j.Ic*math.Sin(j.phiPrev))
		if j.C > 0 { // hold the capacitor at its initial voltage (0)
			g := uicConductance
			ctx.M.Add(p, p, g)
			ctx.M.Add(n, n, g)
			ctx.M.Add(p, n, -g)
			ctx.M.Add(n, p, -g)
			ctx.AddRHS(p, g*j.vPrev)
			ctx.AddRHS(n, -g*j.vPrev)
		}
		return nil
	}
	j.tran = true
	if ctx.Method == Trapezoidal {
		j.phiA = kappaJ * ctx.H / 2
		j.phiB = j.phiPrev + j.phiA*j.vPrev
		j.gC = 2 * j.C / ctx.H
		j.iChist = -(j.gC*j.vPrev + j.iCPrev)
	} else {
		j.phiA = kappaJ * ctx.H
		j.phiB = j.phiPrev
		j.gC = j.C / ctx.H
		j.iChist = -j.gC * j.vPrev
	}
	// Supercurrent row: i_s − g·v = I_c sin φ* − g·v*, linearized at v*.
	v := 0.0
	if p >= 0 {
		v += at(ctx.X, p)
	}
	if n >= 0 {
		v -= at(ctx.X, n)
	}
	phi := j.phiA*v + j.phiB
	g := j.Ic * math.Cos(phi) * j.phiA
	ctx.M.Add(k, k, 1)
	ctx.M.Add(k, p, -g)
	ctx.M.Add(k, n, g)
	ctx.AddRHS(k, j.Ic*math.Sin(phi)-g*v)
	if j.C > 0 {
		ctx.M.Add(p, p, j.gC)
		ctx.M.Add(n, n, j.gC)
		ctx.M.Add(p, n, -j.gC)
		ctx.M.Add(n, p, -j.gC)
		ctx.AddRHS(p, -j.iChist)
		ctx.AddRHS(n, j.iChist)
	}
	return nil
}

// parts returns the supercurrent, capacitor current and phase at x.
func (j *Josephson) parts(x []float64) (is, iC, phi float64) {
	v := j.voltage(x)
	is = x[j.branch]
	switch {
	case j.tran:
		phi = j.phiA*v + j.phiB
		iC = j.gC*v + j.iChist
	case j.opMode:
		phi = math.Asin(math.Max(-1, math.Min(1, is/j.Ic)))
	default:
		phi = j.phiPrev
	}
	return is, iC, phi
}

// Operating returns the terminal voltage and total current (supercurrent
// + shunt + displacement); the shunt's v²/R is the dissipated part.
func (j *Josephson) Operating(x []float64) OperatingPoint {
	v := j.voltage(x)
	is, iC, _ := j.parts(x)
	i := is + iC
	pr := 0.0
	if j.R > 0 {
		i += v / j.R
		pr = v * v / j.R
	}
	return OperatingPoint{Voltage: v, Current: i, PowerAbsorbed: v * i, StoragePower: v*i - pr}
}

// Accept commits the phase and the capacitor state.
func (j *Josephson) Accept(x []float64, t float64, mode Mode) {
	switch mode {
	case ModeUICInit:
		j.iCPrev = 0
		j.hist.reset()
		j.histC.reset()
	case ModeOP, ModeTranOP:
		_, _, phi := j.parts(x)
		j.phiPrev, j.vPrev, j.iCPrev = phi, 0, 0
		j.hist.reset()
		j.histC.reset()
	default:
		_, iC, phi := j.parts(x)
		j.phiPrev, j.vPrev, j.iCPrev = phi, j.voltage(x), iC
	}
	j.phiAcc = j.phiPrev
	j.hist.push(t, j.phiPrev/kappaJ)
	j.histC.push(t, j.C*j.vPrev)
}

// SetInitialCondition loads the UIC state: the IC phase (0 if none) and
// zero voltage.
func (j *Josephson) SetInitialCondition() {
	j.vPrev, j.phiPrev = 0, 0
	if j.hasIC {
		j.phiPrev = j.ic
	}
	j.phiAcc = j.phiPrev
}

// StoredEnergy is ½Cv² + E_J(1 − cos φ) at op's solution: the phase is the
// one the most recent Load's integration formula gives for op.Voltage.
func (j *Josephson) StoredEnergy(op OperatingPoint) float64 {
	phi := j.phiPrev
	switch {
	case j.tran:
		phi = j.phiA*op.Voltage + j.phiB
	case j.opMode:
		is := op.Current
		if j.R > 0 {
			is -= op.Voltage / j.R
		}
		phi = math.Asin(math.Max(-1, math.Min(1, is/j.Ic)))
	}
	return 0.5*j.C*op.Voltage*op.Voltage + j.EJ()*(1-math.Cos(phi))
}

// Truncate limits the step from the flux (phase) and charge histories, and
// keeps the phase advance per step below 0.25 rad so the Josephson
// oscillation at f = v/Φ₀ is resolved (≥ 25 points per cycle).
func (j *Josephson) Truncate(x []float64, tc *TruncContext) float64 {
	v := j.voltage(x)
	_, iC, phi := j.parts(x)
	h := lteStep(&j.hist, phi/kappaJ, v, j.vPrev, tc.VnTol, tc)
	if j.C > 0 {
		h = math.Min(h, lteStep(&j.histC, j.C*v, iC, j.iCPrev, tc.AbsTol, tc))
	}
	if av := math.Max(math.Abs(v), math.Abs(j.vPrev)); av > 0 {
		h = math.Min(h, 0.25/(kappaJ*av))
	}
	return h
}

// ExteriorPower: the shunt's heat leaves through the thermal port.
func (j *Josephson) ExteriorPower(c exchange.ChannelID, op OperatingPoint) float64 {
	if c == exchange.Thermal && j.R > 0 {
		return -(op.PowerAbsorbed - op.StoragePower)
	}
	return 0
}

// LoadAC stamps the small-signal model at the accepted phase φ₀: the
// Josephson inductance L_J = Φ₀/(2π I_c cos φ₀) in parallel with R_N and C
// (Tinkham §6.3). The branch row is I = (I_c cos φ₀·2π/Φ₀)/(jω)·V.
func (j *Josephson) LoadAC(ctx *ACContext) error {
	p, n, k := j.u[0], j.u[1], j.branch
	j.omega = ctx.Omega
	ctx.M.Add(p, k, 1)
	ctx.M.Add(n, k, -1)
	if ctx.Omega == 0 {
		ctx.M.Add(k, p, 1)
		ctx.M.Add(k, n, -1)
	} else {
		y := complex(0, -j.Ic*math.Cos(j.phiAcc)*kappaJ/ctx.Omega)
		ctx.M.Add(k, k, 1)
		ctx.M.Add(k, p, -y)
		ctx.M.Add(k, n, y)
	}
	y := complex(0, ctx.Omega*j.C)
	if j.R > 0 {
		y += complex(1/j.R, 0)
	}
	stampY(ctx.M, p, n, y)
	return nil
}

// OperatingAC returns the junction's phasors (total terminal current).
func (j *Josephson) OperatingAC(x []complex128) ACPoint {
	v := j.voltageAC(x)
	y := complex(0, j.omega*j.C)
	if j.R > 0 {
		y += complex(1/j.R, 0)
	}
	i := x[j.branch] + v*y
	return ACPoint{Voltage: v, Current: i}
}

// Limited: the junction does no voltage limiting.
func (j *Josephson) Limited() bool { return false }

// ConvTest checks that the linearized supercurrent at x matches I_c sin φ.
func (j *Josephson) ConvTest(x []float64, reltol, abstol float64) bool {
	if !j.tran {
		return true
	}
	is, _, phi := j.parts(x)
	want := j.Ic * math.Sin(phi)
	return math.Abs(is-want) <= reltol*math.Max(math.Abs(is), math.Abs(want))+abstol
}
