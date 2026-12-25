// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"io"
	"math"
	"math/cmplx"
)

// A charged pole on the ship's axis with a coil round it, E and B driven at
// one frequency (user design, 2026-12-22). The pole's E is radial, so E×B
// points up the pole only where B circles it: a toroidal winding (current up
// the inside, down the outside), or a current along the pole. A solenoid's
// axial B makes E×B circle the pole instead: with the pole at the centre of
// an ordinary coil both fields lie in planes through the axis, fringes
// included, so E×B has no upward part at any point.
//
// With both in phase E×B ∝ sin²ωt never reverses. That is the field's
// momentum density ε0·E×B (and its energy flow E×B/μ0), not a force: the
// force on all the charges and currents together is
//
//	F = −dG/dt − (momentum radiated per second),   G = ε0∫E×B dV
//
// (Jackson, Classical Electrodynamics, 3rd ed., §6.7). G returns to the same
// value every cycle, so only the radiated part survives averaging, and it is
// at most P/c.

const (
	pcEps0 = 8.8541878128e-12
	pcMu0  = 1.25663706212e-6
	pcC    = 299792458.0
)

// PoleCoil is the declared geometry [m] and drive (amplitudes).
type PoleCoil struct {
	Z0, Z1 float64 // pole's ends above the hull plate
	Rh     float64 // hull plate radius; it carries the pole's opposite charge
	R1, R2 float64 // toroidal winding: inner and outer radius
	ZA, ZB float64 // toroidal winding: bottom and top
	Q      float64 // charge on the pole, spread evenly [C]
	NI     float64 // ampere-turns of the winding
	F      float64 // frequency [Hz]
}

// DefaultPoleCoil: 1 m pole at about 1 MV on the 2 m hull, 0.1 T at the
// winding's inner wall, 10 kHz. All chosen here, none given by the user.
func DefaultPoleCoil() PoleCoil {
	return PoleCoil{Z0: 0.1, Z1: 1.1, Rh: 2, R1: 0.2, R2: 0.5, ZA: 0.3, ZB: 0.9,
		Q: 18e-6, NI: 1e5, F: 1e4}
}

// BPhi is the winding's field at radius rho inside it [T]; zero outside.
func (p PoleCoil) BPhi(rho float64) float64 { return pcMu0 * p.NI / (2 * math.Pi * rho) }

// mid calls f at the midpoints of n equal cells of [a, b] with their width.
func mid(a, b float64, n int, f func(x, dx float64)) {
	h := (b - a) / float64(n)
	for i := 0; i < n; i++ {
		f(a+(float64(i)+0.5)*h, h)
	}
}

// field is the static E of the pole's line charge and the plate's opposite
// charge at (rho, z), z > 0.
func (p PoleCoil) field(rho, z float64) (er, ez float64) {
	k := 1 / (4 * math.Pi * pcEps0)
	lam := p.Q / (p.Z1 - p.Z0)
	u0, u1 := z-p.Z0, z-p.Z1
	d0, d1 := math.Hypot(rho, u0), math.Hypot(rho, u1)
	er = k * lam / rho * (u0/d0 - u1/d1)
	ez = k * lam * (1/d1 - 1/d0)
	sig := -p.Q / (math.Pi * p.Rh * p.Rh)
	mid(0, p.Rh, 60, func(s, ds float64) {
		mid(0, math.Pi, 48, func(ph, dph float64) {
			dx := rho - s*math.Cos(ph)
			r2 := dx*dx + s*s*math.Sin(ph)*math.Sin(ph) + z*z
			w := 2 * k * sig * s * ds * dph / (r2 * math.Sqrt(r2))
			er += w * dx
			ez += w * z
		})
	})
	return
}

// MomentumAmp is ε0∫E_ρ·B_φ dV over the winding, at both peaks [N·s].
func (p PoleCoil) MomentumAmp() float64 {
	g := 0.0
	mid(p.R1, p.R2, 40, func(r, dr float64) {
		mid(p.ZA, p.ZB, 60, func(z, dz float64) {
			er, _ := p.field(r, z)
			g += pcEps0 * er * p.BPhi(r) * 2 * math.Pi * r * dr * dz
		})
	})
	return g
}

// aZ is the winding's vector potential along z at (rho, z), from curl A = B
// by the Biot–Savart form A = (1/4π)∫B×R/R³ dV.
func (p PoleCoil) aZ(rho, z float64) float64 {
	a := 0.0
	mid(p.R1, p.R2, 16, func(s, ds float64) {
		b := p.BPhi(s)
		mid(0, math.Pi, 48, func(ph, dph float64) {
			// (φ̂ × R)_z = −(R·ρ̂'), R from source to field point.
			rr := rho*math.Cos(ph) - s
			d2 := rho*rho + s*s - 2*rho*s*math.Cos(ph)
			// ∫dz'/(d²+(z−z')²)^{3/2} in closed form.
			t := func(u float64) float64 { return u / (d2 * math.Sqrt(d2+u*u)) }
			a -= 2 / (4 * math.Pi) * b * rr * s * ds * dph * (t(z-p.ZA) - t(z-p.ZB))
		})
	})
	return a
}

// ForceAmps returns the two Lorentz-force amplitudes per unit ω:
//
//	pole + hull:  F(t) = −charge·(dNI/dt)  (the winding's induced E)
//	winding:      F(t) = −(dcharge/dt)·NI  (its current in the pole's B)
//
// with charge and NI in units of their peaks. The balance F = −dG/dt with
// G ∝ charge·NI needs each amplitude to equal MomentumAmp.
func (p PoleCoil) ForceAmps() (pole, winding float64) {
	mid(p.Z0, p.Z1, 60, func(z, dz float64) { pole += p.Q / (p.Z1 - p.Z0) * dz * p.aZ(0, z) })
	mid(0, p.Rh, 100, func(s, ds float64) {
		pole -= p.Q / (math.Pi * p.Rh * p.Rh) * 2 * math.Pi * s * ds * p.aZ(s, 0)
	})
	// B of the pole's charging current by Ampère–Maxwell round a circle:
	// conduction current feeding the charge above z, plus displacement.
	bOverQdot := func(rho, z float64) float64 {
		enc := (p.Z1 - z) / (p.Z1 - p.Z0)
		mid(0, rho, 40, func(s, ds float64) {
			_, ez := p.field(s, z)
			enc += pcEps0 * ez * 2 * math.Pi * s * ds / p.Q
		})
		return pcMu0 * enc / (2 * math.Pi * rho)
	}
	mid(p.R1, p.R2, 24, func(r, dr float64) {
		// Top current runs outward (up-force K_ρ·B_φ), bottom inward.
		winding -= p.NI * p.Q * dr * (bOverQdot(r, p.ZB) - bOverQdot(r, p.ZA))
	})
	return
}

// Radiated returns the mean radiated power [W] and the mean force on the
// whole device along +z [N] at frequency f, with the coil's current leading
// the pole's charge by delta, from the exact far field of the prescribed,
// charge-conserving currents (retardation kept).
func (p PoleCoil) Radiated(f, delta float64) (power, force float64) {
	w := 2 * math.Pi * f
	k := w / pcC
	eta := pcMu0 * pcC
	iq := complex(0, -w*p.Q)                               // dQ/dt, e^{−iωt}
	ni := complex(p.NI, 0) * cmplx.Exp(complex(0, -delta)) // ampere-turns
	mid(0, math.Pi, 200, func(th, dth float64) {
		st, ct := math.Sincos(th)
		ez := func(z float64) complex128 { return cmplx.Exp(complex(0, -k*z*ct)) }
		var nz, nx complex128
		// Pole: full current up to Z0, then falling to zero at Z1.
		mid(0, p.Z0, 10, func(z, dz float64) { nz += iq * ez(z) * complex(dz, 0) })
		mid(p.Z0, p.Z1, 80, func(z, dz float64) {
			nz += iq * ez(z) * complex((p.Z1-z)/(p.Z1-p.Z0)*dz, 0)
		})
		radial := func(i complex128, z, a, b float64, g func(float64) float64) {
			mid(a, b, 100, func(r, dr float64) {
				nx += i * complex(0, -math.J1(k*r*st)*g(r)*dr) * ez(z)
			})
		}
		one := func(float64) float64 { return 1 }
		// Hull: current flows in to the pole's foot.
		radial(-iq, 0, 0, p.Rh, func(r float64) float64 { return 1 - r*r/(p.Rh*p.Rh) })
		mid(p.ZA, p.ZB, 60, func(z, dz float64) {
			nz += ni * ez(z) * complex((math.J0(k*p.R1*st)-math.J0(k*p.R2*st))*dz, 0)
		})
		radial(ni, p.ZB, p.R1, p.R2, one)
		radial(-ni, p.ZA, p.R1, p.R2, one)
		n := complex(ct, 0)*nx - complex(st, 0)*nz
		u := eta * k * k / (32 * math.Pi * math.Pi) * (real(n)*real(n) + imag(n)*imag(n))
		dp := u * 2 * math.Pi * st * dth
		power += dp
		force -= dp * ct / pcC
	})
	return
}

// MediumForce is the mean upward force [N] on a conducting gas in the
// winding that carries a radial current of amplitude ir in phase with B; the
// ship takes the opposite force.
func (p PoleCoil) MediumForce(ir float64) float64 {
	return 0.5 * ir * pcMu0 * p.NI * math.Log(p.R2/p.R1) / (2 * math.Pi)
}

func writePoleCoil(out io.Writer) {
	p := DefaultPoleCoil()
	w := 2 * math.Pi * p.F
	rm, zm := (p.R1+p.R2)/2, (p.ZA+p.ZB)/2
	er, _ := p.field(rm, zm)
	b := p.BPhi(rm)
	g := p.MomentumAmp()
	fp, fw := p.ForceAmps()
	fmt.Fprintf(out, "Charged pole with a coil round it (declared: pole %.0f m, Q %.0f µC, hull radius %.0f m,\n", p.Z1-p.Z0, p.Q*1e6, p.Rh)
	fmt.Fprintf(out, "toroidal winding r %.1f–%.1f m, z %.1f–%.1f m, %.0f kA-turns, %.0f kHz)\n\n", p.R1, p.R2, p.ZA, p.ZB, p.NI/1e3, p.F/1e3)
	fmt.Fprintf(out, "mid-winding r %.2f m: E %.4g V/m radial, B %.4g T round the pole\n", rm, er, b)
	fmt.Fprintf(out, "  peak E×B/μ0 = %.4g W/m² up; mean over a cycle, in phase: half of that\n", er*b/pcMu0)
	fmt.Fprintf(out, "  ordinary coil instead: B along the pole, E×B circles the pole, upward part 0\n\n")
	fmt.Fprintf(out, "field momentum peak ε0∫E×B dV            %.4g N·s\n", g)
	fmt.Fprintf(out, "force swing on the whole ship ½ωG        ±%.4g N at %.0f kHz, mean 0\n", 0.5*w*g, 2*p.F/1e3)
	fmt.Fprintf(out, "Lorentz forces: pole+hull/ωG %.5f, winding/ωG %.5f (1 = balance)\n", fp/g, fw/g)
	fmt.Fprintf(out, "\nmean force left over = radiated momentum\n  f            P radiated     mean force     |F|c/P\n")
	for _, f := range []float64{1e4, 1e6, 1e7, 3e7, 1e8, 2e8} {
		pw, fz := p.Radiated(f, 0)
		fmt.Fprintf(out, "  %-10.3g   %-12.4g   %+-12.4g   %.3g\n", f, pw, fz, math.Abs(fz)*pcC/pw)
	}
	weight := 1e4 * 9.80665
	fmt.Fprintf(out, "\nwith a conducting gas in the winding (radial current I_r in phase with B):\n")
	fmt.Fprintf(out, "  mean force on the gas %.4g N per kA, up; the ship gets the same, down\n", p.MediumForce(1e3))
	fmt.Fprintf(out, "  to lift 10 t (%.4g N): I_r %.4g A, and the coil reversed so the gas goes down\n", weight, weight/p.MediumForce(1))
}
