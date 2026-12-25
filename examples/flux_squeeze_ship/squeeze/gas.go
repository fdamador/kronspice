// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Package squeeze is a spark-driven plasma shell that squeezes a trapped axial
// magnetic field (snowplow, Saha, Spitzer, energy books), with the circuits
// kronspice runs beside it. examples/flux_squeeze_ship is the ship built on
// it, examples/plasma_flux the study it came from.
package squeeze

import (
	"math"
	"sync"
)

const (
	Mu0    = 4e-7 * math.Pi
	Eps0   = 8.8541878128e-12
	KB     = 1.380649e-23
	QE     = 1.602176634e-19
	ME     = 9.1093837e-31
	HP     = 6.62607015e-34
	sigSB  = 5.670374e-8
	amu    = 1.66053907e-27
	Torr   = 133.322
	tRoom  = 293.
	tFloor = 1000. // coldest plasma the model follows [K]
)

// Gas is a fill gas in local thermal equilibrium: ionization energies
// (NIST) and ground-state statistical weights of its stages.
type Gas struct {
	Name  string
	Mass  float64   // atom [kg]
	Atoms float64   // atoms per molecule of the cold gas
	Chi   []float64 // ionization energies [eV]
	G     []float64 // weights of stages 0, 1, …
	Line  float64   // line-radiation coefficient [W·m³] (declared)
	Exc   []float64 // resonance line of each stage [eV]; none: no such light
	F     []float64 // its oscillator strength
	tab   *table
}

var (
	Argon = Gas{Name: "argon", Mass: 39.948 * amu, Atoms: 1,
		Chi:  []float64{15.760, 27.630, 40.735, 59.58, 74.84, 91.29, 124.41, 143.46},
		G:    []float64{1, 6, 9, 4, 9, 6, 1, 2, 1},
		Line: 1e-31, tab: &table{}}
	Hydrogen = Gas{Name: "hydrogen", Mass: 1.00794 * amu, Atoms: 2,
		Chi: []float64{13.598}, G: []float64{2, 1}, tab: &table{}}
	Helium = Gas{Name: "helium", Mass: 4.002602 * amu, Atoms: 1,
		Chi: []float64{24.587, 54.418}, G: []float64{1, 2, 1}, Exc: []float64{21.22, 40.81}, F: []float64{.276, .416}, tab: &table{}}
)

// Rho is the cold gas density at p [Pa] and room temperature.
func (g Gas) Rho(p float64) float64 { return p * g.Mass * g.Atoms / (KB * tRoom) }

// saha returns the mean charge Z and the ionization energy per atom [J] at
// T and atom density n (Saha equilibrium, no lowering of the potentials).
func (g Gas) saha(T, n float64) (Z, w float64) {
	c := 2 * math.Pow(2*math.Pi*ME*KB*T/(HP*HP), 1.5)
	th := KB * T / QE
	at := func(ne float64) (z, w float64) {
		// logs keep the cold end finite
		sum, l, chi := 1., 0., 0.
		lmax := 0.
		ls := [10]float64{}
		for k, x := range g.Chi {
			l += math.Log(c*g.G[k+1]/g.G[k]/ne) - x/th
			ls[k+1] = l
			lmax = math.Max(lmax, l)
		}
		sum = math.Exp(-lmax)
		for k, x := range g.Chi {
			chi += x
			f := math.Exp(ls[k+1] - lmax)
			sum += f
			z += float64(k+1) * f
			w += chi * f
		}
		return z / sum, w / sum * QE
	}
	a, b := math.Log(n*1e-30), math.Log(n*float64(len(g.Chi)))
	for i := 0; i < 34; i++ {
		m := (a + b) / 2
		if z, _ := at(math.Exp(m)); z*n > math.Exp(m) {
			a = m
		} else {
			b = m
		}
	}
	return at(math.Exp(b))
}

// table holds Z and ln(energy per kg) on a grid of ln T and ln ρ, filled
// once per gas; between the grid points both are linear in the logs.
type table struct {
	once sync.Once
	z, e [nTr][nTt]float64
}

const (
	nTt, nTr = 500, 140
	rhoLo    = 1e-7
	rhoHi    = 1e4
	tHi      = 1e8
)

var (
	dLT = math.Log(tHi/tFloor) / (nTt - 1)
	dLR = math.Log(rhoHi/rhoLo) / (nTr - 1)
)

func (g Gas) grid() *table {
	g.tab.once.Do(func() {
		for i := range g.tab.z {
			rho := rhoLo * math.Exp(float64(i)*dLR)
			for j := range g.tab.z[i] {
				T := tFloor * math.Exp(float64(j)*dLT)
				z, w := g.saha(T, rho/g.Mass)
				g.tab.z[i][j], g.tab.e[i][j] = z, math.Log((1.5*(1+z)*KB*T+w)/g.Mass)
			}
		}
	})
	return g.tab
}

func cell(x, d float64, n int) (int, float64) {
	x /= d
	k := int(x)
	k = max(0, min(k, n-2))
	return k, math.Max(0, math.Min(1, x-float64(k)))
}

func bil(f *[nTr][nTt]float64, i, j int, u, w float64) float64 {
	return (1-u)*((1-w)*f[i][j]+w*f[i][j+1]) + u*((1-w)*f[i+1][j]+w*f[i+1][j+1])
}

// Saha returns the mean charge at T and mass density rho.
func (g Gas) Saha(T, rho float64) float64 {
	i, u := cell(math.Log(rho/rhoLo), dLR, nTr)
	j, w := cell(math.Log(T/tFloor), dLT, nTt)
	return bil(&g.grid().z, i, j, u, w)
}

// Energy is the internal energy per kg.
func (g Gas) Energy(T, rho float64) float64 {
	i, u := cell(math.Log(rho/rhoLo), dLR, nTr)
	j, w := cell(math.Log(T/tFloor), dLT, nTt)
	return math.Exp(bil(&g.grid().e, i, j, u, w))
}

// Temp inverts Energy.
func (g Gas) Temp(e, rho float64) float64 {
	t := g.grid()
	i, u := cell(math.Log(rho/rhoLo), dLR, nTr)
	at := func(j int) float64 { return (1-u)*t.e[i][j] + u*t.e[i+1][j] }
	l := math.Log(math.Max(e, 1))
	a, b := 0, nTt-1
	if l <= at(0) {
		return tFloor
	}
	for b-a > 1 {
		if m := (a + b) / 2; at(m) < l {
			a = m
		} else {
			b = m
		}
	}
	return tFloor * math.Exp((float64(a)+math.Min(1, (l-at(a))/(at(b)-at(a))))*dLT)
}

// Eta is the resistivity [Ω·m]: Spitzer across the field,
// 1.03e-4·Z·lnΛ·T(eV)^-1.5 (NRL Plasma Formulary), plus electron-atom
// collisions with the ship study's declared argon cross section.
func (g Gas) Eta(T, rho float64) float64 {
	n := rho / g.Mass
	z := g.Saha(T, rho)
	ne := math.Max(z*n, 1)
	te := KB * T / QE
	lD := math.Sqrt(Eps0 * KB * T / (ne * QE * QE))
	lam := 12 * math.Pi * ne * lD * lD * lD / math.Max(z, 1)
	ln := math.Max(2, 0.5*math.Log(1+lam*lam))
	na := n * math.Max(0, 1-z)
	nu := 4. / 3 * math.Sqrt(8*KB*T/(math.Pi*ME)) * na * 1e-20 * (0.3 + 3*te)
	return 1.03e-4*math.Max(z, 1)*ln*math.Pow(te, -1.5) + ME*nu/(ne*QE*QE)
}

// Radiate is the power a shell of volume vol and total surface area gives
// off: bremsstrahlung plus lines while it is transparent, never more than a
// black body of its surface.
func (g Gas) Radiate(T, rho, vol, area float64) float64 {
	n := rho / g.Mass
	z := g.Saha(T, rho)
	thin := (1.69e-38*z*z*math.Sqrt(KB*T/QE) + g.Line*math.Min(1, z) + g.resonance(T, z)) * z * n * n * vol
	if thin <= 0 {
		return 0
	}
	bb := sigSB * math.Pow(T, 4) * area
	return thin * bb / (thin + bb)
}

// resonance is the light of each stage's resonance line, per electron and
// per atom [W·m³], if every excitation by an electron gives one photon:
// 1.6e-5·f·ḡ·exp(−E/T)/(E√T) cm³/s (NRL Plasma Formulary, ḡ = 0.2). A dense
// shell traps part of it, so this is the most the lines can take. With one
// or two electrons at most two neighbouring stages matter, and z gives their
// shares.
func (g Gas) resonance(T, z float64) (s float64) {
	te := KB * T / QE
	for k, e := range g.Exc {
		s += 2.56e-30 * g.F[k] * .2 * math.Exp(-e/te) / math.Sqrt(te) * math.Max(0, 1-math.Abs(z-float64(k)))
	}
	return
}
