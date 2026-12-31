// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"bufio"
	"encoding/binary"
	"math"
	"os"

	"github.com/fdamador/kronspice/em"
)

// Map is the instantaneous field on a grid in the (r, z) half plane,
// z measured from the coil: E×H and the energy density.
type Map struct {
	R, Z           []float64
	Sr, Sz, UB, UE [][]float64 // [z][r]; W/m² and J/m³
}

// Fields evaluates E×H at radii k·dr·sub (k = 1…nr) and heights z. H_φ
// comes from the Ampère–Maxwell law on discs, whose electric flux is
// summed in steps of dr.
func (c *Coil) Fields(J, dJ, Q, dQ, I []float64, dr float64, sub, nr int, z []float64) *Map {
	m := &Map{Z: z}
	for k := 1; k <= nr; k++ {
		m.R = append(m.R, float64(k*sub)*dr)
	}
	mk := func() [][]float64 {
		x := make([][]float64, len(z))
		for i := range x {
			x[i] = make([]float64, nr)
		}
		return x
	}
	m.Sr, m.Sz, m.UB, m.UE = mk(), mk(), mk(), mk()
	parallel(len(z), func(iz int) {
		flux := 0.0 // d/dt of the electric flux up through the disc
		for k := 1; k <= nr*sub; k++ {
			mid := (float64(k) - 0.5) * dr
			for i, a := range c.R {
				flux += em.Eps0 * dQ[i] * ringG(a, mid, z[iz], c.H)[5] * 2 * math.Pi * mid * dr
			}
			if k%sub != 0 {
				continue
			}
			r := float64(k) * dr
			var Ep, Br, Bz, Er, Ez float64
			for i, a := range c.R {
				v := ringG(a, r, z[iz], c.H)
				Ep -= dJ[i] * v[0]
				Br += J[i] * v[1]
				Bz += J[i] * v[2]
				Er += Q[i] * v[4]
				Ez += Q[i] * v[5]
			}
			up := flux
			if z[iz] < 0 {
				if r > c.Lead {
					up += I[0]
				}
				if c.Load > 0 && r > c.Far {
					up -= I[c.N()]
				}
			}
			Hp := up / (2 * math.Pi * r)
			j := k/sub - 1
			m.Sr[iz][j] = Ep*Bz/em.Mu0 - Ez*Hp
			m.Sz[iz][j] = Er*Hp - Ep*Br/em.Mu0
			m.UB[iz][j] = (Br*Br + Bz*Bz) / (2 * em.Mu0)
			m.UE[iz][j] = em.Eps0 * (Er*Er + Ez*Ez) / 2
		}
	})
	return m
}

// real values of an AC solution at phase θ.
func (p *Phasors) at(th float64) (J, dJ, Q, dQ, I []float64) {
	w := 2 * math.Pi * p.F
	f := func(z []complex128) (x, dx []float64) {
		x, dx = make([]float64, len(z)), make([]float64, len(z))
		for i, v := range z {
			x[i] = real(v)*math.Cos(th) - imag(v)*math.Sin(th)
			dx[i] = -w * (real(v)*math.Sin(th) + imag(v)*math.Cos(th))
		}
		return
	}
	J, dJ = f(p.J)
	Q, dQ = f(p.Q)
	I, _ = f(p.I)
	return
}

// writeMaps stores maps as little-endian float32: counts (frames, nz, nr),
// r, z, then S_r, S_z, u_B, u_E per frame.
func writeMaps(path string, ms []*Map) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	defer f.Close()
	w := bufio.NewWriter(f)
	put := func(x []float64) {
		for _, v := range x {
			_ = binary.Write(w, binary.LittleEndian, float32(v))
		}
	}
	for _, n := range []int{len(ms), len(ms[0].Z), len(ms[0].R)} {
		_ = binary.Write(w, binary.LittleEndian, int32(n))
	}
	put(ms[0].R)
	put(ms[0].Z)
	for _, m := range ms {
		for _, a := range [][][]float64{m.Sr, m.Sz, m.UB, m.UE} {
			for _, row := range a {
				put(row)
			}
		}
	}
	return w.Flush()
}
