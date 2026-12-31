// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"

	"github.com/fdamador/kronspice/em"
)

// Lift without a plate: a second bifilar coil on the ground, its current
// opposed to the floating one's. Nothing has to be induced, so direct
// current will do. There is no metal and no ground plane in this part.

// Winding is one coil as a set of rings in series.
type Winding struct {
	Name string
	R    []float64 // ring radii [m]
	A    float64   // conductor radius [m]
	Ohms float64   // at DC, 50 °C [Ω]
	Mass float64   // with cooling water, without frame [kg]
}

func (w *Winding) length() (s float64) {
	for _, r := range w.R {
		s += 2 * math.Pi * r
	}
	return
}

func winding(name string, a, pitch float64) *Winding {
	n := int(math.Round((OuterR-InnerR)/pitch)) + 1
	n -= n % 2
	w := &Winding{Name: name, A: a}
	for i := 0; i < n; i++ {
		w.R = append(w.R, OuterR-float64(n-1-i)*pitch)
	}
	return w
}

// tubeWinding is water-cooled aluminium tube.
func tubeWinding(od, wall, pitch float64) *Winding {
	w := winding(fmt.Sprintf("tube %.0f × %.0f mm", 1e3*od, 1e3*wall), od/2, pitch)
	t := &Tube{OD: od, Wall: wall, Rho: AlResistivity * (1 + AlTemp*(warm-20))}
	w.Ohms = t.Ohms(0) * w.length()
	w.Mass = w.length() * (t.Area()*AlDensity + math.Pi*sq(od/2-wall)*1000)
	return w
}

// awgWinding is the 10 AWG coil of steps 1 to 3.
func awgWinding() *Winding {
	w := winding("10 AWG copper", WireRadius, pitch)
	w.Ohms = OhmsPerMetre(0) * (1 + 0.0039*(warm-20)) * w.length()
	w.Mass = w.length() * math.Pi * WireRadius * WireRadius * CopperDensity
	return w
}

// mutual inductance of two coaxial windings z apart [H]; z = 0 with the
// same winding gives its own inductance.
func mutual(a, b *Winding, z float64) (m float64) {
	for i, r := range a.R {
		for j, s := range b.R {
			d := z
			if a == b && i == j && z == 0 {
				d = a.A
			}
			m += em.MutualCircles(r, s, d)
		}
	}
	return
}

// Push is the repulsion for 1 A against 1 A at distance z [N/A²], and its
// stiffness −dF/dz [N/m/A²].
func Push(a, b *Winding, z float64) (f, k float64) {
	const e = 1e-3
	m0, m1, m2 := mutual(a, b, z*(1-e)), mutual(a, b, z), mutual(a, b, z*(1+e))
	return (m0 - m2) / (2 * e * z), (m0 - 2*m1 + m2) / sq(e*z)
}

// Shift is the force and the torque about its centre on the upper winding
// for 1 A against 1 A, moved x sideways and tilted th about the y axis: the
// Lorentz force of the lower winding's exact ring field, summed round every
// turn.
func Shift(up, low *Winding, z, x, th float64) (fx, fz, ty float64) {
	const n = 48
	ct, st := math.Cos(th), math.Sin(th)
	for _, a := range up.R {
		for k := 0; k < n; k++ {
			p := 2 * math.Pi * (float64(k) + 0.5) / n
			c, s := math.Cos(p), math.Sin(p)
			dl := 2 * math.Pi * a / n
			// arm from the centre, and tangent, of the tilted ring
			ax, ay, az := a*c*ct, a*s, -a*c*st
			tx, ty0, tz := -s*ct*dl, c*dl, s*st*dl
			px, py, pz := ax+x, ay, az+z
			r := math.Hypot(px, py)
			var br, bz float64
			for _, b := range low.R {
				_, u, v, _, _, _ := ring(b, r, pz)
				br -= u // opposed current
				bz -= v
			}
			bx, by := br*px/r, br*py/r
			Fx, Fz := ty0*bz-tz*by, tx*by-ty0*bx
			fx += Fx
			fz += Fz
			ty += az*Fx - ax*Fz
		}
	}
	return
}

// Pair is a floating winding over a ground winding.
type Pair struct {
	Up, Low        *Winding
	Z              float64 // between the coil planes [m]
	Weight         float64 // floating, with frame [N]
	I1, I2         float64 // [A]
	P1, P2         float64 // heat [W]
	Bounce         float64 // [Hz]
	Slide          float64 // time in which a sideways error grows e-fold [s]
	Tip            float64 // tilt: frequency at which it rocks back level; negative: 1/s of growth
	F1             float64 // N/A²
	SlideK, StiffK float64 // [N/m]
}

// NewPair floats up at height z. i1 is the floating coil's current; 0
// chooses the split of currents with the least heat.
func NewPair(up, low *Winding, z, i1 float64) *Pair {
	p := &Pair{Up: up, Low: low, Z: z, Weight: up.Mass * (1 + frame) * Gravity}
	f, k := Push(up, low, z)
	p.F1 = f
	prod := p.Weight / f // I1·I2
	if i1 == 0 {
		i1 = math.Sqrt(prod * math.Sqrt(low.Ohms/up.Ohms))
	}
	p.I1, p.I2 = i1, prod/i1
	p.P1, p.P2 = up.Ohms*sq(p.I1), low.Ohms*sq(p.I2)
	m := p.Weight / Gravity
	p.StiffK = k * prod
	p.Bounce = math.Sqrt(p.StiffK/m) / (2 * math.Pi)
	fx, _, _ := Shift(up, low, z, 0.01, 0)
	p.SlideK = -fx / 0.01 * prod
	p.Slide = math.Sqrt(m / math.Abs(p.SlideK))
	_, _, ty := Shift(up, low, z, 0, 0.005)
	r2 := 0.0 // ⟨r²⟩ of the mass along the wire
	for _, r := range up.R {
		r2 += 2 * math.Pi * r * r * r / up.length()
	}
	if g := ty / 0.005 * prod; g > 0 {
		p.Tip = -math.Sqrt(g / (m * r2 / 2))
	} else {
		p.Tip = math.Sqrt(-g/(m*r2/2)) / (2 * math.Pi)
	}
	return p
}

func pairPart(data string) error {
	fmt.Println("LIFT WITHOUT A PLATE: a second bifilar coil on the ground, currents opposed, direct current")
	wire, tube, big := awgWinding(), tubeWinding(0.040, 0.008, 0.08), tubeWinding(0.080, 0.010, 0.12)
	fmt.Println("  floating coil          on the ground         apart    currents: up / ground     heat: up / ground     voltage up / ground   bounce    rocks level at   sideways error grows e-fold in")
	type job struct {
		up, low *Winding
		z, i    float64
	}
	jobs := []job{{tube, tube, 0.5, 0}, {tube, big, 0.5, 0}, {tube, big, 0.25, 0}, {tube, big, 1, 0},
		{wire, big, 0.1, amps}, {wire, big, 0.3, amps}, {wire, big, 0.5, amps}, {wire, big, 1, amps}, {wire, big, 2, amps}}
	ps := make([]*Pair, len(jobs))
	parallel(len(jobs), func(i int) { ps[i] = NewPair(jobs[i].up, jobs[i].low, jobs[i].z, jobs[i].i) })
	var rows [][]float64
	for _, p := range ps {
		fmt.Printf("  %-16s %4.0f kg  %-20s %4.2f m   %6.0f / %5.0f A      %6.1f / %6.1f kW      %5.0f / %4.0f V     %4.2f Hz     %5.2f Hz          %4.2f s\n",
			p.Up.Name, p.Weight/Gravity, p.Low.Name, p.Z, p.I1, p.I2, p.P1/1e3, p.P2/1e3, p.I1*p.Up.Ohms, p.I2*p.Low.Ohms, p.Bounce, p.Tip, p.Slide)
		rows = append(rows, []float64{p.Up.Mass, p.Weight, p.Z, p.I1, p.I2, p.P1, p.P2, p.Bounce, p.Tip, p.Slide})
	}
	if err := writeCSV(data, "pair_table", "mass,weight,z,i1,i2,p1,p2,bounce,tip,slide", rows); err != nil {
		return err
	}
	a := ps[0]
	fmt.Printf("  a plate acts as a mirror: a coil h above it feels an equal, opposed coil 2h away. So %.0f A floats the tube coil 0.5 m above its twin, as %.0f A rms did 0.25 m above the plate, and the plate's own heat and the AC crowding are gone\n",
		a.I1, 2436.0)
	fmt.Printf("  sideways the coil is pushed off by −%.2f of the vertical stiffness (Earnshaw: exactly −1/2), so direct current alone cannot hold it\n", a.SlideK/-a.StiffK)

	// The ground coil shorted, fed only by the floating one.
	const f = 50.0
	w := 2 * math.Pi * f
	z := 0.3
	M, L2 := mutual(tube, big, z), mutual(big, big, 0)
	per, _ := Push(tube, big, z)
	F := M * per * w * w * L2 / (sq(big.Ohms) + sq(w*L2)) // mean lift per A² rms
	fmt.Printf("  with the ground coil merely shorted and 50 Hz in the tube coil, 0.3 m up: %.0f A rms, against %.0f A opposed if both are fed\n\n",
		math.Sqrt(a.Weight/F), NewPair(tube, big, z, 0).I1)
	return ps[5].takeoff(data)
}

// takeoff holds the ground coil at its current and raises the floating
// one's over 4 s, holds it, and lowers it.
func (p *Pair) takeoff(data string) error {
	const stop, dt, rest, n = 14.0, 1e-3, 0.1, 60
	fs := make([]float64, n)
	at := func(i int) float64 { return rest * math.Pow(8, float64(i)/(n-1)) }
	parallel(n, func(i int) { fs[i], _ = Push(p.Up, p.Low, at(i)) })
	per := func(z float64) float64 {
		i := max(0, min(n-2, int(math.Log(z/rest)/math.Log(8)*(n-1))))
		return fs[i] + (fs[i+1]-fs[i])*(z-at(i))/(at(i+1)-at(i))
	}
	m := p.Weight / Gravity
	damp := 2 * 0.3 * math.Sqrt(p.StiffK*m)
	z, v, up := rest, 0.0, math.NaN()
	var rows [][]float64
	for s := 0; s <= int(stop/dt); s++ {
		t := float64(s) * dt
		i := p.I1 * math.Min(1, math.Min(t/4, math.Max(0, (stop-1-t)/4)))
		f := per(z) * i * p.I2
		if s%50 == 0 {
			rows = append(rows, []float64{t, i, z, f})
		}
		v += (f - p.Weight - damp*v) / m * dt
		z += v * dt
		if z < rest {
			z, v = rest, 0
		} else if math.IsNaN(up) && z > rest+1e-3 {
			up = i
		}
	}
	fmt.Printf("  TAKE-OFF of the 10 AWG coil from 0.1 m stops, ground coil at %.0f A: it leaves them at %.0f A and floats at %.2f m at %.0f A (guided sideways)\n\n", p.I2, up, p.Z, p.I1)
	return writeCSV(data, "pair_takeoff", "t,i,z,f", rows)
}
