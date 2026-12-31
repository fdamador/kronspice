// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
)

// Twelve bifilar pairs on direct current round the 10 m pair on alternating
// current. The upper thirteen coils are one rigid craft, the lower thirteen
// lie on the ground. Coil 0 is the centre, 1 to 12 the ring.

const (
	petals  = 12
	petalR  = 1.6  // outermost turn of a ring coil: 12 fit round the 10 m coil, offsets included [m]
	petalIn = 0.2  // its innermost turn [m]
	ringR   = 7.2  // axis of the craft to the axis of a ring coil [m]
	offset  = 0.30 // ground ring coils set off their partners, for steering [m]
)

func windingOn(w *Winding, a, in, out, pitch float64) *Winding {
	n := int(math.Round((out-in)/pitch)) + 1
	n -= n % 2
	x := &Winding{Name: w.Name, A: a}
	for i := 0; i < n; i++ {
		x.R = append(x.R, out-float64(n-1-i)*pitch)
	}
	x.Ohms, x.Mass = w.Ohms*x.length()/w.length(), w.Mass*x.length()/w.length()
	return x
}

// Cluster is the craft over its ground coils. Sense[k] is the sense of
// winding of pair k; each ground coil's current opposes its partner's.
type Cluster struct {
	Up, Low [petals + 1]*Winding
	C, G    [petals + 1][2]float64 // axes of the craft's and the ground's coils [m]
	Sense   [petals + 1]float64
	Z       float64
	N       int // points round a turn
}

// NewCluster sets every ground ring coil off by d: outward, forward, inward
// and backward in turn, so that small current changes can steer.
func NewCluster(z, d float64, alternate bool) *Cluster {
	c := &Cluster{Z: z, N: 48}
	c.Up[0], c.Low[0] = awgWinding(), tubeWinding(0.080, 0.010, 0.12)
	c.Sense[0] = 1
	up, low := windingOn(c.Up[0], WireRadius, petalIn, petalR, pitch), windingOn(c.Low[0], 0.040, petalIn, petalR, 0.12)
	for k := 1; k <= petals; k++ {
		c.Up[k], c.Low[k], c.Sense[k] = up, low, 1
		if alternate && k%2 == 0 {
			c.Sense[k] = -1
		}
		p := 2 * math.Pi * float64(k-1) / petals
		c.C[k] = [2]float64{ringR * math.Cos(p), ringR * math.Sin(p)}
		q := p + float64(k-1)*math.Pi/2
		c.G[k] = [2]float64{c.C[k][0] + d*math.Cos(q), c.C[k][1] + d*math.Sin(q)}
	}
	return c
}

// Pose is a small move of the craft: shift, tilt about y, turn about z,
// roll about x.
type Pose struct{ X, Y, Z, Tilt, Yaw, Roll float64 }

// turn gives the rotation of a point or a direction of the craft.
func (p Pose) turn() func(x, y, z float64) (float64, float64, float64) {
	ct, st, cy, sy := math.Cos(p.Tilt), math.Sin(p.Tilt), math.Cos(p.Yaw), math.Sin(p.Yaw)
	cr, sr := math.Cos(p.Roll), math.Sin(p.Roll)
	return func(x, y, z float64) (float64, float64, float64) {
		x, y = x*cy-y*sy, x*sy+y*cy
		x, z = x*ct+z*st, -x*st+z*ct
		return x, y*cr - z*sr, y*sr + z*cr
	}
}

// Wrench is F_x, F_y, F_z, T_x, T_y, T_z about the craft's centre.
type Wrench [6]float64

func (w *Wrench) add(v Wrench, s float64) {
	for i := range w {
		w[i] += s * v[i]
	}
}

// Forces[u][g] is the wrench of ground coil g on craft coil u for 1 A in each.
type Forces [petals + 1][petals + 1]Wrench

func (c *Cluster) Forces(p Pose) *Forces {
	var f Forces
	turn := p.turn()
	parallel(petals+1, func(u int) {
		for _, a := range c.Up[u].R {
			dl := 2 * math.Pi * a / float64(c.N)
			for k := 0; k < c.N; k++ {
				q := 2 * math.Pi * (float64(k) + 0.5) / float64(c.N)
				co, si := math.Cos(q), math.Sin(q)
				ax, ay, az := turn(c.C[u][0]+a*co, c.C[u][1]+a*si, 0)
				tx, ty, tz := turn(-si*dl, co*dl, 0)
				for g := range c.Low {
					x, y, z := ax+p.X-c.G[g][0], ay+p.Y-c.G[g][1], az+p.Z+c.Z
					r := math.Max(math.Hypot(x, y), 1e-9)
					var br, bz float64
					for _, b := range c.Low[g].R {
						_, h, v, _, _, _ := ring(b, r, z)
						br, bz = br+h, bz+v
					}
					s := -c.Sense[u] * c.Sense[g]
					bx, by := s*br*x/r, s*br*y/r
					bz *= s
					fx, fy, fz := ty*bz-tz*by, tz*bx-tx*bz, tx*by-ty*bx
					f[u][g].add(Wrench{fx, fy, fz, ay*fz - az*fy, az*fx - ax*fz, ax*fy - ay*fx}, 1)
				}
			}
		}
	})
	return &f
}

// Feed is the currents: rms in the centre pair, steady in the ring.
type Feed struct{ CUp, CLow, RUp, RLow float64 }

// mean is the time-averaged wrench on the craft; trim changes the ground
// ring currents by a fraction each. AC × DC averages to nothing.
func (f *Forces) mean(i Feed, trim []float64) (w Wrench) {
	w.add(f[0][0], i.CUp*i.CLow)
	for u := 1; u <= petals; u++ {
		for g := 1; g <= petals; g++ {
			s := i.RUp * i.RLow
			if trim != nil {
				s *= 1 + trim[g-1]
			}
			w.add(f[u][g], s)
		}
	}
	return
}

// linkage is the flux of 1 A in winding a through winding b, d apart
// sideways and z in height [H].
func linkage(a, b *Winding, d, z float64) (m float64) {
	const n = 96
	for _, r := range b.R {
		for k := 0; k < n; k++ {
			q := 2 * math.Pi * (float64(k) + 0.5) / n
			x, y := d+r*math.Cos(q), r*math.Sin(q)
			h := math.Max(math.Hypot(x, y), 1e-9)
			var A float64
			for _, s := range a.R {
				v, _, _, _, _, _ := ring(s, h, z)
				A += v
			}
			// A is along (−y, x)/h, dl along (−sin, cos)
			m += A * (y*math.Sin(q) + x*math.Cos(q)) / h * 2 * math.Pi * r / n
		}
	}
	return
}

// solve is Gaussian elimination with row exchange.
func solve(a [][]float64, b []float64) []float64 {
	n := len(b)
	for c := 0; c < n; c++ {
		p := c
		for r := c; r < n; r++ {
			if math.Abs(a[r][c]) > math.Abs(a[p][c]) {
				p = r
			}
		}
		a[c], a[p], b[c], b[p] = a[p], a[c], b[p], b[c]
		for r := c + 1; r < n; r++ {
			m := a[r][c] / a[c][c]
			for k := c; k < n; k++ {
				a[r][k] -= m * a[c][k]
			}
			b[r] -= m * b[c]
		}
	}
	for c := n - 1; c >= 0; c-- {
		for k := c + 1; k < n; k++ {
			b[c] -= a[c][k] * b[k]
		}
		b[c] /= a[c][c]
	}
	return b
}

// steer is the smallest set of ground-current trims that gives wrench w.
func (f *Forces) steer(i Feed, w Wrench) []float64 {
	var B [petals]Wrench
	for g := range B {
		for u := 1; u <= petals; u++ {
			B[g].add(f[u][g+1], i.RUp*i.RLow)
		}
	}
	a, b := make([][]float64, 6), make([]float64, 6)
	for r := range a {
		a[r], b[r] = make([]float64, 6), w[r]
		for c := range a[r] {
			for g := range B {
				a[r][c] += B[g][r] * B[g][c]
			}
		}
	}
	y := solve(a, b)
	t := make([]float64, petals)
	for g := range t {
		for r := range y {
			t[g] += B[g][r] * y[r]
		}
	}
	return t
}

func largest(x []float64) (m float64) {
	for _, v := range x {
		m = math.Max(m, math.Abs(v))
	}
	return
}

func clusterPart(data string) error {
	c := NewCluster(0.3, offset, true)
	f := c.Forces(Pose{})
	up, low := c.Up[1], c.Low[1]
	mc, mr := c.Up[0].Mass*(1+frame), petals*up.Mass*(1+frame)
	W := (mc + mr) * Gravity
	fmt.Printf("TWELVE DC PAIRS ROUND THE AC PAIR: %.1f m across, coils 0.3 m apart\n", 2*(ringR+petalR))
	fmt.Printf("  ring coil: %.1f m across, %d turns of 10 AWG, %.0f m, %.1f kg, %.2f Ω; under it %d turns of %s, %.2f mΩ\n",
		2*petalR, len(up.R), up.length(), up.Mass, up.Ohms, len(low.R), low.Name, 1e3*low.Ohms)
	fmt.Printf("  craft with frame: centre %.0f kg + ring %.0f kg = %.0f N\n", mc, mr, W)
	cc := f[0][0][2]
	full := Feed{amps, mc * Gravity / (cc * amps), amps, 1}
	per := f.mean(Feed{0, 0, amps, 1}, nil)[2] // N per ground ampere
	rc := c.centreOhms()                       // crowded at 50 Hz
	heat := func(i Feed) (a, b, c1, d float64) {
		return c.Up[0].Ohms * sq(i.CUp), rc * sq(i.CLow), petals * up.Ohms * sq(i.RUp), petals * low.Ohms * sq(i.RLow)
	}
	type load struct {
		name   string
		centre bool
		lift   float64
	}
	fmt.Println("  what the ring carries                       ground ring current   push per ring coil   ring lifts   centre lifts   heat: craft / ground")
	var feeds []Feed
	for _, l := range []load{{"itself; the centre carries itself", true, mr * Gravity}, {"itself and 100 kg of load", true, (mr + 100) * Gravity},
		{"itself and the centre, whose AC is off", false, W}} {
		i := full
		if !l.centre {
			i.CUp, i.CLow = 0, 0
		}
		i.RLow = l.lift / per
		feeds = append(feeds, i)
		a, b, d, e := heat(i)
		fmt.Printf("  %-42s %6.0f A              %5.0f N             %6.0f N     %6.0f N       %5.1f / %5.1f kW\n", l.name, i.RLow, l.lift/petals, l.lift, cc*i.CUp*i.CLow, (a+d)/1e3, (b+e)/1e3)
	}
	fmt.Printf("  the ground heat counts the centre tube's crowding at %.0f Hz, %.2f times its DC resistance\n", mains, rc/c.Low[0].Ohms)
	i := feeds[0]

	// Alternating against direct.
	own := 0.0
	for g := 1; g <= petals; g++ {
		own += f[1][g][2] * i.RUp * i.RLow
	}
	shake, net := math.Sqrt2*math.Abs(f[1][0][2])*i.RUp*i.CLow, 0.0
	for k := 1; k <= petals; k++ {
		net += math.Sqrt2 * (f[k][0][2]*i.RUp*i.CLow + f[0][k][2]*i.CUp*i.RLow)
	}
	fmt.Printf("  the centre's AC shakes each ring coil by ±%.0f N at %.0f Hz beside its steady %.0f N, neighbours in opposite directions: %.2g N on the whole craft\n", shake, mains, own, math.Abs(net))
	om := 2 * math.Pi * mains
	emf := om * math.Sqrt2 * (linkage(c.Up[0], up, ringR, 0)*i.CUp - linkage(c.Low[0], up, ringR, c.Z)*i.CLow)
	emfG, sumG, altG := 0.0, 0.0, 0.0
	for k := 1; k <= petals; k++ {
		at := math.Hypot(c.G[k][0], c.G[k][1])
		v := om * math.Sqrt2 * (linkage(c.Up[0], low, at, c.Z)*i.CUp - linkage(c.Low[0], low, at, 0)*i.CLow)
		emfG, sumG, altG = math.Max(emfG, math.Abs(v)), sumG+v, altG+c.Sense[k]*v
	}
	fmt.Printf("  induced in each ring coil: %.0f V peak on the craft, %.0f V on the ground; twelve in series wound one way %.0f and %.0f V, wound alternately 0 and %.1f V\n",
		math.Abs(emf), emfG, petals*math.Abs(emf), math.Abs(sumG), math.Abs(altG))
	same := NewCluster(0.3, 0, false).Forces(Pose{})
	alt := NewCluster(0.3, 0, true).Forces(Pose{})
	fmt.Printf("  neighbours wound alternately lift %+.1f %% against the same coils alone, wound the same way %+.1f %%\n",
		100*(alt.mean(Feed{RUp: 1, RLow: 1}, nil)[2]/(petals*alt[1][1][2])-1), 100*(same.mean(Feed{RUp: 1, RLow: 1}, nil)[2]/(petals*same[1][1][2])-1))
	fmt.Printf("  setting the ground coils %.0f mm off their partners costs %.1f %% of the ring's lift\n", 1e3*offset, 100*(1-f.mean(Feed{RUp: 1, RLow: 1}, nil)[2]/alt.mean(Feed{RUp: 1, RLow: 1}, nil)[2]))

	// E×H between the centre and the ring.
	pr := &Pair{Up: c.Up[0], Low: c.Low[0], Z: c.Z}
	d := &Drive{UpAC: complex(math.Sqrt2*i.CUp, 0), LowAC: complex(math.Sqrt2*i.CLow, 0)}
	x := pr.radialFlow(d, 5.3, 360)
	m := 0.0
	for _, v := range x {
		m += v / 360
	}
	fmt.Printf("  E×H from the centre to the ring (through r = 5.3 m): peak %.0f kW at %.0f Hz, mean %+.3f kW; the ring's steady field adds nothing to the total, out through one coil and in through the next\n", largest(x)/1e3, 2*mains, m/1e3)

	// How it holds.
	diff := func(p Pose, h float64) (w Wrench) {
		w.add(c.Forces(p).mean(i, nil), 1/h)
		w.add(f.mean(i, nil), -1/h)
		return
	}
	kz, kx := -diff(Pose{Z: 1e-3}, 1e-3)[2], -diff(Pose{X: 1e-3}, 1e-3)[0]
	kt, ky := -diff(Pose{Tilt: 1e-3}, 1e-3)[4], -diff(Pose{Yaw: 1e-3}, 1e-3)[5]
	r2 := func(w *Winding) (s float64) {
		for _, r := range w.R {
			s += 2 * math.Pi * r * r * r / w.length()
		}
		return
	}
	jz := mc*r2(c.Up[0]) + mr*(ringR*ringR+r2(up))
	say := func(k, m float64) string {
		if k > 0 {
			return fmt.Sprintf("returns, %.2f Hz", math.Sqrt(k/m)/(2*math.Pi))
		}
		return fmt.Sprintf("runs away, e-fold in %.2f s", math.Sqrt(-m/k))
	}
	fmt.Printf("  height: %s; tilt: %s; sideways: %s; turning about the axis: %s\n", say(kz, mc+mr), say(kt, jz/2), say(kx, mc+mr), say(ky, jz))
	// Trims that push back twice as hard as the craft runs away.
	side := f.steer(i, Wrench{0: 2 * kx * 0.02})
	yaw := f.steer(i, Wrench{5: 2 * ky * 0.03 / ringR})
	fmt.Printf("  steering by the twelve ground currents alone, twice the runaway push: %.1f %% of the current for 20 mm sideways, %.1f %% for 30 mm of turn at the ring\n\n", 100*largest(side), 100*largest(yaw))

	if data == "" {
		return nil
	}
	var rows [][]float64
	for k := 0; k < 360; k += 5 {
		s := math.Cos(2 * math.Pi * float64(k) / 360)
		center := 2 * cc * i.CUp * i.CLow * s * s
		row := []float64{float64(k), center}
		for u := 1; u <= petals; u++ {
			v := math.Sqrt2 * s * f[u][0][2] * i.RUp * i.CLow
			for g := 1; g <= petals; g++ {
				v += f[u][g][2] * i.RUp * i.RLow
			}
			row = append(row, v)
			row[1] += math.Sqrt2 * s * f[0][u][2] * i.CUp * i.RLow
		}
		rows = append(rows, row)
	}
	head := "deg,f0"
	for u := 1; u <= petals; u++ {
		head += fmt.Sprintf(",f%d", u)
	}
	if err := writeCSV(data, "cluster_force", head, rows); err != nil {
		return err
	}
	// S_r = E_φ·H_z halfway between the coils: E = e·sin ωt, H = a·cos ωt + b.
	rows = nil
	for r := 0.5; r < 9.01; r += 0.5 {
		for k := 0; k < 48; k++ {
			q := 2 * math.Pi * float64(k) / 48
			x, y := r*math.Cos(q), r*math.Sin(q)
			var e, a, b float64
			for j := range c.Up {
				for l, w := range []*Winding{c.Up[j], c.Low[j]} {
					o, s, amp := c.C[j], c.Sense[j], i.RUp
					if l == 1 {
						o, s, amp = c.G[j], -s, i.RLow
					}
					if j == 0 {
						amp = math.Sqrt2 * []float64{i.CUp, i.CLow}[l]
					}
					h := math.Max(math.Hypot(x-o[0], y-o[1]), 1e-6)
					for _, t := range w.R {
						A, _, B, _, _, _ := ring(t, h, c.Z/2)
						if j == 0 {
							e += om * s * amp * A
							a += s * amp * B / (4e-7 * math.Pi)
						} else {
							b += s * amp * B / (4e-7 * math.Pi)
						}
					}
				}
			}
			rows = append(rows, []float64{r, q, e, a, b})
		}
	}
	return writeCSV(data, "cluster_flow", "r,q,e,a,b", rows)
}
