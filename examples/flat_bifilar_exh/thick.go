// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"math/cmplx"

	"github.com/fdamador/kronspice/em"
)

// The craft of cluster.go with water-cooled tube in its twelve ring coils,
// and the heat that alternating current adds in thick tube.

// tubeAC is what a lone tube does at f: its resistance [Ω/m], and the eddy
// loss in a uniform field across it [W/m for 1 T of amplitude]. By symmetry
// the two losses add. ρJ + jωA = E in every filament, E uniform.
func tubeAC(od, wall, rho, f float64) (ohms, eddy float64) {
	w := 2 * math.Pi * f
	delta := math.Sqrt(rho / (math.Pi * f * em.Mu0))
	cs := tubeCells(od/2, wall, min(8, max(4, int(math.Ceil(2.5*wall/delta))+1)), 40)
	run := func(rhs func(cell) complex128) []complex128 {
		z := make([][]complex128, len(cs))
		for i, a := range cs {
			z[i] = make([]complex128, len(cs)+1)
			for j, b := range cs {
				d := math.Hypot(a.x-b.x, a.y-b.y)
				if i == j {
					d = b.gmr
				}
				z[i][j] = complex(0, -w*em.Mu0/(2*math.Pi)*math.Log(d))
			}
			z[i][i] += complex(rho/a.area, 0)
			z[i][len(cs)] = rhs(a)
		}
		return solveC(z)
	}
	sum := complex(0, 0)
	for _, v := range run(func(cell) complex128 { return 1 }) {
		sum += v
	}
	for k, v := range run(func(c cell) complex128 { return complex(0, w*c.x) }) {
		eddy += sq(cmplx.Abs(v)) * rho / cs[k].area / 2
	}
	return real(1 / sum), eddy
}

// crowded is the resistance of a winding of tube at f, every turn's section
// cut into nr × nt rings and all of them solved together: R·i + jωΣM·i +
// jωΦ = V in each ring, Φ from the source winding dz above it (src A for
// 1 A here, in the opposite sense) and the same current in every turn.
func crowded(w *Winding, wall, rho, f float64, over *Winding, dz, src float64, nr, nt int) float64 {
	om := 2 * math.Pi * f
	cs := tubeCells(w.A, wall, nr, nt)
	n, m := len(cs)*len(w.R), len(w.R)
	at := func(i int) (r, z float64, c cell) {
		c = cs[i%len(cs)]
		return w.R[i/len(cs)] + c.x, c.y, c
	}
	z := make([][]complex128, n+m)
	parallel(n+m, func(i int) {
		row := make([]complex128, n+m+1)
		z[i] = row
		if i >= n { // the turn carries 1 A
			for k := range cs {
				row[(i-n)*len(cs)+k] = 1
			}
			row[n+m] = 1
			return
		}
		a, za, c := at(i)
		for j := 0; j < n; j++ {
			b, zb, _ := at(j)
			d := math.Abs(za - zb)
			if i == j {
				d = c.gmr
			}
			row[j] = complex(0, om*em.MutualCircles(a, b, d))
		}
		row[i] += complex(rho*2*math.Pi*a/c.area, 0)
		row[n+i/len(cs)] = -1
		phi := 0.0
		for _, b := range over.R {
			phi += em.MutualCircles(a, b, dz-za)
		}
		row[n+m] = complex(0, om*src*phi)
	})
	x, loss := solveC(z), 0.0
	for i := 0; i < n; i++ {
		a, _, c := at(i)
		loss += sq(cmplx.Abs(x[i])) * rho * 2 * math.Pi * a / c.area
	}
	return loss
}

// centreOhms is the resistance of the centre's ground coil at 50 Hz under
// the floating centre coil at 55 A.
func (c *Cluster) centreOhms() float64 {
	p := NewPair(c.Up[0], c.Low[0], c.Z, amps)
	return crowded(c.Low[0], ground.Wall, AlResistivity*(1+AlTemp*(warm-20)), mains, c.Up[0], c.Z, p.I1/p.I2, 2, 14)
}

// Tubing is the section of a tube winding.
type Tubing struct{ OD, Wall, Pitch float64 }

func (t Tubing) ring() *Winding {
	return windingOn(tubeWinding(t.OD, t.Wall, t.Pitch), t.OD/2, petalIn, petalR, t.Pitch)
}

var ground = Tubing{0.080, 0.010, 0.12}

// top gives the craft new ring coils.
func (c *Cluster) top(w *Winding) {
	for k := 1; k <= petals; k++ {
		c.Up[k] = w
	}
}

// acHeat is what the centre's current adds to the ring's heat: in its
// ground coils and in its upper coils of tube t (zero OD: thin wire,
// nothing to add).
func (c *Cluster) acHeat(i Feed, t Tubing) (below, above float64) {
	rho := AlResistivity * (1 + AlTemp*(warm-20))
	r2 := math.Sqrt2
	field := func(x, y, z float64) (br, bz float64) { // T of amplitude
		r := math.Max(math.Hypot(x, y), 1e-9)
		for _, a := range c.Up[0].R {
			_, u, v, _, _, _ := ring(a, r, z-c.Z)
			br, bz = br+r2*i.CUp*u, bz+r2*i.CUp*v
		}
		for _, a := range c.Low[0].R {
			_, u, v, _, _, _ := ring(a, r, z)
			br, bz = br-r2*i.CLow*u, bz-r2*i.CLow*v
		}
		return
	}
	_, eddy := tubeAC(ground.OD, ground.Wall, rho, mains)
	sum := func(w *Winding, axis [2]float64, z, eddy float64) (s float64) {
		const n = 48
		for _, a := range w.R {
			for k := 0; k < n; k++ {
				q := 2 * math.Pi * (float64(k) + 0.5) / n
				u, v := field(axis[0]+a*math.Cos(q), axis[1]+a*math.Sin(q), z)
				s += eddy * (u*u + v*v) * 2 * math.Pi * a / n
			}
		}
		return
	}
	for k := 1; k <= petals; k++ {
		below += sum(c.Low[k], c.G[k], 0, eddy)
	}
	if t.OD > 0 {
		_, e := tubeAC(t.OD, t.Wall, rho, mains)
		above = petals * sum(c.Up[1], c.C[1], c.Z, e)
	}
	return
}

func thickPart(data string) error {
	list := []Tubing{{}, {0.012, 0.002, 0.05}, {0.016, 0.002, 0.05}, {0.020, 0.003, 0.05}, {0.030, 0.003, 0.06}, {0.030, 0.005, 0.06}, {0.040, 0.008, 0.08}}
	loads := []float64{0, 100, 250, 500, 1000}
	fmt.Println("THE SAME CRAFT WITH TUBE IN THE RING: water-cooled aluminium at 50 °C, 0.3 m up, the centre pair as before")
	fmt.Println("  heat in all coils [kW], currents split for the least heat (10 AWG held at 55 A); the centre's 50 Hz pair included")
	fmt.Print("  ring coil                 turns   ring with frame ")
	for _, p := range loads {
		fmt.Printf("  load %4.0f kg", p)
	}
	fmt.Println()
	cs, fs := make([]*Cluster, len(list)), make([]*Forces, len(list))
	mc, rc := 0.0, NewCluster(0.3, offset, true).centreOhms()
	type state struct {
		i     Feed
		heat  float64
		craft float64
	}
	// plan feeds craft k to carry load p besides itself; the centre pair is
	// on and carries itself, or off and is carried.
	plan := func(k int, p float64, on bool) (s state) {
		c, f := cs[k], fs[k]
		up, low := c.Up[1], c.Low[1]
		lift := (petals*up.Mass*(1+frame) + p) * Gravity
		if on {
			s.i.CUp, s.i.CLow = amps, mc*Gravity/(f[0][0][2]*amps)
		} else {
			lift += mc * Gravity
		}
		prod := lift / f.mean(Feed{RUp: 1, RLow: 1}, nil)[2]
		s.i.RUp = math.Sqrt(prod * math.Sqrt(low.Ohms/up.Ohms))
		if list[k].OD == 0 {
			s.i.RUp = amps
		}
		s.i.RLow = prod / s.i.RUp
		s.craft = petals*up.Ohms*sq(s.i.RUp) + c.Up[0].Ohms*sq(s.i.CUp)
		s.heat = s.craft + petals*low.Ohms*sq(s.i.RLow) + c.Low[0].Ohms*sq(s.i.CLow)
		if on {
			b, d := c.acHeat(s.i, list[k])
			s.craft += d
			s.heat += (rc-c.Low[0].Ohms)*sq(s.i.CLow) + b + d
		}
		return
	}
	name := func(k int) string {
		if list[k].OD == 0 {
			return "10 AWG copper"
		}
		return fmt.Sprintf("%s at %.0f mm", cs[k].Up[1].Name, 1e3*list[k].Pitch)
	}
	var rows [][]float64
	aim := []float64{500, 1000}
	best, least := []int{0, 0}, []float64{math.Inf(1), math.Inf(1)}
	for k, t := range list {
		cs[k] = NewCluster(0.3, offset, true)
		if t.OD > 0 {
			cs[k].top(t.ring())
		}
		fs[k] = cs[k].Forces(Pose{})
		mc = cs[k].Up[0].Mass * (1 + frame)
		m := petals * cs[k].Up[1].Mass * (1 + frame)
		fmt.Printf("  %-26s %3d      %5.0f kg       ", name(k), len(cs[k].Up[1].R), m)
		for _, p := range loads {
			s := plan(k, p, true)
			fmt.Printf("  %9.0f   ", s.heat/1e3)
			rows = append(rows, []float64{float64(k), 1e3 * t.OD, m, p, s.i.RUp, s.i.RLow, s.craft, s.heat, plan(k, p, false).heat})
			for j := range aim {
				if p == aim[j] && s.heat < least[j] {
					best[j], least[j] = k, s.heat
				}
			}
		}
		fmt.Println()
	}
	fmt.Println("  the least heat for a load comes when the ring weighs about as much as everything else it lifts")

	fmt.Printf("  the centre's ground tube has %.2f times its DC resistance at 50 Hz, its turns solved together\n", rc/cs[0].Low[0].Ohms)
	for j, p := range aim {
		k := best[j]
		c, f, up, low := cs[k], fs[k], cs[k].Up[1], cs[k].Low[1]
		s := plan(k, p, true)
		i, t := s.i, list[k]
		m := petals*up.Mass*(1+frame) + mc
		fmt.Printf("  DESIGN for %.0f kg: %s, %d turns and %.0f m a coil, %.0f kg with water; craft %.0f kg + load = %.0f N\n", p, name(k), len(up.R), up.length(), up.Mass, m, (m+p)*Gravity)
		fmt.Printf("    ring: %.0f A on the craft, %.0f A on the ground, %.0f N a coil; twelve in series take %.0f V and %.0f V\n", i.RUp, i.RLow,
			(m-mc+p)*Gravity/petals, petals*up.Ohms*i.RUp, petals*low.Ohms*i.RLow)
		b, d := c.acHeat(i, t)
		fmt.Printf("    heat: craft %.0f kW, ground %.0f kW; the centre's 50 Hz pair takes %.0f kW of it and stirs up %.1f kW in the ring's ground tubes and %.2f kW in its upper ones\n",
			s.craft/1e3, (s.heat-s.craft)/1e3, (c.Up[0].Ohms*sq(i.CUp)+rc*sq(i.CLow))/1e3, b/1e3, d/1e3)
		perM := (petals*up.Ohms*sq(i.RUp) + d) / (petals * up.length())
		flow := perM * up.length() / (waterCp * 20) // kg/s in one coil
		bar := func(n float64) float64 {            // Blasius, n sections of the coil in parallel, 0.55 mPa·s
			bore := t.OD - 2*t.Wall
			v := flow / n / 1000 / (math.Pi * bore * bore / 4)
			return 0.316 / math.Pow(1000*v*bore/0.55e-3, 0.25) * up.length() / n / bore * 500 * v * v / 1e5
		}
		fmt.Printf("    ring tube: %.0f W/m, %.1f A/mm²; %.2f kg/s of water in a coil at a 20 K rise, %.1f bar end to end, %.1f bar in four parallel sections; in free air alone it would rise %.0f K\n",
			perM, i.RUp/(1e6*(&Tube{OD: t.OD, Wall: t.Wall}).Area()), flow, bar(1), bar(4), perM/(cooling*math.Pi*t.OD))
		off, old := plan(k, p, false), plan(0, p, true)
		fmt.Printf("    with the centre's AC off and the ring carrying the centre coil too: %.0f and %.0f A, %.0f kW in all instead of %.0f kW\n", off.i.RUp, off.i.RLow, off.heat/1e3, s.heat/1e3)
		fmt.Printf("    10 AWG for the same load: %.0f A on the ground, %.0f kW\n", old.i.RLow, old.heat/1e3)
		per := func(q Pose, h float64) (w Wrench) {
			w.add(c.Forces(q).mean(i, nil), 1/h)
			w.add(f.mean(i, nil), -1/h)
			return
		}
		kx, ky := -per(Pose{X: 1e-3}, 1e-3)[0], -per(Pose{Yaw: 1e-3}, 1e-3)[5]
		fmt.Printf("    sideways an error grows e-fold in %.2f s; twice the runaway push takes %.0f %% of the ground ring current at 20 mm, %.0f %% for 30 mm of turn at the ring\n",
			math.Sqrt(-(m+p)/kx), 100*largest(f.steer(i, Wrench{0: 2 * kx * 0.02})), 100*largest(f.steer(i, Wrench{5: 2 * ky * 0.03 / ringR})))
	}
	fmt.Println()
	return writeCSV(data, "thick", "tube,od,mass,load,iup,ilow,craft,heat,off", rows)
}
