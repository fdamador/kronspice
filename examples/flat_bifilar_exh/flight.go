// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
)

// Off-centre loads, and a whole flight: from stops 0.1 m above the ground
// coils up to 0.3 m, a hover, and back.

const (
	rise     = 0.2   // the stops hold the craft this far below its hover [m]
	learnTau = 0.6   // how fast the controller learns a lasting push [s]
	padK     = 1e6   // stiffness of each of twelve stops, at the ring [N/m]
	padC     = 1.2e4 // and damping [N·s/m]
	padMu    = 0.3   // declared: friction on the stops
	slip     = 2e-3  // speed over which friction builds up [m/s]

	// the flight's timetable [s]
	fieldsOn  = 1.0  // craft and centre currents up from 0
	liftReady = 3.0  // ground ring currents up
	hoverFrom = 8.0  // at 0.3 m
	hoverTo   = 10.0 // starts down
	downBy    = 15.0 // on the stops
	ringOff   = 17.0
	flightEnd = 18.0
)

// Level is the craft held at one height: the ground current that carries
// it, its stiffness and the trims and gains for it.
type Level struct {
	Z         float64
	I         float64
	K, Kp, Kd [6]float64
	T         [6][]float64
}

// levels works out the craft at five heights below the hover.
func (k *Craft) levels() {
	const n = 5
	k.Low = make([]Level, n)
	parallel(n, func(j int) {
		l := &k.Low[j]
		l.Z = -rise * float64(n-1-j) / (n - 1)
		sum := func(q [6]float64, i Feed) (w Wrench) {
			f := k.split(pose(q))
			w.add(f[0][0], i.CUp*i.CLow)
			for g := 1; g <= petals; g++ {
				w.add(f[1][g], i.RUp*i.RLow)
			}
			return
		}
		q := [6]float64{2: l.Z}
		i := k.I
		i.RLow = 0
		own := sum(q, i)[2]
		i.RLow = 1
		l.I = (k.Weight - own) / (sum(q, i)[2] - own)
		i.RLow = l.I
		const h = 2e-3
		for d := range l.K {
			a, b := q, q
			a[d] += h
			b[d] -= h
			l.K[d] = -(sum(a, i)[d] - sum(b, i)[d]) / (2 * h)
		}
		l.Kp, l.Kd = k.gains(l.K)
		f := k.split(pose(q))
		var F Forces // each ground coil's wrench on the ring, held in one row
		for g := 1; g <= petals; g++ {
			F[1][g] = f[1][g]
		}
		for d := range l.T {
			var w Wrench
			w[d] = 1
			l.T[d] = F.steer(i, w)
		}
	})
}

func smooth(x float64) float64 {
	x = math.Max(0, math.Min(1, x))
	return x * x * x * (10 + x*(6*x-15))
}

// goalZ is the height asked for, from the hover.
func goalZ(t Trial, now float64) float64 {
	if !t.Flight {
		return 0
	}
	// a little below the stops at both ends, so that it sits firmly
	return -rise - 0.002 + (rise+0.002)*(smooth((now-liftReady)/(hoverFrom-liftReady))-smooth((now-hoverTo)/(downBy-hoverTo)))
}

// level is the controller's set for the height asked for, and how far the
// craft's and centre's currents and the ground ring's are up.
func (k *Craft) level(t Trial, now float64) (l Level, on, ring float64) {
	l = Level{I: k.I.RLow, K: k.K, Kp: k.Kp, Kd: k.Kd, T: k.T}
	if !t.Flight {
		return l, 1, 1
	}
	on = smooth(now/fieldsOn) * (1 - smooth((now-ringOff)/(flightEnd-ringOff)))
	ring = smooth((now-fieldsOn)/(liftReady-fieldsOn)) * (1 - smooth((now-downBy)/(ringOff-downBy)))
	x := math.Max(0, math.Min(float64(len(k.Low)-1), (goalZ(t, now)+rise)/rise*float64(len(k.Low)-1)))
	j := min(int(x), len(k.Low)-2)
	a, b, s := &k.Low[j], &k.Low[j+1], x-float64(j)
	mix := func(u, v float64) float64 { return u + s*(v-u) }
	l.I = mix(a.I, b.I)
	for d := range l.K {
		l.K[d], l.Kp[d], l.Kd[d] = mix(a.K[d], b.K[d]), mix(a.Kp[d], b.Kp[d]), mix(a.Kd[d], b.Kd[d])
		l.T[d] = make([]float64, petals)
		for g := range l.T[d] {
			l.T[d][g] = mix(a.T[d][g], b.T[d][g])
		}
	}
	return
}

// body is the inverse of the mass matrix about the craft's centre, with the
// load's centre at r.
func (k *Craft) body(r [3]float64) (inv [6][6]float64) {
	m, c := k.Load, r
	M := [6][6]float64{}
	for d := range M {
		M[d][d] = k.Mass[d]
	}
	// speed of the load: v + ω × c
	x := [3][3]float64{{0, c[2], -c[1]}, {-c[2], 0, c[0]}, {c[1], -c[0], 0}}
	for a := 0; a < 3; a++ {
		for b := 0; b < 3; b++ {
			M[a][3+b] += m * x[a][b]
			M[3+b][a] += m * x[a][b]
			for e := 0; e < 3; e++ {
				M[3+a][3+b] += m * x[e][a] * x[e][b]
			}
		}
	}
	for b := range inv {
		A, y := make([][]float64, 6), make([]float64, 6)
		for a := range A {
			A[a] = append([]float64(nil), M[a][:]...)
		}
		y[b] = 1
		for a, v := range solve(A, y) {
			inv[a][b] = v
		}
	}
	return
}

// stops is the push of the twelve stops under the ring, with friction.
func (k *Craft) stops(t Trial, q, v [6]float64) (w Wrench, touching bool) {
	if !t.Flight {
		return
	}
	turn := pose(q).turn()
	for u := 1; u <= petals; u++ {
		ax, ay, az := turn(k.C.C[u][0], k.C.C[u][1], 0)
		deep := -rise - (q[2] + az)
		if deep <= 0 {
			continue
		}
		vx, vy, vz := v[0]+v[4]*az-v[5]*ay, v[1]+v[5]*ax-v[3]*az, v[2]+v[3]*ay-v[4]*ax
		n := math.Max(0, padK*deep-padC*vz)
		touching = touching || n > 0
		s := -padMu * n / math.Sqrt(vx*vx+vy*vy+slip*slip)
		fx, fy := s*vx, s*vy
		w.add(Wrench{fx, fy, n, ay*n - az*fy, az*fx - ax*n, ax*fy - ay*fx}, 1)
	}
	return
}

func flightPart(data string) error {
	k := NewCraft(1000, true)
	k.levels()
	fmt.Println("OFF-CENTRE LOADS AND A WHOLE FLIGHT: the 20 × 3 mm craft with 1,000 kg")
	fmt.Printf("  the controller now also learns a lasting push, over about %.1f s\n", learnTau)
	offs := []float64{0.1, 0.3, 0.6, 1, 1.5, 2, 3}
	told := []float64{1, 2, 3, 4, 5}
	tall := []float64{1, 3, 6, 10, 15}
	var tr []Trial
	for _, x := range offs {
		tr = append(tr, Trial{At: [3]float64{x, 0, 0}, Learn: true, Stop: 5})
	}
	for _, x := range told {
		tr = append(tr, Trial{At: [3]float64{x, 0, 0}, Learn: true, Known: 0.9, Stop: 5})
	}
	for _, z := range tall {
		tr = append(tr, Trial{At: [3]float64{0, 0, z}, Learn: true, Stop: 5, Start: Pose{X: 0.01}})
	}
	base := len(tr)
	start := Pose{X: 0.008, Y: -0.006, Yaw: 0.01 / ringR}
	ship := Trial{Start: start, Flight: true, Learn: true, Stop: flightEnd}
	a, b, c, d, e := ship, ship, ship, ship, ship
	a.Known = 1
	b.At, b.Known = [3]float64{0.5, 0, 1}, 0.9
	c.At = b.At
	d.At, d.Known, d.Push, d.From, d.To = b.At, 0.9, 200, 5, 7
	e.Free = true
	tr = append(tr, a, b, c, d, e)
	fl := make([]*Flight, len(tr))
	parallel(len(tr), func(n int) { fl[n] = k.Fly(tr[n]) })

	line := func(what string, v float64, f *Flight) {
		res := fmt.Sprintf("held: edge dips %3.0f mm, sideways %4.1f mm, currents move by %4.1f %%", 1e3*f.Tip, 1e3*f.Worst, 100*f.Trim)
		if f.Lost > 0 {
			res = fmt.Sprintf("LOST at %.2f s", f.Lost)
		}
		fmt.Printf("    %-34s %4.2f m   %s\n", what, v, res)
	}
	fmt.Println("  hovering at 0.3 m:")
	n := 0
	for _, x := range offs {
		line("load jumps off centre, untold", x, fl[n])
		n++
	}
	for _, x := range told {
		line("load off centre, 90 % of it known", x, fl[n])
		n++
	}
	for _, z := range tall {
		line("load centred but this high up", z, fl[n])
		n++
	}
	fmt.Printf("  the flight: stops at %.1f m, fields up by %.0f s, lift-off, %.1f m at %.0f s, down from %.0f s, on the stops by %.0f s; it starts 10 mm off and 10 mm turned\n",
		k.C.Z-rise, liftReady, k.C.Z, hoverFrom, hoverTo, downBy)
	fmt.Print("  ground ring current that carries it: ")
	for _, l := range k.Low {
		fmt.Printf(" %.2f m %.0f A ", k.C.Z+l.Z, l.I)
	}
	fmt.Println()
	names := []string{"load centred", "load 0.5 m off and 1 m up, weighed on the stops", "the same, not weighed", "weighed, with 200 N sideways from 5 to 7 s", "load centred, no steering"}
	var rows [][]float64
	for j, s := range names {
		f := fl[base+j]
		res := "flew and landed"
		switch {
		case f.Lost > 0:
			res = fmt.Sprintf("LOST at %.2f s", f.Lost)
		case !f.Up || !f.Down:
			res = "never left the stops or never landed"
		}
		fmt.Printf("    %-50s %-16s", s, res)
		if f.Lost == 0 {
			air := 0.0
			for _, r := range f.Rows {
				if r[0] > hoverFrom-1 {
					air = math.Max(air, math.Hypot(r[1], r[2]))
				}
			}
			fmt.Printf("  touches at %.0f mm/s; sideways %.1f mm at most, %.1f mm from 7 s on; edge dips %.0f mm; currents move by %.0f %%", 1e3*f.Touch, 1e3*f.Worst, 1e3*air, 1e3*f.Tip, 100*f.Trim)
		}
		fmt.Println()
		for _, r := range f.Rows {
			rows = append(rows, append([]float64{float64(j)}, r...))
		}
	}
	fmt.Println()
	head := "case,t,x,y,z,roll,tilt,yaw,trim"
	for g := 1; g <= petals; g++ {
		head += fmt.Sprintf(",i%d", g)
	}
	if err := writeCSV(data, "flight", head, rows); err != nil {
		return err
	}
	rows = nil
	for j := 0; j < base; j++ {
		kind, v := 0.0, tr[j].At[0]
		if tr[j].Known > 0 {
			kind = 1
		} else if tr[j].At[2] > 0 {
			kind, v = 2, tr[j].At[2]
		}
		rows = append(rows, []float64{kind, v, fl[j].Lost, fl[j].Tip, fl[j].Worst, fl[j].Trim})
	}
	return writeCSV(data, "loads", "kind,at,lost,tip,side,trim", rows)
}
