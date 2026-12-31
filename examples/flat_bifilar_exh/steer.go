// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"math/rand/v2"
)

// Steering the craft of thick.go: a rigid body in six directions, held by
// the currents of the twelve ground ring coils, each with its own supply.
// The magnetic force is the full one at every position, not a linear law.

const (
	rail     = 60.0  // declared: each supply gives up to ± this [V]
	trimMax  = 0.5   // declared: ground currents may move by this share
	sensorSD = 5e-4  // declared: noise of each position reading [m]
	latency  = 5     // declared: age of a reading when used [ms]
	loopTau  = 5e-3  // current loop [s]
	poseStep = 2e-3  // forces are refreshed this often [s]
	elecStep = 25e-5 // currents are integrated in steps of [s]
	loadR    = 2.0   // declared: the load is a disc of this radius, in the coil plane [m]
	lost     = 0.12  // sideways error taken as lost [m]
)

// table is the field of a ground winding at 1 A on a grid.
type table struct {
	dr, dz, z0 float64
	nr, nz     int
	b          [][2]float64
}

func newTable(w *Winding, rmax float64) *table {
	t := &table{dr: 0.01, dz: 0.01, z0: 0.05}
	t.nr, t.nz = int(rmax/t.dr)+2, 62
	t.b = make([][2]float64, t.nr*t.nz)
	parallel(t.nz, func(j int) {
		for i := 0; i < t.nr; i++ {
			for _, a := range w.R {
				_, u, v, _, _, _ := ring(a, math.Max(float64(i)*t.dr, 1e-9), t.z0+float64(j)*t.dz)
				t.b[j*t.nr+i][0] += u
				t.b[j*t.nr+i][1] += v
			}
		}
	})
	return t
}

func (t *table) at(r, z float64) (br, bz float64) {
	x, y := r/t.dr, (z-t.z0)/t.dz
	i, j := min(max(int(x), 0), t.nr-2), min(max(int(y), 0), t.nz-2)
	fx, fy := x-float64(i), y-float64(j)
	k := j*t.nr + i
	a, b, c, d := &t.b[k], &t.b[k+1], &t.b[k+t.nr], &t.b[k+t.nr+1]
	wa, wb, wc, wd := (1-fx)*(1-fy), fx*(1-fy), (1-fx)*fy, fx*fy
	return wa*a[0] + wb*b[0] + wc*c[0] + wd*d[0], wa*a[1] + wb*b[1] + wc*c[1] + wd*d[1]
}

// Craft is the plant and its controller's constants.
type Craft struct {
	C        *Cluster
	big, sml *table
	I        Feed
	Mass     [6]float64 // kg and kg·m²
	Weight   float64
	R        float64
	Linv     [petals][petals]float64
	L        float64         // of one coil [H]
	Emf      [petals]float64 // 50 Hz from the centre, amplitude [V]
	K        [6]float64      // stiffness of the uncontrolled craft; negative runs away
	T        [6][]float64    // trims for a unit of each force and torque
	Kp, Kd   [6]float64
	Load     float64 // [kg]
	Low      []Level // the same craft lower down, from the stops up
}

// split is the wrench of each ground coil at 1 A on the craft's centre coil
// at 1 A and on its ring at 1 A.
type split [2][petals + 1]Wrench

// Turns far from a ground coil are taken two to four at a time.
func (k *Craft) split(p Pose) *split {
	const n = 32
	var co, si [n]float64
	for m := range co {
		q := 2 * math.Pi * (float64(m) + 0.5) / n
		co[m], si[m] = math.Cos(q), math.Sin(q)
	}
	var f split
	c, turn := k.C, p.turn()
	// the rotation, column by column
	xx, xy, xz := turn(1, 0, 0)
	yx, yy, yz := turn(0, 1, 0)
	for u := range c.Up {
		ox, oy, oz := turn(c.C[u][0], c.C[u][1], 0)
		for g := range c.Low {
			t, lump := k.sml, 2
			if g == 0 {
				t = k.big
			}
			if far := math.Hypot(c.C[u][0]-c.G[g][0], c.C[u][1]-c.G[g][1]); u == g && u > 0 {
				lump = 1
			} else if far > 5 && u*g > 0 {
				lump = 4
			}
			w := &f[min(u, 1)][g]
			s := -c.Sense[u] * c.Sense[g]
			px, py, pz := p.X-c.G[g][0], p.Y-c.G[g][1], p.Z+c.Z
			R := c.Up[u].R
			for e := 0; e < len(R); e += lump {
				part := R[e:min(e+lump, len(R))]
				a := 0.0
				for _, v := range part {
					a += v / float64(len(part))
				}
				dl := 2 * math.Pi * a / n * float64(len(part))
				for m := 0; m < n; m++ {
					ax, ay, az := ox+a*(co[m]*xx+si[m]*yx), oy+a*(co[m]*xy+si[m]*yy), oz+a*(co[m]*xz+si[m]*yz)
					tx, ty, tz := dl*(co[m]*yx-si[m]*xx), dl*(co[m]*yy-si[m]*xy), dl*(co[m]*yz-si[m]*xz)
					x, y := ax+px, ay+py
					r := math.Sqrt(x*x+y*y) + 1e-9
					br, bz := t.at(r, az+pz)
					bx, by := s*br*x/r, s*br*y/r
					bz *= s
					fx, fy, fz := ty*bz-tz*by, tz*bx-tx*bz, tx*by-ty*bx
					w[0] += fx
					w[1] += fy
					w[2] += fz
					w[3] += ay*fz - az*fy
					w[4] += az*fx - ax*fz
					w[5] += ax*fy - ay*fx
				}
			}
		}
	}
	return &f
}

func (p Pose) vec() [6]float64 { return [6]float64{p.X, p.Y, p.Z, p.Roll, p.Tilt, p.Yaw} }
func pose(v [6]float64) Pose {
	return Pose{X: v[0], Y: v[1], Z: v[2], Roll: v[3], Tilt: v[4], Yaw: v[5]}
}

// NewCraft is the 20 × 3 mm tube design with a load; the centre pair is on
// 50 Hz, or off and carried by the ring.
func NewCraft(load float64, ac bool) *Craft {
	c := NewCluster(0.3, offset, true)
	c.top(Tubing{0.020, 0.003, 0.05}.ring())
	up, low := c.Up[1], c.Low[1]
	k := &Craft{C: c, big: newTable(c.Low[0], 10), sml: newTable(low, 18), R: low.Ohms}
	mc, mr := c.Up[0].Mass*(1+frame), petals*up.Mass*(1+frame)
	r2 := func(w *Winding) (s float64) {
		for _, r := range w.R {
			s += 2 * math.Pi * r * r * r / w.length()
		}
		return
	}
	m := mc + mr + load
	jz := mc*r2(c.Up[0]) + mr*(ringR*ringR+r2(up)) + load*loadR*loadR/2
	k.Mass = [6]float64{m, m, m, jz / 2, jz / 2, jz}
	k.Load = load
	k.Weight = m * Gravity
	f := c.Forces(Pose{})
	lift := k.Weight
	if ac {
		k.I.CUp, k.I.CLow = amps, mc*Gravity/(f[0][0][2]*amps)
		lift -= mc * Gravity
	}
	prod := lift / f.mean(Feed{RUp: 1, RLow: 1}, nil)[2]
	k.I.RUp = math.Sqrt(prod * math.Sqrt(low.Ohms/up.Ohms))
	k.I.RLow = prod / k.I.RUp

	// The ground coils' inductances, and what the centre induces in them.
	l := make([][]float64, petals)
	k.L = mutual(low, low, 0)
	parallel(petals, func(a int) {
		l[a] = make([]float64, petals)
		l[a][a] = k.L
		for b := range l[a] {
			if g, h := c.G[a+1], c.G[b+1]; a != b {
				l[a][b] = c.Sense[a+1] * c.Sense[b+1] * linkage(low, low, math.Hypot(g[0]-h[0], g[1]-h[1]), 0)
			}
		}
		at := math.Hypot(c.G[a+1][0], c.G[a+1][1])
		k.Emf[a] = 2 * math.Pi * mains * math.Sqrt2 * c.Sense[a+1] *
			(linkage(c.Low[0], low, at, 0)*k.I.CLow - linkage(c.Up[0], low, at, c.Z)*k.I.CUp)
	})
	for b := 0; b < petals; b++ {
		m, e := make([][]float64, petals), make([]float64, petals)
		for a := range m {
			m[a] = append([]float64(nil), l[a]...)
		}
		e[b] = 1
		for a, v := range solve(m, e) {
			k.Linv[a][b] = v
		}
	}

	parallel(6, func(d int) {
		const h = 1e-3
		var q [6]float64
		q[d] = h
		a := c.Forces(pose(q)).mean(k.I, nil)
		q[d] = -h
		b := c.Forces(pose(q)).mean(k.I, nil)
		k.K[d] = -(a[d] - b[d]) / (2 * h)
		var w Wrench
		w[d] = 1
		k.T[d] = f.steer(k.I, w)
	})
	k.Kp, k.Kd = k.gains(k.K)
	return k
}

// gains pushes back twice as hard as the craft runs away, or adds half to
// the stiffness it has, and damps.
func (k *Craft) gains(K [6]float64) (kp, kd [6]float64) {
	for d, s := range K {
		kp[d] = 0.5 * s
		if s < 0 {
			kp[d] = -2 * s
		}
		kd[d] = 2 * 0.9 * math.Sqrt((kp[d]+s)*k.Mass[d])
	}
	return
}

// Trial is one run.
type Trial struct {
	Start   Pose
	Free    bool // no steering
	Limit   float64
	Push    float64 // sideways, along x [N]
	From    float64 // [s]
	To      float64
	Stop    float64
	Refresh float64 // of the forces; 0 is poseStep

	At     [3]float64 // centre of the load from the craft's centre [m]
	Known  float64    // share of the load's tipping moment told to the controller
	Learn  bool       // the controller also adds up what is left of the error
	Flight bool       // start on the stops, rise, hover, land
}

// Flight is what came of it.
type Flight struct {
	Rows   [][]float64 // every 10 ms: t, x, y, z, roll, tilt, yaw [m, rad], largest trim, twelve currents
	Lost   float64     // when, or 0
	Worst  float64     // largest sideways error after the start [m]
	Trim   float64     // largest share by which a ground current moved
	Volts  float64     // largest supply voltage
	Heat   float64     // mean heat in the ground ring [W]
	Settle float64     // last time the error passed a tenth of the start [s]
	Up     bool        // it left the stops
	Down   bool        // and came back to them
	Touch  float64     // speed at the first touch on landing [m/s]
	Tip    float64     // largest drop of the ring's edge by tilt [m]
	Books  float64     // electrical energy in − heat − field − work on the craft, of the supplies' [1]
}

func (k *Craft) Fly(t Trial) *Flight {
	out := &Flight{}
	rng := rand.New(rand.NewPCG(1945, 7))
	q, v := t.Start.vec(), [6]float64{}
	var i [petals]float64
	for g := range i {
		i[g] = k.I.RLow
	}
	field := func() (e float64) { // ½iLi of the ground ring
		m, b := make([][]float64, petals), i
		for a := range m {
			m[a] = append([]float64(nil), k.Linv[a][:]...)
		}
		for a, y := range solve(m, b[:]) {
			e += i[a] * y / 2
		}
		return
	}
	h := t.Refresh
	if h == 0 {
		h = poseStep
	}
	limit := t.Limit
	if limit == 0 {
		limit = trimMax
	}
	lag := int(math.Round(latency * 1e-3 / h))
	if t.Flight {
		q[2] = -rise
		for g := range i {
			i[g] = 0
		}
	}
	past := make([][6]float64, lag+1)
	for n := range past {
		past[n] = q
	}
	est, rate, sum := q, [6]float64{}, [6]float64{}
	inv, moment := k.body(t.At), t.At
	up, landed := false, false
	in, heat, work := 0.0, 0.0, 0.0
	w0 := 2 * math.Pi * mains
	size := func() float64 { return math.Max(math.Hypot(q[0], q[1]), math.Abs(q[5])*ringR) }
	first, start := size(), field()
	steps, sub := int(math.Round(t.Stop/h)), int(math.Round(h/elecStep))
	for n := 0; n <= steps; n++ {
		now := float64(n) * h
		if n%int(math.Round(0.01/h)) == 0 {
			tr := 0.0
			for _, a := range i {
				tr = math.Max(tr, math.Abs(a/k.I.RLow-1)) // of the current at 0.3 m
			}
			row := append([]float64{now}, q[:]...)
			out.Rows = append(out.Rows, append(append(row, tr), i[:]...))
		}
		if s := size(); n > 0 {
			out.Worst = math.Max(out.Worst, s)
			if s > first/10 {
				out.Settle = now
			}
			out.Tip = math.Max(out.Tip, ringR*math.Hypot(q[3], q[4]))
			if math.Hypot(q[0], q[1]) > lost || math.Abs(q[5])*ringR > lost || math.Abs(q[2]-goalZ(t, now))+ringR*math.Hypot(q[3], q[4]) > 0.2 {
				out.Lost = now
				break
			}
		}
		// What the controller sees and asks for.
		copy(past, past[1:])
		for d := range q {
			sd := sensorSD
			if d > 2 {
				sd /= ringR
			}
			past[lag][d] = q[d] + sd*rng.NormFloat64()
		}
		var ref [petals]float64
		lv, on, ring := k.level(t, now)
		goal := goalZ(t, now)
		miss6 := est
		miss6[2] -= goal
		a := h / 0.02
		for d, y := range past[0] { // a filter that carries position and rate
			est[d] += h * rate[d]
			miss := y - est[d]
			est[d] += a * miss
			rate[d] += a * a / 2 / h * miss
		}
		full := false
		for g := range ref {
			x := 0.0
			for d := range est {
				if !t.Free {
					x -= lv.T[d][g] * (lv.Kp[d]*miss6[d] + lv.Kd[d]*rate[d] + sum[d])
				}
			}
			// the load's tipping moment, as far as it is known
			tip := t.Known * k.Load * Gravity
			x += tip * (lv.T[3][g]*moment[1] - lv.T[4][g]*moment[0])
			if math.Abs(x) > limit {
				full = true
			}
			ref[g] = lv.I * ring * (1 + math.Max(-limit, math.Min(limit, x)))
		}
		f := k.split(pose(q))
		pads, touching := k.stops(t, q, v)
		if t.Learn && !full && !touching && ring == 1 {
			for d := range sum {
				sum[d] += h * (lv.Kp[d] + lv.K[d]) * miss6[d] / learnTau
			}
		}
		if t.Flight && now > hoverFrom {
			if touching && !landed {
				landed, out.Touch = true, math.Abs(v[2])
			}
		} else if t.Flight && !touching {
			up = true
		}
		// Work per ampere against each ground coil, at the craft's speed.
		var back [petals]float64
		for g := range back {
			for d := range v {
				back[g] += on * k.I.RUp * f[1][g+1][d] * v[d]
			}
		}
		var push Wrench
		for s := 0; s < sub; s++ {
			ph := w0 * (now + (float64(s)+0.5)*elecStep)
			cu, cl := on*math.Sqrt2*k.I.CUp*math.Cos(ph), on*math.Sqrt2*k.I.CLow*math.Cos(ph)
			var dv, mid [petals]float64
			for g := range i {
				emf := on * k.Emf[g] * math.Sin(ph)
				u := k.R*i[g] + back[g] + 0.95*emf + k.L*(ref[g]-i[g])/loopTau
				u = math.Max(-rail, math.Min(rail, u))
				out.Volts = math.Max(out.Volts, math.Abs(u))
				dv[g] = u - k.R*i[g] - back[g] - emf
				mid[g] = u - emf
			}
			old := i
			for g := range i {
				for j := range dv {
					i[g] += elecStep * k.Linv[g][j] * dv[j]
				}
			}
			share := 1 / float64(sub)
			for g := range i {
				m := (old[g] + i[g]) / 2
				in += mid[g] * m * elecStep
				heat += k.R * old[g] * m * elecStep
				work += back[g] * m * elecStep
				push.add(f[1][g+1], share*on*k.I.RUp*m)
				push.add(f[0][g+1], share*cu*m)
				if ring == 1 {
					out.Trim = math.Max(out.Trim, math.Abs(i[g]/lv.I-1))
				}
			}
			push.add(f[0][0], share*cu*cl)
			push.add(f[1][0], share*on*k.I.RUp*cl)
		}
		push[2] -= k.Weight
		push.add(pads, 1)
		ax, ay, _ := pose(q).turn()(moment[0], moment[1], moment[2])
		push[3] -= ay * k.Load * Gravity
		push[4] += ax * k.Load * Gravity
		if now >= t.From && now < t.To {
			push[0] += t.Push
		}
		for d := range v {
			for e := range push {
				v[d] += inv[d][e] * push[e] * h
			}
		}
		for d := range v {
			q[d] += v[d] * h
		}
	}
	out.Up, out.Down = up, landed
	out.Heat = heat / t.Stop
	if out.Lost > 0 {
		out.Heat = heat / out.Lost
	}
	out.Books = (in - heat - work - (field() - start)) / in
	return out
}

func steerPart(data string) error {
	k := NewCraft(1000, true)
	fmt.Println("STEERING: the 20 × 3 mm craft with 1,000 kg, twelve ground currents under feedback")
	fmt.Printf("  each ground ring coil: %.3f mH, %.2f mΩ, %.0f A at rest; its own supply gives up to ±%.0f V and may move the current by ±%.0f %%\n", 1e3*k.L, 1e3*k.R, k.I.RLow, rail, 100*trimMax)
	fmt.Printf("  the controller sees positions %.1f mm rough and %d ms old; the centre induces up to %.0f V at %.0f Hz, which the supplies cancel to 5 %%\n", 1e3*sensorSD, latency, largest(k.Emf[:]), mains)
	twist := 0.03 / ringR
	tr := []Trial{
		{Start: Pose{X: 0.005}, Free: true, Stop: 3},
		{Start: Pose{X: 0.02}, Stop: 3},
		{Start: Pose{Yaw: twist}, Stop: 3},
		{Start: Pose{X: 0.012, Y: -0.009, Yaw: 0.015 / ringR, Z: 0.02, Tilt: 0.25 * math.Pi / 180}, Stop: 3},
		{Push: 200, From: 0.5, To: 2.5, Stop: 5},
		{Push: 400, From: 0.5, To: 2.5, Stop: 5},
	}
	say := []string{"no steering, 5 mm off", "20 mm sideways", "30 mm of turn at the ring", "15 mm off, 15 mm of turn, 20 mm high, 0.25° tilt", "200 N sideways for 2 s", "400 N sideways for 2 s"}
	steady := len(tr)
	tr = append(tr, Trial{Stop: 3})
	errs := []float64{0.03, 0.04, 0.05, 0.06, 0.08, 0.1}
	grid := len(tr)
	for _, lim := range []float64{0.25, 0.5} {
		for _, e := range errs {
			tr = append(tr, Trial{Start: Pose{X: e}, Stop: 2, Limit: lim}, Trial{Start: Pose{Yaw: e / ringR}, Stop: 2, Limit: lim})
		}
	}
	fl := make([]*Flight, len(tr))
	parallel(len(tr), func(n int) { fl[n] = k.Fly(tr[n]) })
	fmt.Println("  start or push                                       outcome              worst error   settled by   ground currents move by   supply   heat, ground ring")
	for n, s := range say {
		f := fl[n]
		res, set := "held", fmt.Sprintf("%.2f s", f.Settle)
		if f.Lost > 0 {
			res, set = fmt.Sprintf("LOST at %.2f s", f.Lost), "–"
		} else if tr[n].Push > 0 {
			set = "–"
		}
		fmt.Printf("  %-50s  %-18s   %5.1f mm      %7s        %5.1f %%             %4.0f V    %6.1f kW\n", s, res, 1e3*f.Worst, set, 100*f.Trim, f.Volts, f.Heat/1e3)
	}
	f := fl[steady]
	fmt.Printf("  at rest, noise and the 50 Hz pair move the craft by %.2f mm at most and the currents by %.1f %%; heat %.1f kW, %.1f with quiet currents\n", 1e3*f.Worst, 100*f.Trim, f.Heat/1e3, petals*k.R*sq(k.I.RLow)/1e3)
	n := grid
	for _, lim := range []float64{0.25, 0.5} {
		var ok [2]float64
		var gone [2]bool
		for _, e := range errs {
			for d := range ok {
				if fl[n].Lost > 0 {
					gone[d] = true
				} else if !gone[d] {
					ok[d] = e
				}
				n++
			}
		}
		fmt.Printf("  with currents free to move by ±%.0f %%, it recovers from %.0f mm sideways and %.0f mm of turn at the ring (tried: 30, 40, 50, 60, 80, 100 mm)\n", 100*lim, 1e3*ok[0], 1e3*ok[1])
	}
	books := 0.0
	for _, f := range fl {
		books = math.Max(books, math.Abs(f.Books))
	}
	fmt.Printf("  the supplies' energy goes to heat, field and work on the craft to %.0e\n\n", books)
	var rows [][]float64
	for n := range say {
		for _, r := range fl[n].Rows {
			rows = append(rows, append([]float64{float64(n)}, r...))
		}
	}
	head := "case,t,x,y,z,roll,tilt,yaw,trim"
	for g := 1; g <= petals; g++ {
		head += fmt.Sprintf(",i%d", g)
	}
	return writeCSV(data, "steer", head, rows)
}
