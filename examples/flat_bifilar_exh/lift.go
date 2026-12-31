// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"math/cmplx"

	"github.com/fdamador/kronspice/em"
)

// The lift design: the same 10 m bifilar coil in thick aluminium, floating
// on the currents it induces in an aluminium plate.

const (
	frame   = 0.25   // declared: structure, as a share of the mass of metal and water
	cooling = 10.0   // declared: free air and radiation, for comparison [W/m²K]
	warm    = 50.0   // declared: mean temperature of the water-cooled tube [°C]
	waterCp = 4180.0 // [J/kgK]
)

// Lift is one coil over the plate, with the same current in every turn.
type Lift struct {
	C      *Coil
	Im     *Images
	Tube   *Tube
	F, H   float64 // frequency, conductor centre above the plate [Hz, m]
	Mass   float64 // metal and the water in it [kg]
	Weight float64 // with the frame [N]
	Per    float64 // mean lift for 1 A of amplitude in every turn [N]
	Amp    float64 // amplitude that carries the weight [A]
	Air    float64 // temperature rise if only free air cooled it, resistivity held [K]
	Wire   float64 // heat in the conductor [W]
	Plate  float64 // and in the plate [W]
}

// NewLift computes one. A real plate's currents run a skin depth deep,
// which puts the image plane δ/2 below its surface (Wait's complex image).
func NewLift(od, wall, p, h, f float64) *Lift {
	delta := math.Sqrt(AlResistivity / (math.Pi * f * em.Mu0))
	l := &Lift{F: f, H: h, Tube: &Tube{OD: od, Wall: wall, P: p, H: h, Rho: AlResistivity * (1 + AlTemp*(warm-20))}}
	l.C = NewCoil(Config{Bifilar: true, Pitch: p, H: h + delta/2, Load: 1e-3, Tube: l.Tube})
	l.Im = NewImages(l.C)
	one := make([]float64, l.C.N())
	for i := range one {
		one[i] = 1
	}
	m, _ := l.Im.Force(one, make([]float64, len(one)))
	l.Per = m / 2
	long := l.C.WireLength()
	l.Mass = l.C.Mass() + long*math.Pi*sq(od/2-wall)*1000
	l.Weight = l.Mass * (1 + frame) * Gravity
	l.Amp = math.Sqrt(l.Weight / l.Per)
	l.Wire = l.Amp * l.Amp / 2 * l.Tube.Ohms(f) * long
	l.Air = l.Wire / (cooling * math.Pi * od * long)
	l.Plate = l.plate(l.Amp)
	return l
}

func (l *Lift) plate(amp float64) float64 {
	rs := math.Sqrt(math.Pi * l.F * em.Mu0 * AlResistivity)
	s := 0.0
	for _, r := range l.Im.plate {
		for _, v := range r {
			s += v
		}
	}
	return rs * s * amp * amp / 2
}

// RadialForce is the outward force on every turn for real currents,
// ∂W/∂R of the ring: J·B_z along its length, and its own ½J²dL/dR.
func (c *Coil) RadialForce(J []float64) []float64 {
	f := make([]float64, c.N())
	for i, r := range c.R {
		b := 0.0
		for j, a := range c.R {
			if i == j {
				_, _, z, _, _, _ := ring(a, r, 2*c.H)
				b -= J[j] * z
				continue
			}
			b += J[j] * ringG(a, r, 0, c.H)[2]
		}
		f[i] = J[i]*b*2*math.Pi*r + J[i]*J[i]/2*em.Mu0*(math.Log(8*r/c.A)-1)
	}
	return f
}

// Downflow is the path the coil's weight takes to the plate. A static or
// cycle-mean magnetic field in air passes force on without loss: the
// upward force carried by a disc of radius r at height z is
// ∫(B_r² − B_z²)/2μ0·2πr dr, and its contours are the lines of force. It
// returns that integral at radii k·dr, by height.
func (c *Coil) Downflow(J []float64, dr float64, nr int, z []float64) [][]float64 {
	out := make([][]float64, len(z))
	parallel(len(z), func(iz int) {
		row, s := make([]float64, nr), 0.0
		for k := range row {
			r := (float64(k) + 0.5) * dr
			br, bz := 0.0, 0.0
			for i, a := range c.R {
				v := ringG(a, r, z[iz], c.H)
				br += J[i] * v[1]
				bz += J[i] * v[2]
			}
			s += (br*br - bz*bz) / (2 * em.Mu0) * 2 * math.Pi * r * dr
			row[k] = s
		}
		out[iz] = row
	})
	return out
}

func liftPart(data string) error {
	fmt.Println("LIFT DESIGN: thick aluminium over an aluminium plate, 10 m bifilar, every turn in series")
	fmt.Printf("  the lift carries metal, cooling water and a frame of %.0f %% of both; tubes at %.0f °C; the heat includes crowding by neighbours and plate\n", 100*frame, warm)
	fmt.Println("  conductor (50 Hz, centre 0.25 m up)   pitch   turns   metal + water    current    heat: coil    plate    per kg floated   per m²*   rise in air alone")
	area := math.Pi * (OuterR*OuterR - InnerR*InnerR)
	type tc struct{ od, wall, p float64 }
	list := []tc{{2 * WireRadius, WireRadius, 0.05}, {0.010, 0.005, 0.05}, {0.020, 0.010, 0.05}, {0.030, 0.003, 0.06}, {0.050, 0.005, 0.10}, {0.040, 0.008, 0.08}, {0.040, 0.008, 0.06}, {0.080, 0.010, 0.12}}
	ls := make([]*Lift, len(list))
	parallel(len(list), func(i int) { ls[i] = NewLift(list[i].od, list[i].wall, list[i].p, 0.25, 50) })
	var rows [][]float64
	for i, l := range ls {
		name := fmt.Sprintf("tube %.0f × %.0f mm", 1e3*list[i].od, 1e3*list[i].wall)
		if list[i].wall == list[i].od/2 {
			name = fmt.Sprintf("rod %.1f mm", 1e3*list[i].od)
		}
		fmt.Printf("    %-32s %4.0f mm  %3d   %5.0f + %4.0f kg  %6.0f A    %6.1f kW  %6.1f kW      %5.0f W      %5.2f kW   %5.0f K\n",
			name, 1e3*list[i].p, l.C.N(), l.C.Mass(), l.Mass-l.C.Mass(), l.Amp/math.Sqrt2, l.Wire/1e3, l.Plate/1e3, (l.Wire+l.Plate)/(l.Weight/Gravity), l.Wire/area/1e3, l.Air)
		rows = append(rows, []float64{list[i].od, list[i].wall, list[i].p, l.C.Mass(), l.Mass, l.Weight, l.Amp / math.Sqrt2, l.Wire, l.Plate, l.Air})
	}
	fmt.Printf("    * of winding; a wide sheet of any thickness at DC resistance and 20 °C would need 2ρ·density·g·(1+frame)/μ0 = %.2f kW/m²\n", 2*AlResistivity*AlDensity*Gravity*(1+frame)/em.Mu0/1e3)
	if err := writeCSV(data, "lift_conductors", "od,wall,p,metal,mass,weight,i,wire,plate,air", rows); err != nil {
		return err
	}
	const od, wall, p = 0.040, 0.008, 0.08
	fmt.Println("  the 40 × 8 mm tube at 80 mm pitch against frequency, 0.25 m up:")
	fs := []float64{25, 50, 100, 200, 400, 1000}
	fl := make([]*Lift, len(fs))
	parallel(len(fs), func(i int) { fl[i] = NewLift(od, wall, p, 0.25, fs[i]) })
	for i, l := range fl {
		fmt.Printf("    %5.0f Hz: %5.0f A, coil %5.1f kW, plate %5.1f kW, plate skin depth %4.1f mm\n", fs[i], l.Amp/math.Sqrt2, l.Wire/1e3, l.Plate/1e3,
			1e3*math.Sqrt(AlResistivity/(math.Pi*fs[i]*em.Mu0)))
	}
	fmt.Println("  and against height, 50 Hz:")
	hs := []float64{0.1, 0.15, 0.25, 0.5, 1, 2}
	hl := make([]*Lift, len(hs))
	parallel(len(hs), func(i int) { hl[i] = NewLift(od, wall, p, hs[i], 50) })
	for i, l := range hl {
		fmt.Printf("    %4.2f m: %5.0f A, coil %6.1f kW, plate %5.1f kW\n", hs[i], l.Amp/math.Sqrt2, l.Wire/1e3, l.Plate/1e3)
	}

	d := ls[5] // the design
	c := d.C
	one := make([]float64, c.N())
	for i := range one {
		one[i] = d.Amp
	}
	_, l1 := arrayOhms(tubeCells(od/2, wall, 5, 40), p, d.H, d.Tube.Rho, d.F)
	_, l2 := arrayOhms([]cell{{0, 0, d.Tube.Area(), od / 2}}, p, d.H, d.Tube.Rho, d.F)
	fmt.Printf("  THE DESIGN: 40 × 8 mm tube, %d turns, %.0f m, %.0f kg with water + %.0f kg frame, %.0f N, floating 0.25 m up on %.0f A rms at 50 Hz (R_ac/R_dc = %.2f; crowding changes the lift by %+.1f %%)\n",
		c.N(), c.WireLength(), d.Mass, d.Mass*frame, d.Weight, d.Amp/math.Sqrt2, d.Tube.Ohms(d.F)*d.Tube.Area()/d.Tube.Rho, 100*(l1/l2-1))
	p1, err := c.AC(d.F)
	if err != nil {
		return err
	}
	tw, err := c.Spice1(d.F)
	if err != nil {
		return err
	}
	lo, hi := math.Inf(1), 0.0
	twin := 0.0
	for i, x := range p1.I {
		a := cmplx.Abs(x)
		lo, hi = math.Min(lo, a), math.Max(hi, a)
		twin = math.Max(twin, cmplx.Abs(x-tw.I[i])/a)
	}
	z := 1/p1.I[0] - SourceOhms
	fmt.Printf("    terminals: %.3f + j%.3f Ω, %.2f kV rms, %.0f kVA; current equal along the coil to %.0e; kronspice twin %.0e\n",
		real(z), imag(z), d.Amp/math.Sqrt2*cmplx.Abs(z)/1e3, sq(d.Amp)/2*cmplx.Abs(z)/1e3, hi/lo-1, twin)
	fmt.Printf("    a series capacitor of %.0f µF cancels the reactance; the supply then gives %.0f kW\n", 1e6/(2*math.Pi*d.F*imag(z)), (d.Wire+d.Plate)/1e3)

	fmt.Printf("    the water carries the coil's heat away at %.1f kg/s with a 20 K rise, fed to the turns in parallel; twice the heat floats twice the total mass\n", d.Wire/(waterCp*20))

	// Where the weight goes.
	const dr, nr = 0.01, 1500
	var zs []float64
	for y := -c.H + 0.005; y < 0.6; y += 0.01 {
		zs = append(zs, y)
	}
	psi := c.Downflow(scale(one, 1/math.Sqrt2), dr, nr, zs)
	pl := psi[0]
	total := pl[nr-1]
	at := func(r float64) float64 { return pl[int(r/dr)-1] / total }
	land, stand := 0.0, 0.0
	for k := range pl {
		prev := 0.0
		if k > 0 {
			prev = pl[k-1]
		}
		land += (float64(k) + 0.5) * dr * (pl[k] - prev) / total
	}
	for _, r := range c.R {
		stand += 2 * math.Pi * r * r / c.WireLength()
	}
	vert := 0.0
	for _, v := range d.Im.dM {
		for _, m := range v {
			vert += m * d.Amp * d.Amp / 4
		}
	}
	rad, out := c.RadialForce(scale(one, 1/math.Sqrt2)), 0.0
	for _, f := range rad {
		out += f
	}
	fmt.Println("  WHERE THE WEIGHT GOES")
	fmt.Printf("    the field hands all %.0f N to the plate (stress on it %.0f N); mean radius of the weight %.2f m, of the push on the plate %.2f m\n", vert, total, stand, land)
	fmt.Printf("    beyond the rim (5 m) lands %.1f %%, beyond 4 m %.0f %%, inside 0.5 m %.2f %%\n", 100*(1-at(5)), 100*(1-at(4)), 100*at(0.5))
	fmt.Printf("    sideways, the turns are pressed outward with %.0f N in all, %.2f times the weight, balanced round the ring by %.0f N of pull in the tubes\n", out, out/d.Weight, out/(2*math.Pi))
	if data != "" {
		var rows [][]float64
		for i, y := range zs {
			for k := 4; k < 900; k += 5 {
				rows = append(rows, []float64{y, (float64(k) + 1) * dr, psi[i][k] / total})
			}
		}
		if err := writeCSV(data, "lift_paths", "z,r,share", rows); err != nil {
			return err
		}
		rows = nil
		for i, r := range c.R {
			v := 0.0
			for j := range one {
				v += d.Im.dM[i][j] * d.Amp * d.Amp / 4
			}
			rows = append(rows, []float64{r, v / (2 * math.Pi * r), rad[i] / (2 * math.Pi * r)})
		}
		if err := writeCSV(data, "lift_turns", "r,up,out", rows); err != nil {
			return err
		}
	}

	// The same coil sending power outward while it floats.
	fmt.Println("  FLOATING AND SENDING E×H OUTWARD: a load at the rim, current held at the lifting value")
	fmt.Println("    load       through the middle   flows back   voltage at the source   of corona limit   momentum rate P/c   against the weight")
	rows = nil
	for _, r := range []float64{1e-3, 0.03, 0.3, 3, 30, 60} {
		cfg := c.Config
		cfg.Load = r
		b := &Bench{C: NewCoil(cfg)}
		b.S = NewShells(b.C)
		q, err := b.C.AC(d.F)
		if err != nil {
			return err
		}
		k := sq(d.Amp / cmplx.Abs(q.J[c.N()/2]))
		mean, a, bk := b.S.cycle(q)
		vt := cmplx.Abs(1-q.I[0]*SourceOhms) * math.Sqrt(k)
		lim, _ := b.C.SourceLimit(q)
		fmt.Printf("    %6.3g Ω     %10.1f kW        %5.1f %%         %7.1f kV peak          %6.3f           %8.2g N           %.1e\n",
			r, mean*k/1e3, 100*bk, vt/1e3, math.Sqrt(k)/lim, mean*k/em.SpeedOfLight, mean*k/em.SpeedOfLight/d.Weight)
		if r == 3 && data != "" { // for the animation: mean E×H in the gap and above
			var m [2]*Map
			for j := range m {
				J, dJ, Q, dQ, I := q.at(float64(j) * math.Pi / 2)
				m[j] = b.C.Fields(J, dJ, Q, dQ, I, 0.01, 25, 28, []float64{-d.H / 2, 0.3})
			}
			var sr [][]float64
			for j, x := range m[0].R {
				sr = append(sr, []float64{x, k * (m[0].Sr[0][j] + m[1].Sr[0][j]) / 2, k * (m[0].Sr[1][j] + m[1].Sr[1][j]) / 2})
			}
			if err := writeCSV(data, "lift_exh", "r,below,above", sr); err != nil {
				return err
			}
		}
		rows = append(rows, []float64{r, mean * k, a * k, bk, vt, math.Sqrt(k) / lim})
	}
	if err := writeCSV(data, "lift_outward", "r,mean,swing,back,v,corona", rows); err != nil {
		return err
	}
	fmt.Printf("    to carry the weight by P/c the outward flow would have to be %.1e W and all turned downward\n", d.Weight*em.SpeedOfLight)

	return d.takeoff(data)
}

// cycle gives the mean and swing of the flow through the middle radius,
// P(θ) = mean + swing·cos(2θ + α), and the energy that flows back inward as
// a share of what flows out.
func (s *Shells) cycle(p *Phasors) (mean, swing, back float64) {
	return s.cycleAt(p, s.Mid)
}

func (s *Shells) cycleAt(p *Phasors, g int) (mean, swing, back float64) {
	f := func(th float64) float64 { return flow(s.Instant(p, th), g) }
	a, b := f(0), f(math.Pi/2)
	mean = (a + b) / 2
	swing = math.Hypot(a-mean, f(math.Pi/4)-mean)
	if swing > math.Abs(mean) {
		x := math.Acos(-mean / swing) // positive for |φ| < x
		pos := mean*x + swing*math.Sin(x)
		neg := pos - mean*math.Pi
		if back = neg / pos; mean < 0 {
			back = 1 / back
		}
	}
	return
}

// takeoff follows the height while the current is raised over 4 s, held,
// and lowered: m·z″ = F(z)·i² − mg − damping. Guides hold the coil level
// and centred.
func (d *Lift) takeoff(data string) error {
	const stop, dt = 14.0, 1e-3
	n := 40
	hs, fs := make([]float64, n), make([]float64, n)
	parallel(n, func(i int) {
		hs[i] = 0.05 * math.Pow(20, float64(i)/float64(n-1))
		c := NewCoil(Config{Bifilar: true, Pitch: d.C.Pitch, H: hs[i] + d.C.H - d.H, Tube: d.Tube})
		s, h := 0.0, 2*c.H
		for _, a := range c.R {
			for _, b := range c.R {
				s -= (em.MutualCircles(a, b, h+1e-4*h) - em.MutualCircles(a, b, h-1e-4*h)) / (1e-4 * h)
			}
		}
		fs[i] = s / 4
	})
	per := func(z float64) float64 {
		x := math.Log(z/0.05) / math.Log(20) * float64(n-1)
		i := max(0, min(n-2, int(x)))
		return fs[i] + (fs[i+1]-fs[i])*(z-hs[i])/(hs[i+1]-hs[i])
	}
	const rest = 0.08 // on stops
	m := d.Weight / Gravity
	k := -(per(d.H*1.01) - per(d.H*0.99)) / (0.02 * d.H) * d.Amp * d.Amp // stiffness
	w := math.Sqrt(k / m)
	damp := 2 * 0.3 * w * m // declared: 0.3 of critical
	z, v, up := rest, 0.0, math.NaN()
	var rows [][]float64
	for s := 0; s <= int(stop/dt); s++ {
		t := float64(s) * dt
		i := d.Amp * math.Min(1, math.Min(t/4, math.Max(0, (stop-1-t)/4)))
		f := per(z) * i * i
		if s%50 == 0 {
			rows = append(rows, []float64{t, i / math.Sqrt2, z, f})
		}
		v += (f - d.Weight - damp*v) / m * dt
		z += v * dt
		if z < rest {
			z, v = rest, 0
		} else if math.IsNaN(up) && z > rest+1e-3 {
			up = i / math.Sqrt2
		}
	}
	fmt.Printf("  TAKE-OFF from %.0f mm stops: it lifts off at %.0f A rms, floats at 0.25 m with a bounce of %.2f Hz (stiffness %.0f kN/m); vertical is stable by itself, sideways and tilt need guides\n\n",
		1e3*rest, up, w/(2*math.Pi), k/1e3)
	return writeCSV(data, "takeoff", "t,i,z,f", rows)
}
