// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"errors"
	"fmt"
	"math"
	"sync"

	"github.com/fdamador/kronspice/em"
)

// The field check: Maxwell's equations on a grid (em/fdtd.go), with no
// circuit model. Source 1 is a short electric dipole (strong E near it, the
// high-voltage kind), source 3 a current loop (strong B near it, the
// high-current kind). Both send one pulse; a half-wave receiving wire with a
// resistor in its middle is the load. The loop's axis points at the dipole,
// where its electric field is zero, so neither source does work on the
// other's field and each one's radiated energy is its own.
const (
	radCell   = 5e-3 // [m]
	radLambda = 24   // wavelength in cells
	radAbs    = 12   // absorbing layer [cells]
	radPulse  = 3.0  // pulse length [periods]
	radRun    = 11.0 // [periods]
	radHalf   = 5    // receiving wire: cells each side of the load
)

var radPeriod = radLambda * radCell / em.SpeedOfLight

// Shot is one run.
type Shot struct {
	I1, I3 float64 // peak currents; 0 = source off [A]
	Phase  float64 // carrier phase of source 3 [deg]
	Delay  float64 // source 3 fires later by this many periods
	RL     float64 // load [Ω]; 0 = no receiver at all
	Dist   int     // sources to receiver along x [cells]
	Off    int     // each source beside the receiver's axis, along y [cells]; 0 = 10
}

// Seen is what the shot did.
type Seen struct {
	Sent, Load, Escaped, Residual float64   // [J]
	Direct                        float64   // ∫v²/R dt at the resistor [J]
	V, I                          []float64 // at the load, by time step
	E, CB                         float64   // rms-like √∫ of |E| and c|B| at the receiver's place
	Dt                            float64
}

func (q Shot) run() (Seen, error) {
	const nx, ny, nz = 2*radAbs + 68, 2*radAbs + 44, 2*radAbs + 38
	sx, rx, my, mz := radAbs+12, radAbs+12+q.Dist, ny/2, nz/2
	off := q.Off
	if off == 0 {
		off = 10
	}
	y1, y3 := -off, off
	at := func(v float64) int { return int(math.Floor(v/radCell + 0.25)) }
	onWire := func(x, y, z float64) (dk int, ok bool) {
		if q.RL == 0 || math.Abs(x/radCell-float64(rx)) > 0.1 || math.Abs(y/radCell-float64(my)) > 0.1 {
			return 0, false
		}
		k := z/radCell - 0.5 // z edges only
		if math.Abs(k-math.Round(k)) > 0.1 {
			return 0, false
		}
		dk = at(z) - mz
		return dk, dk >= -radHalf && dk <= radHalf
	}
	f, err := em.NewFDTD(em.FDTDConfig{N: [3]int{nx, ny, nz}, D: [3]float64{radCell, radCell, radCell}, Absorber: radAbs, Ledger: true,
		Material: func(x, y, z float64) (float64, float64) {
			if dk, ok := onWire(x, y, z); ok && dk == 0 {
				return 1, 1 / (q.RL * radCell) // one cell of this conductivity is RL
			}
			return 1, 0
		},
		Conductor: func(x, y, z float64) bool { dk, ok := onWire(x, y, z); return ok && dk != 0 }})
	if err != nil {
		return Seen{}, err
	}
	pulse := func(amp, phase, delay float64) func(float64) float64 {
		return func(t float64) float64 {
			t = t/radPeriod - delay
			if t <= 0 || t >= radPulse {
				return 0
			}
			return amp * math.Pow(math.Sin(math.Pi*t/radPulse), 2) * math.Sin(2*math.Pi*t+phase)
		}
	}
	var errs []error
	src := func(c, i, j, k int, w func(float64) float64) {
		errs = append(errs, f.AddSource(em.EdgeSource{Comp: c, I: i, J: j, K: k, Current: w}))
	}
	if q.I1 != 0 {
		src(2, sx, my+y1, mz, pulse(q.I1, 0, 0))
	}
	if q.I3 != 0 { // 4 × 3 cells in the x–z plane, centred at the dipole's height
		p, m := pulse(q.I3, q.Phase*math.Pi/180, q.Delay), pulse(-q.I3, q.Phase*math.Pi/180, q.Delay)
		for k := mz - 1; k <= mz+1; k++ {
			src(2, sx+2, my+y3, k, p)
			src(2, sx-2, my+y3, k, m)
		}
		for i := sx - 2; i < sx+2; i++ {
			src(0, i, my+y3, mz+2, m)
			src(0, i, my+y3, mz-1, p)
		}
	}
	if err := errors.Join(errs...); err != nil {
		return Seen{}, err
	}
	s := Seen{Dt: f.Dt}
	n := rx + nx*(my+ny*mz)
	last := 0.0
	for f.Time() < radRun*radPeriod {
		f.Step()
		e := f.E[2][n]
		if q.RL > 0 {
			v := e * radCell
			s.V, s.I = append(s.V, v), append(s.I, v/q.RL)
			s.Direct += sq((v+last)/2) / q.RL * f.Dt
			last = v
			continue
		}
		E, B := f.FieldAt(float64(rx)*radCell, float64(my)*radCell, (float64(mz)+0.5)*radCell)
		for a := range E {
			s.E += sq(E[a]) * f.Dt
			s.CB += sq(em.SpeedOfLight*B[a]) * f.Dt
		}
	}
	s.E, s.CB = math.Sqrt(s.E), math.Sqrt(s.CB)
	l := f.Ledger()
	s.Sent, s.Load, s.Escaped, s.Residual = l.SourceWork, l.MaterialLoss, l.Absorbed, l.Residual()
	return s, nil
}

func shots(q []Shot) ([]Seen, error) {
	out, errs := make([]Seen, len(q)), make([]error, len(q))
	var wg sync.WaitGroup
	slots := make(chan struct{}, 4)
	for i := range q {
		wg.Add(1)
		go func() {
			defer wg.Done()
			slots <- struct{}{}
			out[i], errs[i] = q[i].run()
			<-slots
		}()
	}
	wg.Wait()
	return out, errors.Join(errs...)
}

// bestShift is the carrier phase of source 3 that gives the load the most
// energy, from source 1's record and source 3's at 0° and 90° (the load is
// linear, so any phase is a mix of the two).
func bestShift(v1, c, s []float64) float64 {
	a, b := 0.0, 0.0
	for i := range v1 {
		a += v1[i] * c[i]
		b += v1[i] * s[i]
	}
	return math.Atan2(b, a) * 180 / math.Pi
}

func rmsDiff(a, b, c []float64) float64 { // |a − b − c| / |a|
	x, y := 0.0, 0.0
	for i := range a {
		x += sq(a[i] - b[i] - c[i])
		y += sq(a[i])
	}
	return math.Sqrt(x / y)
}

const radFar, radNear, radNearOff = 44, 3, 3

func radiation(dir string) error {
	fmt.Println("== Field check: two radiating sources and a load, Maxwell's equations on a grid (em/fdtd.go) ==")
	fmt.Printf("  wavelength %.0f mm; source 1 an electric dipole, source 3 a current loop; receiving wire %.0f mm\n", radLambda*radCell*1e3, (2*radHalf+1)*radCell*1e3)
	const i1, i3 = 1.0, 0.35
	const nJ = 1e9

	fmt.Println("\n  A. Does what a source sends depend on the load?  (each source alone, energy in nJ)")
	loads := []float64{0, 1, 73, 1e5}
	var q []Shot
	for _, d := range [][2]int{{radFar, 10}, {radNear, radNearOff}} {
		for _, r := range loads {
			q = append(q, Shot{I1: i1, RL: r, Dist: d[0], Off: d[1]}, Shot{I3: i3, RL: r, Dist: d[0], Off: d[1]})
		}
	}
	a, err := shots(q)
	if err != nil {
		return err
	}
	var rows [][]float64
	for i := 0; i < len(a); i += 2 {
		x, y := a[i], a[i+1]
		where := map[int]string{radFar: "far (1.9 wavelengths)", radNear: "close (0.18 wavelength)"}[q[i].Dist]
		load := fmt.Sprintf("%6.0f Ω", q[i].RL)
		if q[i].RL == 0 {
			load = "no wire "
		}
		fmt.Printf("    %-23s %s  source 1 sends %.4f, load takes %.4f;  source 3 sends %.4f, load takes %.4f\n", where, load, x.Sent*nJ, x.Load*nJ, y.Sent*nJ, y.Load*nJ)
		rows = append(rows, []float64{float64(q[i].Dist), q[i].RL, x.Sent, x.Load, y.Sent, y.Load})
	}
	if err := save(dir, "radiation_load", []string{"cells", "RL", "sent1", "load1", "sent3", "load3"}, rows); err != nil {
		return err
	}

	const rl = 73.0
	one := Shot{I1: i1, RL: rl, Dist: radFar}
	cos, sin := Shot{I3: i3, RL: rl, Dist: radFar}, Shot{I3: i3, RL: rl, Dist: radFar, Phase: 90}
	b, err := shots([]Shot{one, cos, sin})
	if err != nil {
		return err
	}
	best := bestShift(b[0].V, b[1].V, b[2].V)
	both := Shot{I1: i1, I3: i3, RL: rl, Dist: radFar, Phase: best}
	quarter, against, later := both, both, both
	quarter.Phase, against.Phase, later.Delay = best+90, best+180, 3.5
	three := Shot{I3: i3, RL: rl, Dist: radFar, Phase: best}
	threeQ, threeA, threeL := three, three, three
	threeQ.Phase, threeA.Phase, threeL.Delay = best+90, best+180, 3.5
	c, err := shots([]Shot{both, quarter, against, later, three, threeQ, threeA, threeL})
	if err != nil {
		return err
	}
	fmt.Println("\n  B. Does the load receive both?  (far, 73 Ω, energy in nJ)")
	fmt.Println("                                        sent     load    escaped   sum of the two loads alone   V(both) − V1 − V3")
	fmt.Printf("    source 1 alone                    %7.4f  %7.4f  %7.4f\n", b[0].Sent*nJ, b[0].Load*nJ, b[0].Escaped*nJ)
	fmt.Printf("    source 3 alone                    %7.4f  %7.4f  %7.4f\n", c[4].Sent*nJ, c[4].Load*nJ, c[4].Escaped*nJ)
	for i, n := range []string{"both, in step", "both, a quarter cycle apart", "both, half a cycle apart", "both, one after the other"} {
		x, y := c[i], c[4+i]
		fmt.Printf("    %-32s  %7.4f  %7.4f  %7.4f   %7.4f                      %.0e   (source 3 alone sends %.4f)\n", n, x.Sent*nJ, x.Load*nJ, x.Escaped*nJ, (b[0].Load+y.Load)*nJ, rmsDiff(x.V, b[0].V, y.V), y.Sent*nJ)
	}
	fmt.Printf("    energy ledger residual ≤ %.0e of the energy sent; ∫v²/R at the resistor against the solver's heat %.1e\n",
		math.Abs(c[0].Residual)/c[0].Sent, math.Abs(c[0].Direct/c[0].Load-1))
	pk := func(v []float64) float64 {
		m := 0.0
		for _, x := range v {
			m = math.Max(m, math.Abs(x))
		}
		return m
	}

	fmt.Println("\n  C. Before and at the load, both sources in step")
	d, err := shots([]Shot{{I1: i1, Dist: radNear, Off: radNearOff}, {I3: i3, Phase: 90, Dist: radNear, Off: radNearOff}, {I1: i1, I3: i3, Phase: 90, Dist: radNear, Off: radNearOff},
		{I1: i1, RL: 5, Dist: radFar}, {I3: i3, Phase: best, RL: 5, Dist: radFar}, {I1: i1, I3: i3, Phase: best, RL: 5, Dist: radFar},
		{I1: i1, RL: 1000, Dist: radFar}, {I3: i3, Phase: best, RL: 1000, Dist: radFar}, {I1: i1, I3: i3, Phase: best, RL: 1000, Dist: radFar}})
	if err != nil {
		return err
	}
	u := func(s Seen) float64 { return sq(s.E) + sq(s.CB) }
	fmt.Println("    close to the sources, no load there (time-rms field over the pulse, source 1 alone: E = 1):")
	for i, n := range []string{"source 1", "source 3", "both"} {
		fmt.Printf("      %-9s E %.3f, cB %.3f, E/cB %.2f, field energy there %.3f\n", n, d[i].E/d[0].E, d[i].CB/d[0].E, d[i].E/d[i].CB, u(d[i])/u(d[0]))
	}
	fmt.Println("    in the load (peak values):")
	show := func(r float64, x, y, z Seen) {
		fmt.Printf("      %4.0f Ω:  source 1 %.3f V, %.3f mA;  source 3 %.3f V, %.3f mA;  both %.3f V, %.3f mA  (V/I = %.0f Ω each time)\n",
			r, pk(x.V), pk(x.I)*1e3, pk(y.V), pk(y.I)*1e3, pk(z.V), pk(z.I)*1e3, pk(z.V)/pk(z.I))
	}
	show(5, d[3], d[4], d[5])
	show(rl, b[0], c[4], c[0])
	show(1000, d[6], d[7], d[8])

	rows = nil
	for i := range c[0].V {
		rows = append(rows, []float64{float64(i+1) * c[0].Dt / radPeriod, b[0].V[i], c[4].V[i], c[0].V[i], c[2].V[i]})
	}
	return save(dir, "radiation_wave", []string{"t", "v1", "v3", "both", "against"}, rows)
}
