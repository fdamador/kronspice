// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"encoding/json"
	"fmt"
	"io"
	"math"
	"math/cmplx"
	"strings"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
	"github.com/fdamador/kronspice/netlist"
)

// Three Tesla coils, 120° apart in place and in phase, rectified so that they
// hold the hull at a steady charge q; q and the assumed magnetic charge q_m
// (thrust.go, dyon.go; HYPOTHETICAL, H2) are pushed by the Earth's and the
// Sun's fields (user, 2026-12-23). A study beside the one-column design.
// No tether and no gas thrust, at the user's wish.
//
// The coils are parallel windings inside one hull, so they are coupled lines.
// Potential coefficients per metre of cylinders of radius a, at b from the axis
// of a grounded cylinder of radius R (method of images):
//
//	P_s = ln((R² − b²)/(R·a))/2πε0,  P_m = ln(b·D'/(R·D))/2πε0
//
// with D the distance between two axes and D' that to the other's image at
// R²/b. The magnetic coupling of long thin solenoids is far smaller (MagK) and
// left out. A ring of three has a common mode (P_s + 2P_m) and two modes of zero
// sum (P_s − P_m), among them the one with phases 120° apart. The difference
// mode of any two coils has zero sum too: the same frequency.
//
// Each top feeds a rectifier to an emitter that lets one sign of charge leave
// the ship; without that, no charge moved inside can give the hull any.
//
// Declared: b = 2.5 m, the present coil's size, wire and Q, 20 kW in all, a
// hull spheroid 12 m across and 6 m high, 10 t.

const (
	tcCoils  = 3
	tcRing   = 2.5  // coils from the ship's axis [m]
	tcTurns  = 1139 // as the present column, evenly wound
	tcPower  = 20e3 // into the coils, together [W]
	tcFootC  = 702.2e-9 / 3
	tcBleed  = 10e3 // direct-current path across the quartz [Ω]
	tcTest   = 10e6 // the hard test's leak [Ω]
	tcDiode  = 1e4  // rectifier, conducting [Ω]
	tcBlock  = 1e-13
	airSigma = 2e-14 // sea-level air, both signs [S/m]
)

// ThreeCoils is the ring; N ladder sections a coil.
type ThreeCoils struct {
	TeslaColumn
	Ring float64
	N    int
}

// DefaultThreeCoils stands in the drawn hull.
func DefaultThreeCoils() ThreeCoils {
	t := DefaultTeslaColumn()
	t.Hull, t.Turns = wideHull, tcTurns
	return ThreeCoils{TeslaColumn: t, Ring: tcRing, N: 8}
}

// Potential returns P_s and P_m [V·m/C].
func (t ThreeCoils) Potential() (ps, pm float64) {
	k := 1 / (2 * math.Pi * pcEps0)
	r, b := t.Hull, t.Ring
	im := r * r / b
	d := b * math.Sqrt(3)
	di := math.Sqrt(b*b + im*im + b*im)
	return k * math.Log((r*r-b*b)/(r*t.A)), k * math.Log(b*di/(r*d))
}

// MagK is the magnetic coupling of two of the coils: poles of long solenoids at
// a distance d, k = A·(1/d − 1/√(d² + ℓ²))/(2πℓ).
func (t ThreeCoils) MagK() float64 {
	d := t.Ring * math.Sqrt(3)
	return t.A * t.A / (2 * t.Len) * (1/d - 1/math.Hypot(d, t.Len))
}

// indL is the inductance per metre [H/m]: the winding's own.
func (t ThreeCoils) indL() float64 {
	n := t.Turns / t.Len
	return pcMu0 * n * n * math.Pi * t.A * t.A
}

// Mode returns the quarter-wave frequency and the impedance for a potential
// coefficient p: C = 1/p per metre.
func (t ThreeCoils) Mode(p float64) (f, z float64) {
	l := t.indL()
	return math.Sqrt(p/l) / (4 * t.Len), math.Sqrt(l * p)
}

// Work is the working (zero-sum) mode; ladder is the frequency of its ladder.
func (t ThreeCoils) Work() (f, z, ladder float64) {
	ps, pm := t.Potential()
	f, z = t.Mode(ps - pm)
	x := math.Pi / (4 * float64(t.N))
	return f, z, f * math.Sin(x) / x
}

// Top is the peak voltage at an open top for the power p lost in one coil:
// P = V²·π/(8·Q·Z0).
func (t ThreeCoils) Top(p float64) float64 {
	_, z, _ := t.Work()
	return math.Sqrt(8 * p * t.Q * z / math.Pi)
}

// coils writes the coupled ladders: nodes c{k}n{j}, j = 0 the foot, hull node h.
func (t ThreeCoils) coils(b *strings.Builder) {
	ps, pm := t.Potential()
	dx := t.Len / float64(t.N)
	// inverse of the matrix with ps on and pm off the diagonal
	det := (ps - pm) * (ps + 2*pm)
	cm := pm / det
	cg := (ps+pm)/det - 2*cm
	f, _, _ := t.Work()
	l := t.indL() * dx
	r := 2 * math.Pi * f * l / t.Q
	for k := range tcCoils {
		for j := 1; j <= t.N; j++ {
			fmt.Fprintf(b, "L%d_%d c%dn%d x%d_%d %.9g\nR%d_%d x%d_%d c%dn%d %.9g\n", k, j, k, j-1, k, j, l, k, j, k, j, k, j, r)
			w := dx
			if j == t.N {
				w /= 2
			}
			fmt.Fprintf(b, "CG%d_%d c%dn%d h %.9g\n", k, j, k, j, cg*w)
			m := (k + 1) % tcCoils
			fmt.Fprintf(b, "CM%d_%d c%dn%d c%dn%d %.9g\n", k, j, k, j, m, j, cm*w)
		}
	}
}

// Stage is a stretch of the run: what the three primaries do from At on.
type Stage struct {
	Name  string
	At    float64    // [s]
	Phase [3]float64 // [°], lag
	On    [3]bool
}

// tcStages: all three; one lost, the others untouched; the two shifted to 180°;
// a second lost.
func tcStages() []Stage {
	return []Stage{
		{"three coils, 120° apart", 0, [3]float64{0, 120, 240}, [3]bool{true, true, true}},
		{"one coil lost, nothing else changed", 6e-3, [3]float64{0, 120, 240}, [3]bool{true, true, false}},
		{"the two left shifted to 180°", 12e-3, [3]float64{0, 180, 240}, [3]bool{true, true, false}},
		{"one coil left", 18e-3, [3]float64{0, 180, 240}, [3]bool{true, false, false}},
	}
}

const tcStop = 24e-3

// ThreeRun is the transient; volts are the hull's against the outside.
type ThreeRun struct {
	T, Hull []float64
	Tops    [3][]float64 // against the hull
	Emit    []float64    // current through the emitter [A]
	Book    float64      // integration mismatch over energy in
	EMF, F  float64
}

// Twin is the same circuit in kronspice, for a short stretch: the sharp
// rectifiers make its Newton cut the step far below what the wave needs.
func (t ThreeCoils) Twin(ship Ship, leak float64, stages []Stage, stop float64, rectify bool) (*ThreeRun, error) {
	_, _, f := t.Work()
	emf, _ := t.drive()
	per := 1 / f
	var b strings.Builder
	fmt.Fprintf(&b, "* three Tesla coils charging the hull\n")
	t.coils(&b)
	for k := range tcCoils {
		fmt.Fprintf(&b, "CF%d f%d h %.9g\nRF%d f%d h %.9g\n", k, k, tcFootC, k, k, tcBleed)
		// a sine that starts and stops: sources in series, each switched on by its
		// delay and cancelled by its opposite on the same whole cycle
		var src []string
		add := func(at, lag, amp float64) {
			n := math.Ceil(at/per - 1e-9)
			src = append(src, fmt.Sprintf("SIN(0 %.9g %.12g %.12g)", amp, f, (n+lag/360)*per))
		}
		on, lag := false, 0.
		for _, s := range stages {
			if on && (!s.On[k] || s.Phase[k] != lag) {
				add(s.At, lag, -emf)
				on = false
			}
			if s.On[k] && !on {
				add(s.At, s.Phase[k], emf)
				on, lag = true, s.Phase[k]
			}
		}
		prev := fmt.Sprintf("f%d", k)
		for i, s := range src {
			next := fmt.Sprintf("c%dn0", k)
			if i < len(src)-1 {
				next = fmt.Sprintf("s%d_%d", k, i)
			}
			fmt.Fprintf(&b, "V%d_%d %s %s %s\n", k, i, next, prev, s)
			prev = next
		}
		if rectify {
			// top above the outside: positive charge leaves, the hull goes negative
			fmt.Fprintf(&b, "BD%d c%dn%d e I=pwl(V(c%dn%d,e), -1, %.9g, 0, 0, 1, %.9g)\n", k, k, t.N, k, t.N, -tcBlock, 1./tcDiode)
		}
	}
	if rectify {
		fmt.Fprintf(&b, "VE e 0 0\n")
	}
	fmt.Fprintf(&b, "CH h 0 %.9g\nRLK h 0 %.9g\n.tran %.9g %.9g 0 %.9g uic\n.end\n", 4*math.Pi*pcEps0*ship.capLength(), leak, per/20, stop, per/60)
	d, err := netlist.ParseString(b.String())
	if err != nil {
		return nil, err
	}
	c, err := circuit.FromDeck(d)
	if err != nil {
		return nil, err
	}
	w, err := analysis.Tran(c, analysis.TranSpec{Step: per / 20, Stop: stop, MaxStep: per / 60, UIC: true}, analysis.TranOptions{})
	if err != nil {
		return nil, err
	}
	r := &ThreeRun{T: w.Time, EMF: emf, F: f}
	var ok bool
	if r.Hull, ok = w.NodeVoltage("h"); !ok {
		return nil, fmt.Errorf("three coils: no hull voltage")
	}
	for k := range tcCoils {
		v, _ := w.NodeVoltage(fmt.Sprintf("c%dn%d", k, t.N))
		r.Tops[k] = make([]float64, len(v))
		for i := range v {
			r.Tops[k][i] = v[i] - r.Hull[i]
		}
	}
	if rectify {
		r.Emit, _ = w.ElementCurrent("ve")
	}
	r.Book = math.Abs(w.Ledger.IntegrationMismatch) / w.Ledger.EnergyIn
	return r, nil
}

// drive returns the EMF and the resistance of one primary's coil foot.
func (t ThreeCoils) drive() (emf, r float64) {
	_, z, _ := t.Work()
	r = math.Pi * z / (4 * t.Q)
	return math.Sqrt(2 * tcPower / tcCoils * r), r
}

// Run charges the hull through leak [Ω], from rest: the trapezoidal rule at 100
// steps a cycle, with one inverse kept for each of the rectifiers' eight states.
func (t ThreeCoils) Run(ship Ship, leak float64, stages []Stage, stop float64, rectify bool) (*ThreeRun, error) {
	return t.run(ship, leak, stages, stop, rectify, 100)
}

func (t ThreeCoils) run(ship Ship, leak float64, stages []Stage, stop float64, rectify bool, per int) (*ThreeRun, error) {
	ps, pm := t.Potential()
	fw, _, f := t.Work()
	emf, _ := t.drive()
	dt := 1 / (f * float64(per))
	n := tcCoils*(t.N+1) + 1
	node := func(k, j int) int { return k*(t.N+1) + j } // j = 0: above the quartz
	hull := n - 1
	dx := t.Len / float64(t.N)
	det := (ps - pm) * (ps + 2*pm)
	cm, cg := pm/det, (ps+pm)/det-2*pm/det
	l := t.indL() * dx
	r := 2 * math.Pi * fw * l / t.Q
	type capac struct {
		a, b    int // b = −1: outside
		c, v, i float64
	}
	var cs []capac
	type wind struct {
		a, b, k int // k ≥ 0: carries that primary's EMF
		v, i    float64
	}
	var ws []wind
	for k := range tcCoils {
		cs = append(cs, capac{a: node(k, 0), b: hull, c: tcFootC})
		for j := 1; j <= t.N; j++ {
			w := dx
			if j == t.N {
				w /= 2
			}
			cs = append(cs, capac{a: node(k, j), b: hull, c: cg * w}, capac{a: node(k, j), b: node((k+1)%tcCoils, j), c: cm * w})
			e := -1
			if j == 1 {
				e = k
			}
			ws = append(ws, wind{a: node(k, j-1), b: node(k, j), k: e})
		}
	}
	cs = append(cs, capac{a: hull, b: -1, c: 4 * math.Pi * pcEps0 * ship.capLength()})
	gl := 1 / (2*l/dt + r)

	var inv [8][][]float64
	for st := range inv {
		m := make([][]float64, n)
		id := make([][]float64, n)
		for i := range m {
			m[i], id[i] = make([]float64, n), make([]float64, n)
			id[i][i] = 1
		}
		stamp := func(a, b int, g float64) {
			m[a][a] += g
			if b >= 0 {
				m[b][b] += g
				m[a][b] -= g
				m[b][a] -= g
			}
		}
		for _, c := range cs {
			stamp(c.a, c.b, 2*c.c/dt)
		}
		for _, w := range ws {
			stamp(w.a, w.b, gl)
		}
		stamp(hull, -1, 1/leak)
		for k := range tcCoils {
			stamp(node(k, 0), hull, 1/tcBleed)
			if rectify {
				g := tcBlock
				if st>>k&1 == 1 {
					g = 1. / tcDiode
				}
				stamp(node(k, t.N), -1, g)
			}
		}
		if err := gauss(m, id); err != nil {
			return nil, err
		}
		inv[st] = id
	}

	out := &ThreeRun{EMF: emf, F: f}
	v, x, rhs := make([]float64, n), make([]float64, n), make([]float64, n)
	var e, e1 [3]float64
	state := 0
	in, loss := 0., 0.
	pIn, pLoss := 0., 0.
	steps := int(stop / dt)
	for q := 1; q <= steps; q++ {
		now := float64(q) * dt
		for k := range e1 {
			e1[k] = 0
			for i := len(stages) - 1; i >= 0; i-- {
				// each stage starts on a whole cycle, each coil at its own zero
				if a := (math.Ceil(stages[i].At*f-1e-9) + stages[i].Phase[k]/360) / f; now >= a {
					if stages[i].On[k] {
						e1[k] = emf * math.Sin(2*math.Pi*f*(now-a))
					}
					break
				}
			}
		}
		clear(rhs)
		put := func(a, b int, i float64) {
			rhs[a] += i
			if b >= 0 {
				rhs[b] -= i
			}
		}
		for _, c := range cs {
			put(c.a, c.b, 2*c.c/dt*c.v+c.i)
		}
		hist := func(w wind) float64 {
			o, p := 0., 0.
			if w.k >= 0 {
				o, p = e[w.k], e1[w.k]
			}
			return gl * (w.v + o + p + (2*l/dt-r)*w.i)
		}
		for _, w := range ws {
			put(w.b, w.a, hist(w))
		}
		for try := 0; ; try++ {
			for i, row := range inv[state] {
				s := 0.
				for j, g := range row {
					s += g * rhs[j]
				}
				x[i] = s
			}
			want := 0
			if rectify {
				for k := range tcCoils {
					if x[node(k, t.N)] > 0 {
						want |= 1 << k
					}
				}
			}
			if want == state {
				break
			}
			if try > 8 {
				return nil, fmt.Errorf("three coils: rectifiers do not settle")
			}
			state = want
		}
		copy(v, x)
		for i := range cs {
			c := &cs[i]
			u := v[c.a]
			if c.b >= 0 {
				u -= v[c.b]
			}
			c.i = 2*c.c/dt*(u-c.v) - c.i
			c.v = u
		}
		p, d := 0., v[hull]*v[hull]/leak
		for i := range ws {
			w := &ws[i]
			u := v[w.a] - v[w.b]
			w.i = hist(*w) + gl*u
			w.v = u
			if w.k >= 0 {
				p += e1[w.k] * w.i
			}
			d += r * w.i * w.i
		}
		em := 0.
		for k := range tcCoils {
			b := v[node(k, 0)] - v[hull]
			d += b * b / tcBleed
			if rectify {
				g := tcBlock
				if state>>k&1 == 1 {
					g = 1. / tcDiode
				}
				u := v[node(k, t.N)]
				em += g * u
				d += g * u * u
			}
		}
		in, loss = in+dt/2*(p+pIn), loss+dt/2*(d+pLoss)
		pIn, pLoss = p, d
		e = e1
		out.T, out.Hull, out.Emit = append(out.T, now), append(out.Hull, v[hull]), append(out.Emit, em)
		for k := range tcCoils {
			out.Tops[k] = append(out.Tops[k], v[node(k, t.N)]-v[hull])
		}
	}
	store := 0.
	for _, c := range cs {
		store += c.c * c.v * c.v / 2
	}
	for _, w := range ws {
		store += l * w.i * w.i / 2
	}
	out.Book = math.Abs(in-loss-store) / in
	return out, nil
}

// gauss turns b into a⁻¹·b, with partial pivoting.
func gauss(a, b [][]float64) error {
	n := len(a)
	for c := range n {
		p := c
		for i := c + 1; i < n; i++ {
			if math.Abs(a[i][c]) > math.Abs(a[p][c]) {
				p = i
			}
		}
		if a[p][c] == 0 {
			return fmt.Errorf("singular matrix")
		}
		a[c], a[p], b[c], b[p] = a[p], a[c], b[p], b[c]
		for i := range n {
			if i == c || a[i][c] == 0 {
				continue
			}
			g := a[i][c] / a[c][c]
			for j := c; j < n; j++ {
				a[i][j] -= g * a[c][j]
			}
			for j := range n {
				b[i][j] -= g * b[c][j]
			}
		}
	}
	for i := range n {
		for j := range n {
			b[i][j] /= a[i][i]
		}
	}
	return nil
}

// Window averages the hull and takes the coils' peaks over the n cycles before t.
func (r *ThreeRun) Window(t float64, n int) (mean, ripple float64, tops [3]float64) {
	lo, hi, sum, dt := math.Inf(1), math.Inf(-1), 0., 0.
	for i := 1; i < len(r.T); i++ {
		if r.T[i] > t || r.T[i] < t-float64(n)/r.F {
			continue
		}
		h := r.T[i] - r.T[i-1]
		sum, dt = sum+h*r.Hull[i], dt+h
		lo, hi = math.Min(lo, r.Hull[i]), math.Max(hi, r.Hull[i])
		for k := range tops {
			tops[k] = math.Max(tops[k], math.Abs(r.Tops[k][i]))
		}
	}
	return sum / dt, hi - lo, tops
}

// GlobeFlow is E×B with a matched globe on every top instead of the rectifiers:
// the mean flow half way up and its swing for the drive amplitudes given, scaled
// to 20 kW (kronspice .ac).
func (t ThreeCoils) GlobeFlow(drive [3]complex128) (mean, swing float64, err error) {
	_, z, f := t.Work()
	var b strings.Builder
	fmt.Fprintf(&b, "* three coils into globes\n")
	t.coils(&b)
	for k := range tcCoils {
		m, p := cmplx.Polar(drive[k])
		fmt.Fprintf(&b, "V%d c%dn0 h DC 0 AC %.9g %.9g\nRT%d c%dn%d h %.9g\n", k, k, m, p*180/math.Pi, k, k, t.N, z)
	}
	fmt.Fprintf(&b, "RH h 0 1\n.ac lin 1 %.9g %.9g\n.end\n", f, f)
	d, err := netlist.ParseString(b.String())
	if err != nil {
		return 0, 0, err
	}
	c, err := circuit.FromDeck(d)
	if err != nil {
		return 0, 0, err
	}
	w, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 1, FStart: f, FStop: f}, analysis.Options{})
	if err != nil {
		return 0, 0, err
	}
	var s2 complex128
	for k := range tcCoils {
		v, ok := w.NodeVoltage(fmt.Sprintf("c%dn%d", k, t.N/2))
		i, ok2 := w.ElementCurrent(fmt.Sprintf("r%d_%d", k, t.N/2))
		if !ok || !ok2 {
			return 0, 0, fmt.Errorf("globe flow: missing result")
		}
		mean += real(v[0]*cmplx.Conj(i[0])) / 2
		s2 += v[0] * i[0] / 2
	}
	return tcPower, cmplx.Abs(s2) / mean * tcPower, nil
}

// PlasmaCase is the plasma round the hull; a hull of the attracted sign draws
// Flux [A/m²] of particles of mass M that arrive with the energy E0 [eV].
type PlasmaCase struct {
	Name        string
	Flux, M, E0 float64
	Ram         bool // a beam, collected on πr² instead of 4πr²
}

func plasmaCases() []PlasmaCase {
	const mp, me = 1.67262192e-27, 9.1093837e-31
	th := func(n, t float64) float64 { return n * qe * math.Sqrt(t*qe/(2*math.Pi*me)) }
	return []PlasmaCase{
		{"low orbit, hull negative (O+ ions)", 5e11 * qe * 7700, 16 * mp, 0.5 * 16 * mp * 7700 * 7700 / qe, true},
		{"low orbit, hull positive (electrons)", th(5e11, 0.1), me, 0.1, false},
		{"solar wind, hull negative (protons)", 5e6 * qe * 4e5, mp, 0.5 * mp * 4e5 * 4e5 / qe, true},
		{"solar wind, hull positive (electrons)", th(5e6, 10), me, 10, false},
	}
}

// Leak is the current onto a sphere of radius a at v volts: the smaller of the
// orbital-motion limit, area·j·(1 + V/E0) (Mott-Smith & Langmuir 1926), and the
// space-charge limit, the sheath whose edge gathers what the sheath can carry
// (Langmuir & Blodgett 1924, integrated here). Secondary electrons are left out.
func (p PlasmaCase) Leak(a, v float64) float64 {
	area := 4 * math.Pi
	if p.Ram {
		area = math.Pi
	}
	oml := area * a * a * p.Flux * (1 + v/p.E0)
	// V rises from 0 at the edge s inward: V'' + 2V'/r = I/(4πε0·r²·√(2eV/M))
	volts := func(s float64) float64 {
		g := area * s * s * p.Flux / (4 * math.Pi * pcEps0 * math.Sqrt(2*qe/p.M))
		// u = ln(s/r): V_uu − V_u = g/√V, from the planar start V = (9g/4)^(2/3)·u^(4/3)
		u := 1e-4
		x := math.Pow(9*g/4, 2./3) * math.Pow(u, 4./3)
		y := 4. / 3 * x / u
		end := math.Log(s / a)
		n := 4000
		for i := range n {
			// steps even in ln u
			h := math.Pow(end/1e-4, float64(i+1)/float64(n))*1e-4 - u
			f := func(x, y float64) (float64, float64) { return y, y + g/math.Sqrt(x) }
			a1, b1 := f(x, y)
			a2, b2 := f(x+h/2*a1, y+h/2*b1)
			a3, b3 := f(x+h/2*a2, y+h/2*b2)
			a4, b4 := f(x+h*a3, y+h*b3)
			x += h / 6 * (a1 + 2*a2 + 2*a3 + a4)
			y += h / 6 * (b1 + 2*b2 + 2*b3 + b4)
			u += h
		}
		return x
	}
	lo, hi := a*1.001, a*1e5
	for range 60 {
		m := math.Sqrt(lo * hi)
		if volts(m) < v {
			lo = m
		} else {
			hi = m
		}
	}
	return math.Min(oml, area*lo*lo*p.Flux)
}

// Hold is the voltage that power w keeps up against the leak.
func (p PlasmaCase) Hold(a, w float64) float64 {
	lo, hi := 1., 1e8
	for range 40 {
		m := math.Sqrt(lo * hi)
		if m*p.Leak(a, m) < w {
			lo = m
		} else {
			hi = m
		}
	}
	return lo
}

// tcShip is the 12 m hull at v volts with the earlier study's magnet.
func tcShip(v float64) Ship {
	s := DefaultShip
	s.A, s.B, s.V = 6, 3, v
	return s
}

// FieldPlace is a place with its fields [V/m], [T]; z up.
type FieldPlace struct {
	Name string
	E, B [3]float64
	V    [3]float64
}

func fieldPlaces() []FieldPlace {
	return []FieldPlace{
		{"ground, equator", EarthE, [3]float64{0, 30e-6, 0}, [3]float64{}},
		{"ground, 60° dip", EarthE, EarthB, [3]float64{}},
		{"ground, magnetic pole", EarthE, [3]float64{0, 0, -60e-6}, [3]float64{}},
		{"Sun's fields at 1 AU", [3]float64{0, 0, solarWindE}, [3]float64{0, solarWindB, 0}, [3]float64{}},
	}
}

func writeThreeCoils(out io.Writer) error { return threeCoilsReport(out, nil) }

func writeThreeCoilsJSON(out io.Writer) error {
	doc := map[string]any{}
	if err := threeCoilsReport(io.Discard, doc); err != nil {
		return err
	}
	return json.NewEncoder(out).Encode(doc)
}

func threeCoilsReport(out io.Writer, doc map[string]any) error {
	pf := func(f string, a ...any) { fmt.Fprintf(out, f, a...) }
	t := DefaultThreeCoils()
	ps, pm := t.Potential()
	fc, _ := t.Mode(ps + 2*pm)
	f1, _ := t.Mode(ps)
	f, z, _ := t.Work()
	pf("Three Tesla coils charging the hull (q_m is HYPOTHETICAL: no magnetic charge has been observed)\n\n")
	pf("1. The coils: %.0f turns, %.0f m tall, %.2f m across, %.1f m from the axis (%.2f m apart)\n", t.Turns, t.Len, 2*t.A, t.Ring, t.Ring*math.Sqrt(3))
	pf("  coupling: electric %.3g, magnetic %.2g (left out); resonance %.2g wide (1/Q)\n", pm/ps, t.MagK(), 1/t.Q)
	pf("  one coil alone %.2f kHz; three in step %.2f kHz; three 120° apart, or any two 180° apart, %.2f kHz, %.4g Ω\n", f1/1e3, fc/1e3, f/1e3, z)
	top := t.Top(tcPower / tcCoils)
	pf("  %.0f kW shared: %.4g kV at each top; 1 MV would take %.4g kW\n\n", tcPower/1e3, top/1e3, tcPower/1e3*math.Pow(1e6/top, 2))

	pf("2. E×B with a globe on each coil (all the power taken at the top), 20 kW in all\n")
	ph := func(d float64) complex128 { return cmplx.Rect(1, -d*math.Pi/180) }
	for _, c := range []struct {
		n string
		d [3]complex128
	}{{"three, 120° apart", [3]complex128{1, ph(120), ph(240)}}, {"three in step", [3]complex128{1, 1, 1}},
		{"two left at 120°", [3]complex128{1, ph(120), 0}}, {"two left at 90°", [3]complex128{1, ph(90), 0}}, {"two left at 180°", [3]complex128{1, ph(180), 0}}} {
		m, s, err := t.GlobeFlow(c.d)
		if err != nil {
			return err
		}
		pf("  %-20s %+6.2f to %+6.2f kW, mean %.0f\n", c.n, (m-s)/1e3, (m+s)/1e3, m/1e3)
	}

	ship := tcShip(-top)
	ch := 4 * math.Pi * pcEps0 * ship.capLength()
	pf("\n3. Rectified, from rest: hull %.4g pF; hard test, a leak of %.0f MΩ\n", ch*1e12, tcTest/1e6)
	st := tcStages()
	run, err := t.Run(ship, tcTest, st, tcStop, true)
	if err != nil {
		return err
	}
	var hold float64
	for i, s := range st {
		end := tcStop
		if i+1 < len(st) {
			end = st[i+1].At
		}
		m, rp, tp := run.Window(end, 20)
		if i == 0 {
			hold = m
		}
		pf("  %-38s hull %7.1f kV (%3.0f %%), ripple %.2g kV; tops %.0f, %.0f, %.0f kV; charge %.3g mC, leak %.3g mA\n", s.Name, m/1e3, 100*m/hold, rp/1e3, tp[0]/1e3, tp[1]/1e3, tp[2]/1e3, m*ch*1e3, -m/tcTest*1e3)
	}
	pf("  theory without load: %.0f %%, %.0f %%, 100 %%, %.0f %% of %.1f kV; energy books %.1e\n", 100., 100*math.Sqrt(7)/3, 200./3, top/1e3, run.Book)
	un, err := t.Run(ship, tcTest, st[:1], 6e-3, false)
	if err != nil {
		return err
	}
	mu, ru, tu := un.Window(6e-3, 20)
	pf("  without the rectifiers: tops at %.0f kV, hull %.2g V on average, swing %.2g V: no charge\n", tu[0]/1e3, mu, ru)

	// in air almost nothing leaks: the hull rides at the coils' peak
	tau := pcEps0 / airSigma
	air, err := t.Run(ship, tau/ch, st[:1], 12e-3, true)
	if err != nil {
		return err
	}
	hold, _, _ = air.Window(12e-3, 20)
	ship.V = hold
	q := math.Abs(hold) * ch
	pf("\n4. Holding the charge: hull at %.0f kV with only the air's leak, q = %.3g mC, field at the rim %.3g kV/m (air breaks down near 3000)\n", math.Abs(hold)/1e3, q*1e3, ship.RimField()/1e3)
	pf("  sea-level air: %.2g µA, %.2g W; with all coils off it halves in %.0f s\n", q/tau*1e6, q/tau*math.Abs(hold), tau*math.Ln2)
	a := ship.capLength()
	for _, p := range plasmaCases() {
		i := p.Leak(a, math.Abs(hold))
		pf("  %-38s %.3g A, %.3g kW; 20 kW holds %.3g kV\n", p.Name, i, i*math.Abs(hold)/1e3, p.Hold(a, 20e3)/1e3)
	}

	qmax := 3e6 * 4 * math.Pi * pcEps0 * ship.A * ship.B
	hy := em.Hypothetical{MagneticCharge: true}
	w := ship.Mass * gravity
	qm := ship.Qm()
	norm := func(v [3]float64) float64 { return math.Sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]) }
	pf("\n5. The push on a %.0f t ship (weight %.4g N); q from part 4, q_m = %.3g Wb assumed\n", ship.Mass/1e3, w, mu0*math.Abs(qm))
	var rows []map[string]any
	for _, p := range fieldPlaces() {
		fe, _, _ := OnShip(hy, -q, 0, p.V, p.E, p.B)
		fm, _, err := OnShip(hy, 0, qm, p.V, p.E, p.B)
		if err != nil {
			return err
		}
		pf("  %-22s q: up %.3g N; q_m: up %.3g N, sideways %.3g N\n", p.Name, fe[2], fm[2], math.Hypot(fm[0], fm[1]))
		rows = append(rows, map[string]any{"name": p.Name, "q": norm(fe), "qm": norm(fm), "qup": fe[2], "qmup": fm[2]})
	}
	pf("  to hover: q = %.3g C at 100 V/m (%.2g times), or q_m = %.4g Wb at 50 µT and 60° dip (%.0f times), %.4g Wb at the pole (%.0f times)\n",
		w/100, w/100/q, mu0*w/-EarthB[2], w/-EarthB[2]/math.Abs(qm), mu0*w/60e-6, w/60e-6/math.Abs(qm))
	pf("  the most charge smooth air allows on this hull: %.3g mC at %.3g MV, lifted by %.2g N\n", qmax*1e3, qmax/ch/1e6, qmax*100)
	pf("  the ground pulls the charge down by its image, q²/(16πε0h²): %.2g N at 10 m; the fair-weather field wins above %.0f m\n", q*q/(16*math.Pi*pcEps0*100), math.Sqrt(q/(16*math.Pi*pcEps0*100)))
	fs := math.Abs(qm) * solarWindB
	pf("  in the Sun's field q_m gives %.2g m/s², %.3g m/s in a year if the field never turned; the Sun's gravity pulls %.3g N\n", fs/ship.Mass, fs/ship.Mass*3.156e7, SunPull(ship.Mass))
	pf("  standard (both poles, q_m = 0): only the q column; Earth's field turns the magnet with up to %.0f N·m\n", ship.Coil.Moment()*50e-6)

	if doc != nil {
		var tt, hh []float64
		var tp [3][]float64
		last, pk := 0., [3]float64{}
		sum, dt := 0., 0.
		for i := 1; i < len(run.T); i++ {
			h := run.T[i] - run.T[i-1]
			sum, dt = sum+h*run.Hull[i], dt+h
			for k := range pk {
				pk[k] = math.Max(pk[k], math.Abs(run.Tops[k][i]))
			}
			if run.T[i] >= last+4/run.F {
				tt, hh = append(tt, run.T[i]*1e3), append(hh, sum/dt/1e3)
				for k := range pk {
					tp[k] = append(tp[k], pk[k]/1e3)
				}
				last, pk, sum, dt = run.T[i], [3]float64{}, 0, 0
			}
		}
		doc["t"], doc["hull"], doc["tops"], doc["rows"], doc["weight"], doc["stages"] = tt, hh, tp, rows, w, st
	}
	return nil
}
