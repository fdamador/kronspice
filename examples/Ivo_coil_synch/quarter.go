// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"errors"
	"fmt"
	"math"
	"math/cmplx"
	"time"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
	"github.com/fdamador/kronspice/evo"
)

// The matched machine (user requirements, 2026-12-30): all three coils have
// the same resonant frequency F, and the wire of each is a quarter wave
// long. Both follow from one rule: every coil is held at its lower end and
// free at its upper end, and its wire is cut until the first resonance is F.
// Current is then largest at the held end and voltage at the free end, as in
// Tesla's US 593,138, whose quarter wave is also reckoned with the speed of
// the wave through the coil itself.
//
//	coil 1  parallel bifilar, lower end on the Tesla secondary (his "extra
//	        coil"), upper end free;
//	coil 2  lower end grounded, load from the upper end to ground;
//	coil 3  the series bifilar pair, A inside B, each fed at the lower end
//	        by its half-bridge, upper end free, equal lengths of wire.
//
// The coils carry no trimming capacitors. The Tesla secondary is a plain
// transformer winding whose leakage reactance a series capacitor cancels at
// F, so that coil 1's held end is as close to a stiff supply as coil 3's. Turns need not be whole: the wire is cut
// to length.
type Quarter struct {
	F, RL      float64
	Rb, Ro, Rp float64     // radii of B, coil 2 and coil 1; A is Nest inside B [m]
	N          int         // slices of the winding height
	N1, N2     float64     // turns of coil 1 (each strand) and coil 2
	N3         float64     // turns of coil 3's outer winding B, both strands together
	NT         float64     // turns of the Tesla secondary
	H          float64     // winding height, 0 = Height [m]
	keepNeg    bool        // keep negative branch capacitances (check of leaving them out)
	bare       int         // only this coil present (validation)
	fl, po     [][]float64 // kernels
}

// Nest is the radial step from A to B, as in the first machine.
const Nest = RB - RA

const subRings = 4 // rings per slice for the inductances

// Conductor sizes: as large as the pitch allows, up to the first machine's.
func wireOf(pitch, most float64) float64 { return math.Min(0.8*pitch, most) }

func (q *Quarter) height() float64 {
	if q.H > 0 {
		return q.H
	}
	return Height
}

// wind is one strand: a uniform helix over the full height.
type wind struct {
	r, n         float64 // radius, turns
	ohm, surface float64 // resistance per metre at F, cooled surface per metre
	corr         float64 // ln(pitch/2πa): real wires over a smooth sheet
	pair         int     // the other strand of the same bifilar coil, −1 = none
}

func (q *Quarter) turnsA() float64 { return q.N3 * q.Rb / (q.Rb - Nest) }

func acOhm(d, area, f float64) float64 { return RhoCu / area * skin(d, f) }

func (q *Quarter) winds() []wind {
	round := func(r, n, pitch, spacing, most float64, pair int) wind {
		d := wireOf(spacing, most)
		return wind{r, n, acOhm(d, math.Pi*d*d/4, q.F), math.Pi * d, math.Log(pitch / (math.Pi * d)), pair}
	}
	na, nb := q.turnsA(), q.N3
	w := Ribbon * q.height() / (2 * q.N1)
	// Both strands of coil 1 are at the same voltage and share the current:
	// one winding of 2·N1 ribbons side by side. A plane array of strips of
	// width w at spacing s adds −ln sin(πw/2s) to a smooth sheet.
	p := wind{q.Rp, q.N1, acOhm(RibbonT, w*RibbonT, q.F) / 2, 4 * w, -math.Log(math.Sin(math.Pi*Ribbon/2)) / 2, -1}
	return []wind{
		p,
		round(q.Ro, q.N2, q.height()/q.N2, q.height()/q.N2, WireO, -1),
		round((q.Rb - Nest), na/2, 2*q.height()/na, q.height()/na, WireS, 3),
		round((q.Rb - Nest), na/2, 2*q.height()/na, q.height()/na, WireS, 2),
		round(q.Rb, nb/2, 2*q.height()/nb, q.height()/nb, WireS, 5),
		round(q.Rb, nb/2, 2*q.height()/nb, q.height()/nb, WireS, 4),
	}
}

// ring is one coaxial ring of a winding band or of the can; w is the width
// of the band it stands for.
type ring struct{ r, z, w float64 }

// flux is the mutual inductance of two rings [H]; pot the potential on one
// for a charge on the other [V/C], in oil. A ring with itself is a thin
// band, whose geometric mean distance is w·e^(−3/2).
func (a ring) flux(b ring, same bool) float64 {
	if same {
		return em.Mu0 * a.r * (math.Log(8*a.r/a.w) - 0.5)
	}
	return em.MutualCircles(a.r, b.r, math.Abs(a.z-b.z))
}

func (a ring) pot(b ring, same bool) float64 {
	if same {
		return (math.Log(8*a.r/a.w) + 1.5) / (4 * math.Pi * math.Pi * em.Eps0 * EpsOil * a.r)
	}
	d := math.Hypot(a.r+b.r, a.z-b.z)
	x, y := 1.0, math.Hypot(a.r-b.r, a.z-b.z)/d // K(k) = π/(2·agm(1, k'))
	for i := 0; i < 40 && math.Abs(x-y) > 1e-15*x; i++ {
		x, y = (x+y)/2, math.Sqrt(x*y)
	}
	return 1 / (4 * math.Pi * em.Eps0 * EpsOil * d * x)
}

// can is the closed grounded metal can round the stack: CanOver times coil
// 1's radius, with coil 1's radius free above and below.
func (q *Quarter) can() []ring {
	const side, disc = 24, 12
	rc, z0, h := CanOver*q.Rp, -q.Rp, q.height()+2*q.Rp
	var c []ring
	for i := 0; i < side; i++ {
		c = append(c, ring{rc, z0 + (float64(i)+0.5)*h/side, h / side})
	}
	for i := 0; i < disc; i++ {
		r := (float64(i) + 0.5) * rc / disc
		c = append(c, ring{r, z0, rc / disc}, ring{r, z0 + h, rc / disc})
	}
	return c
}

// kernels are the flux per ampere-turn and the potential per coulomb between
// the smooth bands (radius × slice) of coil 1, coil 2, A and B, with the can
// at zero flux (its eddy currents) and zero volts. They do not depend on the
// turns, so cutting the wires reuses them.
func (q *Quarter) kernels() (fl, po [][]float64) {
	if q.fl != nil {
		return q.fl, q.po
	}
	var bands [][]ring
	h := q.height() / float64(q.N)
	for _, r := range []float64{q.Rp, q.Ro, q.Rb - Nest, q.Rb} {
		for k := 0; k < q.N; k++ {
			b := make([]ring, subRings)
			for i := range b {
				b[i] = ring{r, (float64(k) + (float64(i)+0.5)/subRings) * h, h / subRings}
			}
			bands = append(bands, b)
		}
	}
	can := q.can()
	for _, c := range can {
		bands = append(bands, []ring{c})
	}
	n, m := 4*q.N, len(bands)
	mat := func(f func(a, b ring, same bool) float64) [][]float64 {
		t := square(m)
		for i, a := range bands {
			for j := 0; j <= i; j++ {
				v := 0.0
				for x, p := range a {
					for y, r := range bands[j] {
						v += f(p, r, i == j && x == y)
					}
				}
				v /= float64(len(a) * len(bands[j]))
				t[i][j], t[j][i] = v, v
			}
		}
		for k := m - 1; k >= n; k-- { // eliminate the can
			for i := 0; i < k; i++ {
				u := t[i][k] / t[k][k]
				for j := 0; j < k; j++ {
					t[i][j] -= u * t[k][j]
				}
			}
		}
		for i := range t {
			t[i] = t[i][:n]
		}
		return t[:n]
	}
	q.fl, q.po = mat(ring.flux), mat(ring.pot)
	return q.fl, q.po
}

// band is the row of kernels that strand w's slice k lies on.
func (q *Quarter) band(w, k int) int { return []int{0, 1, 2, 2, 3, 3}[w]*q.N + k }

// induct is the inductance matrix of all sections, strand by strand.
func (q *Quarter) induct(ws []wind) [][]float64 {
	fl, _ := q.kernels()
	m := square(len(ws) * q.N)
	for i := range m {
		for j := range m {
			w, v, x, y := i/q.N, j/q.N, i%q.N, j%q.N
			ta, tb := ws[w].n/float64(q.N), ws[v].n/float64(q.N)
			m[i][j] = ta * tb * fl[q.band(w, x)][q.band(v, y)]
			if x == y && w == v {
				m[i][j] += ta * em.Mu0 * ws[w].r * ws[w].corr
			}
			if x == y && ws[w].pair == v {
				m[i][j] -= ta * em.Mu0 * ws[w].r * math.Ln2
			}
		}
	}
	return m
}

// Nodes: strand w at height k. The end of a bifilar coil's first strand is
// the start of its second. "" names the coil's own nodes only.
func (q *Quarter) node(w, k int) string {
	switch {
	case w == 0 && k == 0:
		return "sec"
	case w == 1 && k == 0:
		return "0"
	case w == 1 && k == q.N:
		return "out"
	case w == 2 && k == 0:
		return "ina"
	case w == 4 && k == 0:
		return "inb"
	case (w == 3 || w == 5) && k == 0:
		return fmt.Sprintf("w%d_%d", w-1, q.N)
	}
	return fmt.Sprintf("w%d_%d", w, k)
}

type capac struct {
	a, b string
	c    float64
}

// caps is the electrostatics of the whole stack: the potentials of all
// sections for charges on them, inverted. Wires instead of smooth sheets add
// the same logarithm as in the inductances. Each section's charge is shared
// between its two ends.
func (q *Quarter) caps() []capac {
	_, po := q.kernels()
	ws := q.winds()
	var in []int // sections present
	for i := 0; i < len(ws)*q.N; i++ {
		if q.bare == 0 || unitOf(i/q.N) == q.bare {
			in = append(in, i)
		}
	}
	p := square(len(in))
	for a, i := range in {
		for b, j := range in {
			w, v, x, y := i/q.N, j/q.N, i%q.N, j%q.N
			p[a][b] = po[q.band(w, x)][q.band(v, y)]
			one := float64(q.N) / ws[w].n / (4 * math.Pi * math.Pi * em.Eps0 * EpsOil * ws[w].r)
			if x == y && w == v {
				p[a][b] += one * ws[w].corr
			}
			if x == y && ws[w].pair == v {
				p[a][b] -= one * math.Ln2
			}
		}
	}
	c := inverse(p)
	sum := map[[2]string]float64{}
	var order [][2]string // fixed order: bit-identical runs
	add := func(a, b string, v float64) {
		if a > b {
			a, b = b, a
		}
		k := [2]string{a, b}
		if _, ok := sum[k]; !ok && a != b {
			order = append(order, k)
		}
		sum[k] += v / 2
	}
	for a, i := range in {
		w, x := i/q.N, i%q.N
		all := 0.0
		for b, j := range in {
			all += c[a][b]
			if j < i {
				add(q.node(w, x), q.node(j/q.N, j%q.N), -c[a][b])
				add(q.node(w, x+1), q.node(j/q.N, j%q.N+1), -c[a][b])
			}
		}
		add(q.node(w, x), "0", all)
		add(q.node(w, x+1), "0", all)
	}
	var out []capac
	for _, k := range order {
		if v := sum[k]; v > 0 || q.keepNeg {
			out = append(out, capac{k[0], k[1], v})
		}
	}
	return out
}

// inverse of a symmetric positive definite matrix (Gauss–Jordan).
func inverse(a [][]float64) [][]float64 {
	n := len(a)
	b := square(n)
	for i := range b {
		b[i][i] = 1
	}
	for k := 0; k < n; k++ {
		d := 1 / a[k][k]
		for j := 0; j < n; j++ {
			a[k][j] *= d
			b[k][j] *= d
		}
		for i := 0; i < n; i++ {
			if u := a[i][k]; i != k && u != 0 {
				for j := 0; j < n; j++ {
					a[i][j] -= u * a[k][j]
					b[i][j] -= u * b[k][j]
				}
			}
		}
	}
	return b
}

// unitOf is which of the three coils a strand belongs to.
func unitOf(w int) int { return []int{1, 2, 3, 3, 3, 3}[w] }

// feed is the Tesla transformer at F.
func (q *Quarter) feed() tesla { return teslaTurns(q.NT) }

// teslaTurns is newTesla for a cut wire: linear between whole turns.
func teslaTurns(n float64) tesla {
	k := int(n)
	a, b, x := newTesla(k, SecPitch), newTesla(k+1, SecPitch), n-float64(k)
	mix := func(u, v float64) float64 { return u + x*(v-u) }
	return tesla{Ls: mix(a.Ls, b.Ls), Lp: a.Lp, M: mix(a.M, b.M), Cs: mix(a.Cs, b.Cs), RsDC: mix(a.RsDC, b.RsDC), RpDC: a.RpDC}
}

// cSec is the series capacitor of the Tesla secondary [F]: it cancels the
// leakage reactance left when the bridge holds the primary's voltage.
func (q *Quarter) cSec() float64 {
	t := q.feed()
	return 1 / (sq(2*math.Pi*q.F) * (t.Ls - t.M*t.M/t.Lp))
}

// single is one coil fed with 1 V at its lower end, upper end free, the
// other two coils standing in place at zero volts and carrying no current,
// without losses. With currents i = −j·y the section equations are
//
//	(ω·L − D·C⁻¹·Dᵀ/ω)·y = e
//
// D takes node voltages to the voltage along each section, C is the
// capacitance matrix of the free nodes.
type single struct {
	l, p [][]float64 // L and D·C⁻¹·Dᵀ
	e    []float64
	in   []int // sections that start at the feed
}

func (q *Quarter) single(unit int) *single {
	ws := q.winds()
	all, cs := q.induct(ws), q.caps()
	feed := map[string]bool{"sec": unit == 1, "ina": unit == 3, "inb": unit == 3}
	id := map[string]int{}
	var sec []int
	for w := range ws {
		if unitOf(w) != unit {
			continue
		}
		for k := 0; k <= q.N; k++ {
			n := q.node(w, k)
			if _, ok := id[n]; !ok && !feed[n] && n != "0" {
				id[n] = len(id)
			}
		}
		for k := 0; k < q.N; k++ {
			sec = append(sec, w*q.N+k)
		}
	}
	c, cf := square(len(id)), make([]float64, len(id))
	for _, x := range cs {
		for _, ab := range [][2]string{{x.a, x.b}, {x.b, x.a}} {
			i, ok := id[ab[0]]
			if !ok {
				continue
			}
			c[i][i] += x.c
			if j, ok := id[ab[1]]; ok {
				c[i][j] -= x.c
			} else if feed[ab[1]] {
				cf[i] += x.c
			}
		}
	}
	ci := inverse(c)
	n := len(sec)
	s := &single{l: square(n), p: square(n), e: make([]float64, n)}
	lo, hi := make([]int, n), make([]int, n)
	for x, k := range sec {
		lo[x], hi[x] = -1, id[q.node(k/q.N, k%q.N+1)]
		a := q.node(k/q.N, k%q.N)
		if i, ok := id[a]; ok {
			lo[x] = i
		} else { // at the feed; coil 2 has the test volt in series at its grounded end
			s.e[x] = 1
			s.in = append(s.in, x)
		}
	}
	get := func(i, j int) float64 {
		if i < 0 || j < 0 {
			return 0
		}
		return ci[i][j]
	}
	for x := range sec {
		for y := range sec {
			s.l[x][y] = all[sec[x]][sec[y]]
			s.p[x][y] = get(hi[x], hi[y]) - get(hi[x], lo[y]) - get(lo[x], hi[y]) + get(lo[x], lo[y])
		}
		for j, v := range cf {
			s.e[x] -= (get(hi[x], j) - get(lo[x], j)) * v
		}
	}
	return s
}

// react is the input reactance with its sign turned: positive (capacitive)
// below the first resonance [Ω].
func (s *single) react(f float64) float64 {
	n := len(s.e)
	w := 2 * math.Pi * f
	a := make([][]float64, n)
	buf := make([]float64, n*(n+1))
	for i := range a {
		a[i] = buf[i*(n+1) : (i+1)*(n+1)]
		for j := 0; j < n; j++ {
			a[i][j] = w*s.l[i][j] - s.p[i][j]/w
		}
		a[i][n] = s.e[i]
	}
	for k := 0; k < n; k++ {
		p := k
		for i := k + 1; i < n; i++ {
			if math.Abs(a[i][k]) > math.Abs(a[p][k]) {
				p = i
			}
		}
		a[k], a[p] = a[p], a[k]
		for i := k + 1; i < n; i++ {
			u := a[i][k] / a[k][k]
			ri, rk := a[i], a[k]
			for j := k + 1; j <= n; j++ {
				ri[j] -= u * rk[j]
			}
		}
	}
	for i := n - 1; i >= 0; i-- {
		for j := i + 1; j < n; j++ {
			a[i][n] -= a[i][j] * a[j][n]
		}
		a[i][n] /= a[i][i]
	}
	y := 0.0
	for _, i := range s.in {
		y += a[i][n]
	}
	return -1 / y
}

// ownOf is the first main resonance of one coil [Hz], sought upwards from
// `from`. Coil 3 also has a weak mode in which A and B work against each
// other; it shows as a zero with a pole right behind it and is passed over.
func (q *Quarter) ownOf(u int, from float64) (float64, error) {
	x := q.single(u).react
	const step, broad = 1.05, 1.03
	lo := from
	for x(lo) < 0 {
		if lo /= 1.3; lo < q.F/1e3 {
			return 0, errMatch
		}
	}
	for lo < q.F*100 {
		hi := lo * step
		xl, xh := x(lo), x(hi)
		if xh > 0 {
			lo = hi
			continue
		}
		a, b := lo, hi
		for i := 0; i < 60 && b/a-1 > 1e-12; i++ { // Illinois false position
			m := (a*xh - b*xl) / (xh - xl)
			if v := x(m); v > 0 {
				a, xl = m, v
				xh /= 2
			} else {
				b, xh = m, v
				xl /= 2
			}
		}
		if x(b*broad) < 0 {
			return b, nil
		}
		lo = b * broad
	}
	return 0, errMatch
}

// Own is the first resonance of each coil [Hz].
func (q *Quarter) Own() (f [3]float64, err error) {
	for u := range f {
		if f[u], err = q.ownOf(u+1, q.F/20); err != nil {
			return f, err
		}
	}
	return f, nil
}

var errMatch = errors.New("the three coils cannot be brought to one frequency")

// Cut cuts the three wires so that each coil resonates at F.
func (q *Quarter) Cut() error {
	if q.F < MinFreq {
		return errTooLow
	}
	// The other coils' turns hardly change a coil's own resonance, so each is
	// one secant search in the logarithms, repeated until all stand still.
	if q.N1 == 0 {
		l := q.Lambda4() / (2 * math.Pi)
		q.N1, q.N2, q.N3 = l/q.Rp, l/q.Ro, l/q.Rb
	}
	n := []*float64{&q.N1, &q.N2, &q.N3}
	slope := []float64{-1.2, -1.2, -1.2} // d ln f / d ln n
	for pass := 0; pass < 40; pass++ {
		worst := 0.0
		for u := range n {
			for i := 0; i < 2; i++ {
				f, err := q.ownOf(u+1, q.F/2)
				if err != nil {
					return err
				}
				e := math.Log(f / q.F)
				if i == 0 {
					worst = math.Max(worst, math.Abs(e))
				}
				if math.Abs(e) < 1e-10 {
					break
				}
				old := *n[u]
				d := math.Max(-0.5, math.Min(0.5, -e/slope[u]))
				*n[u] *= math.Exp(d)
				if *n[u] > 1e4 || *n[u] < 0.05 {
					return errMatch
				}
				f2, err := q.ownOf(u+1, q.F/2)
				if err != nil {
					return err
				}
				if g := math.Log(f2/f) / math.Log(*n[u]/old); g < -0.3 && g > -4 {
					slope[u] = g
				}
			}
		}
		if worst < 1e-9 {
			// The search started at F/2; make sure nothing resonates below.
			own, err := q.Own()
			if err != nil {
				return err
			}
			for _, f := range own {
				if math.Abs(f/q.F-1) > 1e-6 {
					return errMatch // an overtone, not the quarter wave
				}
			}
			return nil
		}
	}
	return errMatch
}

// Wire is each coil's length of wire [m]: coils 1, 2, 3 (each of A and B).
func (q *Quarter) Wire() [3]float64 {
	return [3]float64{q.N1 * 2 * math.Pi * q.Rp, q.N2 * 2 * math.Pi * q.Ro, q.N3 * 2 * math.Pi * q.Rb}
}

// Lambda4 is a quarter wavelength at F along a straight wire in the oil [m].
func (q *Quarter) Lambda4() float64 { return 299792458 / math.Sqrt(EpsOil) / 4 / q.F }

// QState is one steady state; phasors are peak values.
type QState struct {
	V        map[string]complex128
	I        []complex128 // section currents, upwards
	Ih, Ia   complex128   // HV drive, half-bridges A + B
	Residual float64
}

// Circuit is the assembled machine at F for the HV drive h and the
// half-bridges' drive a (both in phase) [V peak].
func (q *Quarter) Circuit(h, a complex128) (*circuit.Circuit, error) {
	b := circuit.NewBuilder("Ivo_coil_synch, quarter-wave coils matched at one frequency")
	src := func(name, n string, x complex128) {
		b.Add(circuit.Element{Name: name, Kind: circuit.VoltageSource, ACMag: cmplx.Abs(x), ACPhase: cmplx.Phase(x) * 180 / math.Pi}, n, "0")
	}
	src("VH", "eh", h)
	src("VA", "ea", a)
	b.Resistor("RSH", "eh", "hs", RsrcH)
	b.Resistor("RSA", "ea", "ina", RsrcL)
	b.Resistor("RSB", "ea", "inb", RsrcL)
	t := q.feed()
	b.Inductor("LPRI", "hs", "hp", t.Lp)
	b.Resistor("RPRI", "hp", "0", t.RpDC*skin(PriWire, q.F))
	b.Inductor("LSEC", "sec", "ss", t.Ls)
	b.Capacitor("CSEC", "sc", "0", q.cSec())
	b.Resistor("RSEC", "ss", "sc", t.RsDC*skin(SecWire, q.F))
	b.Mutual("KT", "LPRI", "LSEC", t.M/math.Sqrt(t.Lp*t.Ls))
	b.Capacitor("CSELF", "sec", "0", EpsOil*t.Cs)
	b.Resistor("GSELF", "sec", "0", 1/(2*math.Pi*q.F*EpsOil*t.Cs*TanDelta))
	q.coils(b)
	b.Resistor("RLOAD", "out", "0", q.RL)
	return b.Build()
}

// coils adds the three coils: windings, couplings, capacitances and losses.
func (q *Quarter) coils(b *circuit.Builder) {
	for i, c := range q.caps() {
		b.Capacitor(fmt.Sprintf("C%d", i), c.a, c.b, c.c)
		b.Resistor(fmt.Sprintf("G%d", i), c.a, c.b, 1/(2*math.Pi*q.F*c.c*TanDelta))
	}
	ws := q.winds()
	l := q.induct(ws)
	for i := range l {
		w := ws[i/q.N]
		mid := fmt.Sprintf("m%d", i)
		b.Inductor(fmt.Sprintf("L%d", i), q.node(i/q.N, i%q.N), mid, l[i][i])
		b.Resistor(fmt.Sprintf("R%d", i), mid, q.node(i/q.N, i%q.N+1), w.ohm*w.n*2*math.Pi*w.r/float64(q.N))
		for j := 0; j < i; j++ {
			b.Mutual(fmt.Sprintf("K%d_%d", i, j), fmt.Sprintf("L%d", j), fmt.Sprintf("L%d", i), l[i][j]/math.Sqrt(l[i][i]*l[j][j]))
		}
	}
}

// Kronspice solves the same machine with kronspice's AC analysis.
func (q *Quarter) Kronspice(h, a complex128) (*QState, error) {
	c, err := q.Circuit(h, a)
	if err != nil {
		return nil, err
	}
	r, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 1, FStart: q.F, FStop: q.F}, analysis.Options{})
	if err != nil {
		return nil, err
	}
	s := &QState{V: map[string]complex128{"0": 0}, I: make([]complex128, 6*q.N), Residual: r.Ledger.MaxRelativeResidual}
	for i, n := range r.NodeNames {
		if i > 0 {
			s.V[n] = r.V[i][0]
		}
	}
	for i, n := range r.ElementNames {
		var k int
		if _, err := fmt.Sscanf(n, "L%d", &k); err == nil {
			s.I[k] = r.I[i][0]
		}
		switch n {
		case "VH":
			s.Ih = -r.I[i][0]
		case "VA":
			s.Ia = -r.I[i][0]
		}
	}
	return s, nil
}

// QNet is the assembled machine ready to be solved at any frequency.
type QNet struct {
	q     *Quarter
	ws    []wind
	id    map[string]int
	names []string
	cs    []capac
	l     [][]float64
	t     tesla
}

func (q *Quarter) Net() *QNet {
	n := &QNet{q: q, ws: q.winds(), id: map[string]int{}, t: q.feed()}
	n.l = q.induct(n.ws)
	n.cs = append(q.caps(), capac{"sec", "0", EpsOil * n.t.Cs})
	for w := range n.ws {
		for k := 0; k <= q.N; k++ {
			s := q.node(w, k)
			if _, ok := n.id[s]; !ok && s != "0" {
				n.id[s] = len(n.names)
				n.names = append(n.names, s)
			}
		}
	}
	return n
}

// Drift is how far the machine has moved from its design: factors on the
// oil's permittivity (all coil capacitances) and on the feed's series
// capacitor.
type Drift struct{ Oil, Feed float64 }

// matrices are the machine's equations E·dx/dt + K·x = b for a load rl.
// x: node voltages, section currents, primary current, secondary current,
// voltage of the secondary's series capacitor. Losses are those at F.
func (n *QNet) matrices(rl float64, dr Drift) (e, k [][]float64) {
	q := n.q
	nn, nl := len(n.names), len(n.l)
	e, k = square(nn+nl+3), square(nn+nl+3)
	at := func(s string) int {
		if i, ok := n.id[s]; ok {
			return i
		}
		return -1
	}
	for _, c := range n.cs {
		i, j := at(c.a), at(c.b)
		stamp(e, i, j, dr.Oil*c.c)
		stamp(k, i, j, 2*math.Pi*q.F*dr.Oil*c.c*TanDelta)
	}
	stamp(k, at("out"), -1, 1/rl)
	stamp(k, at("ina"), -1, 1/RsrcL)
	stamp(k, at("inb"), -1, 1/RsrcL)
	branch := func(row, from, to int, r float64) { // current from → to
		if from >= 0 {
			k[from][row]++
			k[row][from]--
		}
		if to >= 0 {
			k[to][row]--
			k[row][to]++
		}
		k[row][row] += r
	}
	for i := range n.l {
		w := n.ws[i/q.N]
		branch(nn+i, at(q.node(i/q.N, i%q.N)), at(q.node(i/q.N, i%q.N+1)), w.ohm*w.n*2*math.Pi*w.r/float64(q.N))
		copy(e[nn+i][nn:], n.l[i])
	}
	p, z, c := nn+nl, nn+nl+1, nn+nl+2
	k[p][p] = RsrcH + n.t.RpDC*skin(PriWire, q.F)
	branch(z, at("sec"), -1, n.t.RsDC*skin(SecWire, q.F))
	e[p][p], e[z][z], e[p][z], e[z][p] = n.t.Lp, n.t.Ls, n.t.M, n.t.M
	e[c][c], k[c][z], k[z][c] = dr.Feed*q.cSec(), -1, 1
	return e, k
}

// rhs is the source vector for the HV drive h and the half-bridges' a.
func (n *QNet) rhs(h, a complex128) []complex128 {
	b := make([]complex128, len(n.names)+len(n.l)+3)
	b[len(n.names)+len(n.l)] = h
	b[n.id["ina"]], b[n.id["inb"]] = a/RsrcL, a/RsrcL
	return b
}

// At is the pair of responses to 1 V on the HV drive alone and 1 V on the
// half-bridges alone, the other drive standing at 0 V.
func (n *QNet) At(f, rl float64) (s [2]*QState, err error) { return n.AtDrift(f, rl, Drift{1, 1}) }

// AtDrift is At for a machine that has drifted.
func (n *QNet) AtDrift(f, rl float64, dr Drift) (s [2]*QState, err error) {
	e, k := n.matrices(rl, dr)
	a := make([][]complex128, len(e))
	for i := range a {
		a[i] = make([]complex128, len(e))
		for j := range a[i] {
			a[i][j] = complex(k[i][j], 2*math.Pi*f*e[i][j])
		}
	}
	lu, err := factor(a)
	if err != nil {
		return s, err
	}
	nn := len(n.names)
	for d := range s {
		v := complex(float64(d), 0)
		x := make([]complex128, len(e))
		lu.solve(n.rhs(1-v, v), x)
		t := &QState{V: map[string]complex128{"0": 0}, I: x[nn : nn+len(n.l)], Ih: x[nn+len(n.l)]}
		for i, s := range n.names {
			t.V[s] = x[i]
		}
		t.Ia = (2*v - t.V["ina"] - t.V["inb"]) / RsrcL
		s[d] = t
	}
	return s, nil
}

// QRun is the machine driven by both sources: load volts and amps, input
// powers and how far inside the ratings (Use = 1 at the tightest limit).
type QRun struct {
	VH, VB, Phase         float64
	Volts, Amps, Watts    float64
	PH, PL, Use           float64
	VTop, Field, Heat, S3 float64 // free end of coil 1 [V pk], oil field [V/m], hottest conductor [W/m²], half-bridge kVA
	Limit                 string
}

// Ratings of the matched machine: the first machine's powers, oil and
// copper, and 400 V bridges on both drives. HeatMax is what its Ø3 mm conductor gives off to the oil at 35 A.
const (
	LimBus  = 255.0  // either drive's fundamental: 4/π of half a 400 V bus [V pk]
	HeatMax = 3000.0 // [W/m² of conductor surface]
)

// Drive runs both sources; h carries the phase.
func (n *QNet) Drive(s [2]*QState, h complex128, a, rl float64) QRun {
	q := n.q
	sum := func(x, y complex128) complex128 { return h*x + complex(a, 0)*y }
	v := func(k string) complex128 { return sum(s[0].V[k], s[1].V[k]) }
	r := QRun{VH: cmplx.Abs(h), VB: a, Phase: cmplx.Phase(h) * 180 / math.Pi}
	r.Volts = cmplx.Abs(v("out")) / rt2
	r.Amps = r.Volts / rl
	r.Watts = r.Volts * r.Amps
	r.PH = power(h, sum(s[0].Ih, s[1].Ih))
	ia := sum(s[0].Ia, s[1].Ia)
	r.PL, r.S3 = power(complex(a, 0), ia), a*cmplx.Abs(ia)/2e3
	r.VTop = cmplx.Abs(v(q.node(0, q.N)))
	for k := 0; k <= q.N; k++ {
		o, p, b := v(q.node(1, k)), v(q.node(0, k)), v(q.node(5, k))
		r.Field = math.Max(r.Field, cmplx.Abs(p-o)/(q.Ro*math.Log(q.Rp/q.Ro)))
		r.Field = math.Max(r.Field, cmplx.Abs(p)/(q.Rp*math.Log(CanOver)))
		r.Field = math.Max(r.Field, cmplx.Abs(o-b)/(q.Rb*math.Log(q.Ro/q.Rb)))
	}
	for i := range s[0].I {
		w := n.ws[i/q.N]
		r.Heat = math.Max(r.Heat, sq(cmplx.Abs(sum(s[0].I[i], s[1].I[i])))/2*w.ohm/w.surface)
	}
	for _, c := range []struct {
		n string
		u float64
	}{{"HV drive volts", r.VH / LimBus}, {"half-bridge volts", r.VB / LimBus}, {"oil field", r.Field / EOil},
		{"conductor heat", math.Sqrt(r.Heat / HeatMax)}, {"HV drive watts", math.Sqrt(math.Max(r.PH, 0) / LimPH)},
		{"half-bridge watts", math.Sqrt(math.Max(r.PL, 0) / LimPL)}} {
		if c.u > r.Use {
			r.Use, r.Limit = c.u, c.n
		}
	}
	return r
}

// Most is the largest load power inside the ratings with the two sources in
// step at the load; mix 0 = coil 1 alone, 1 = coil 3 alone, −1 = best mix.
func (n *QNet) Most(s [2]*QState, rl, mix float64) QRun {
	g0, g1 := s[0].V["out"], s[1].V["out"]
	turn := cmplx.Rect(1, cmplx.Phase(g1)-cmplx.Phase(g0))
	run := func(x float64) QRun {
		h, a := (1-x)/cmplx.Abs(g0), x/cmplx.Abs(g1) // shares of the load voltage
		r := n.Drive(s, turn*complex(h, 0), a, rl)
		return n.Drive(s, turn*complex(h/r.Use, 0), a/r.Use, rl)
	}
	if mix >= 0 {
		return run(mix)
	}
	var best QRun
	for i := 0; i <= 200; i++ {
		if r := run(float64(i) / 200); r.Watts > best.Watts {
			best = r
		}
	}
	return best
}

// Match is one search for a matched machine: the drive stays on the shared
// frequency and the distances between the coils are free.
type Match struct {
	Metres   bool    // also each wire a quarter wave long in metres, at the speed of light in oil
	RL, F    float64 // load; shared frequency, 0 = free up to 10 MHz
	Pop, Gen int
	Seed     uint64
}

func (m Match) space() evo.Space {
	lo, hi := 100e3, 10e6
	if m.F > 0 {
		lo, hi = m.F*(1-1e-9), m.F*(1+1e-9)
	}
	return evo.Space{
		{Name: "F", Min: lo, Max: hi},
		{Name: "Rb", Min: 10e-3, Max: 80e-3},
		{Name: "gap 3-2", Min: 5e-3, Max: 150e-3},
		{Name: "gap 2-1", Min: 5e-3, Max: 150e-3},
		{Name: "NT", Min: 2, Max: 60},
		{Name: "H", Min: 50e-3, Max: 600e-3},
	}
}

func (m Match) decode(v []float64) *Quarter {
	return &Quarter{F: v[0], RL: m.RL, N: 10, Rb: v[1], Ro: v[1] + v[2], Rp: v[1] + v[2] + v[3], NT: v[4], H: v[5]}
}

// Evolve looks for the most load power inside the ratings.
func (m Match) Evolve(ctx context.Context) (*Quarter, error) {
	prob := evo.Problem{
		Space: m.space(),
		Build: func([]float64) (*circuit.Circuit, error) { return placeholder() },
		Objectives: []evo.Objective{{Name: "load power at the shared frequency", Weight: 1, Eval: func(e *evo.Eval) (float64, error) {
			q := m.decode(e.Values)
			if err := q.Cut(); err != nil {
				return 0, err
			}
			s, err := q.Net().At(q.F, q.RL)
			if err != nil {
				return 0, err
			}
			off := 0.0
			if m.Metres {
				for _, w := range q.Wire() {
					off += math.Max(0, math.Abs(w/q.Lambda4()-1)-0.01)
				}
			}
			return 100/(100+q.Net().Most(s, q.RL, -1).Watts) + 5*off, nil
		}}},
	}
	r, err := evo.Run(ctx, prob, evo.Options{Population: m.Pop, Generations: m.Gen, Seed: m.Seed, Elite: 2,
		Sigma: 0.15, Mutation: 0.25, Timeout: 2 * time.Minute}, nil, nil)
	if err != nil {
		return nil, err
	}
	q := m.decode(r.Best.Values)
	return q, q.Cut()
}
