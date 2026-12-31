// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
)

// Step 3: an arbitrary signal generator at the centre, through an
// amplifier with a 50 Ω output. The signal is a row of smooth bumps (cubic
// B-splines) whose heights are free. The coil is linear, so the E×H energy
// through the middle radius is a quadratic form in those heights and the
// best signal is an eigenvector, not a guess.

const (
	knot  = 1.25e-6   // spacing of the bumps; their spectrum halves near 290 kHz [s]
	bumps = 64        // 84 µs of signal
	fine  = knot / 20 // time step [s]
	tail  = 60e-6     // watched after the signal ends [s]
)

func spline(x float64) float64 { // cubic B-spline on [0, 4]
	switch x = math.Abs(x - 2); {
	case x < 1:
		return 2.0/3 - x*x + x*x*x/2
	case x < 2:
		return (2 - x) * (2 - x) * (2 - x) / 6
	}
	return 0
}

// Signal is a generator waveform sampled at multiples of fine.
type Signal struct {
	Name string
	E    []float64
}

func (s Signal) pulse(volts float64) Pulse {
	n := len(s.E) + int(tail/fine)
	a := make([]float64, 0, 2*n)
	for k, v := range s.E {
		a = append(a, float64(k)*fine, volts*v)
	}
	a = append(a, float64(len(s.E))*fine, 0)
	return Pulse{Name: s.Name, PWL: a, Width: 1 / (2 * 150e3), Stop: float64(n) * fine, Samples: n, Frames: n / 5}
}

// available is the energy a matched load would take from the generator for
// 1 V of scale [J].
func (s Signal) available() float64 {
	e := 0.0
	for _, v := range s.E {
		e += v * v
	}
	return e * fine / (4 * SourceOhms)
}

// Shaper holds, for every sample time, the flow through the middle radius
// as a quadratic form in the bump heights.
type Shaper struct {
	b *Bench
	Q [][][]float64 // Q[k][m][n] [W]
	G [][]float64   // available energy [J]
}

const every = 5 // flow sampled every 5 fine steps

// NewShaper runs one bump and shifts the answer for the others.
func NewShaper(b *Bench) *Shaper {
	c, s := b.C, b.S
	n, nb, g := c.N(), c.Branches(), s.Mid
	one := make([]float64, 80)
	for k := range one {
		one[k] = spline(float64(k) / 20)
	}
	w := bumps*20 + 60
	p := Signal{"bump", one}.pulse(1)
	p.Samples = w + int(tail/fine)
	p.Stop = float64(p.Samples) * fine
	wave := c.Linear(p)
	ohms := c.Ohms(1 / (2 * p.Width))
	K := p.Samples
	at := func(x []float64, k int) float64 {
		if k < 0 || k >= len(x) {
			return 0
		}
		return x[k]
	}
	// Time series of every linear quantity for the one bump.
	J, dJ, q, dq := make([][]float64, n), make([][]float64, n), make([][]float64, n), make([][]float64, n)
	for i := range J {
		J[i], dJ[i], q[i], dq[i] = make([]float64, K), make([]float64, K), make([]float64, K), make([]float64, K)
	}
	for t, pos := range c.Pos {
		for k := 0; k < K; k++ {
			a, z := wave.I[t][k], 0.0
			if t+1 < nb {
				z = wave.I[t+1][k]
			}
			J[pos][k], dq[pos][k] = (a+z)/2, a-z
		}
	}
	for i := range J {
		for k := 1; k+1 < K; k++ {
			dJ[i][k] = (J[i][k+1] - J[i][k-1]) / (2 * fine)
		}
		for k := 0; k < K; k++ {
			for j := range J {
				q[i][k] += c.C[i][j] * wave.V[j][k]
			}
		}
	}
	// The wires crossing the shell: sign, current, wire potential.
	type cross struct{ i, v []float64 }
	var xs []cross
	r := s.R[g]
	c.radialSteps(func(b int, from, to float64) {
		sg := 0.0
		if from < r && to > r {
			sg = 1
		} else if from > r && to < r {
			sg = -1
		} else {
			return
		}
		t, side := b-1, -1.0
		if b == 0 {
			t, side = 0, 1
		}
		pos := c.Pos[t]
		x := cross{make([]float64, K), make([]float64, K)}
		for k := 0; k < K; k++ {
			x.i[k] = sg * wave.I[b][k]
			x.v[k] = wave.V[pos][k] + side*ohms*math.Pi*c.R[pos]*wave.I[b][k]
			for j := range J {
				x.v[k] += side * c.M[pos][j] / 2 * dJ[j][k]
			}
		}
		xs = append(xs, x)
	})
	mul := func(m [][]float64, x [][]float64) [][]float64 { // m·x over time
		y := make([][]float64, n)
		for i := range y {
			y[i] = make([]float64, K)
			for j := range x {
				f := m[i][j]
				for k, v := range x[j] {
					y[i][k] += f * v
				}
			}
		}
		return y
	}
	SJ, TdQ := mul(s.S[g], J), mul(s.T[g], dq)
	sh := &Shaper{b: b, Q: make([][][]float64, K/every), G: square(bumps)}
	parallel(len(sh.Q), func(kk int) {
		k := kk * every
		m := square(bumps)
		add := func(x, y []float64, f float64) {
			for a := range m {
				xa := f * at(x, k-20*a)
				if xa == 0 {
					continue
				}
				for b := range m {
					m[a][b] += xa * at(y, k-20*b)
				}
			}
		}
		for i := 0; i < n; i++ {
			add(dJ[i], SJ[i], -1)
			add(q[i], TdQ[i], 1)
		}
		for _, x := range xs { // φ·i + (V_x − φ)·i
			add(x.v, x.i, 1)
		}
		for a := range m {
			for b := 0; b < a; b++ {
				v := (m[a][b] + m[b][a]) / 2
				m[a][b], m[b][a] = v, v
			}
		}
		sh.Q[kk] = m
	})
	for a := range sh.G {
		for b := range sh.G {
			for k := range one {
				sh.G[a][b] += one[k] * at(one, k+20*(a-b)) * fine / (4 * SourceOhms)
			}
		}
	}
	return sh
}

// score is the net outward energy per joule of generator, counting energy
// that flows back (1 + penalty) times, with its gradient, for whitened
// heights x (u = L⁻ᵀx, so |x|² is the generator's energy).
func (s *Shaper) score(L [][]float64, x []float64, penalty float64) (val, net, back float64, grad []float64) {
	u := append([]float64(nil), x...)
	backSub(L, u)
	grad = make([]float64, bumps)
	pos, neg := 0.0, 0.0
	dt := every * fine
	for _, q := range s.Q {
		p := 0.0
		qu := make([]float64, bumps)
		for a := range qu {
			qu[a] = dot(q[a], u)
			p += u[a] * qu[a]
		}
		w := dt
		if p > 0 {
			pos += p * dt
		} else {
			neg -= p * dt
			w *= 1 + penalty
		}
		for a := range qu {
			grad[a] += 2 * w * qu[a]
		}
	}
	n2 := dot(x, x)
	val = (pos - (1+penalty)*neg) / n2
	for i := range grad { // L⁻¹·grad
		grad[i] = (grad[i] - dot(L[i][:i], grad[:i])) / L[i][i]
	}
	for i := range grad {
		grad[i] = (grad[i] - 2*val*x[i]) / n2
	}
	return val, (pos - neg) / n2, neg / pos, grad
}

// Best finds the bump heights: with no penalty the top eigenvector; with
// one, conjugate-gradient ascent from that eigenvector and from smooth
// humps of three lengths, the best kept.
func (s *Shaper) Best(penalty float64) (u []float64, net, back float64) {
	L := cholesky(s.G)
	A := square(bumps)
	for _, q := range s.Q {
		for a := range A {
			for b := range A {
				A[a][b] += every * fine * q[a][b]
			}
		}
	}
	top := topEigen(A, L)
	white := func(u []float64) []float64 { // x = Lᵀu, scaled to 1
		x := make([]float64, bumps)
		for i := range x {
			for k := i; k < bumps; k++ {
				x[i] += L[k][i] * u[k]
			}
		}
		return scale(x, 1/math.Sqrt(dot(x, x)))
	}
	if penalty == 0 {
		_, net, back, _ = s.score(L, white(top), 0)
		return top, net, back
	}
	starts := [][]float64{white(top)}
	for _, n := range []float64{16, 32, 64} {
		h := make([]float64, bumps)
		for i := range h {
			if t := (float64(i) + 0.5) / n; t < 1 {
				h[i] = sq(math.Sin(math.Pi * t))
			}
		}
		starts = append(starts, white(h))
	}
	type end struct {
		x              []float64
		val, net, back float64
	}
	ends := make([]end, len(starts))
	parallel(len(starts), func(j int) {
		x := starts[j]
		val, net, back, g := s.score(L, x, penalty)
		d, step := append([]float64(nil), g...), 0.1
		for it := 0; it < 1500; it++ {
			if dot(d, g) <= 0 {
				d = append(d[:0], g...)
			}
			ok := false
			var y, gy []float64
			var v2, n2, b2 float64
			for ; step > 1e-9; step /= 2 {
				y = make([]float64, bumps)
				for i := range y {
					y[i] = x[i] + step*d[i]
				}
				y = scale(y, 1/math.Sqrt(dot(y, y)))
				if v2, n2, b2, gy = s.score(L, y, penalty); v2 > val {
					ok = true
					break
				}
			}
			if !ok {
				if dot(d, g) == dot(g, g) {
					break
				}
				d, step = append(d[:0], g...), 0.1
				continue
			}
			beta := math.Max(0, (dot(gy, gy)-dot(gy, g))/dot(g, g))
			for i := range d {
				d[i] = gy[i] + beta*d[i]
			}
			gain := v2 - val
			x, val, net, back, g = y, v2, n2, b2, gy
			step *= 3
			if gain < 1e-9 && it > 50 {
				break
			}
		}
		ends[j] = end{x, val, net, back}
	})
	best := ends[0]
	for _, e := range ends {
		if e.val > best.val {
			best = e
		}
	}
	u = append([]float64(nil), best.x...)
	backSub(L, u)
	return u, best.net, best.back
}

// backSub replaces x by L⁻ᵀx.
func backSub(L [][]float64, x []float64) {
	for i := len(x) - 1; i >= 0; i-- {
		for k := i + 1; k < len(x); k++ {
			x[i] -= L[k][i] * x[k]
		}
		x[i] /= L[i][i]
	}
}

func cholesky(g [][]float64) [][]float64 {
	L := square(len(g))
	for i := range g {
		for j := 0; j <= i; j++ {
			s := g[i][j] - dot(L[i][:j], L[j][:j])
			if i == j {
				L[i][i] = math.Sqrt(s)
			} else {
				L[i][j] = s / L[j][j]
			}
		}
	}
	return L
}

// topEigen solves A·u = λ·L·Lᵀ·u for the largest λ, with uᵀLLᵀu = 1, by
// cyclic Jacobi rotations of L⁻¹AL⁻ᵀ.
func topEigen(A, L [][]float64) []float64 {
	n := len(A)
	fwd := func(x []float64) {
		for i := range x {
			x[i] = (x[i] - dot(L[i][:i], x[:i])) / L[i][i]
		}
	}
	B := square(n)
	for i := range A { // B = L⁻¹A, then L⁻¹Bᵀ
		for j := range A {
			B[j][i] = A[i][j]
		}
	}
	for r := range B {
		fwd(B[r])
	}
	T := square(n)
	for i := range B {
		for j := range B {
			T[i][j] = B[j][i]
		}
	}
	for r := range T {
		fwd(T[r])
	}
	V := square(n)
	for i := range V {
		V[i][i] = 1
	}
	for sweep := 0; sweep < 30; sweep++ {
		off, all := 0.0, 0.0
		for i := range T {
			for j := range T {
				all += sq(T[i][j])
				if i != j {
					off += sq(T[i][j])
				}
			}
		}
		if off < 1e-20*all {
			break
		}
		for p := 0; p < n; p++ {
			for q := p + 1; q < n; q++ {
				if T[p][q] == 0 {
					continue
				}
				th := (T[q][q] - T[p][p]) / (2 * T[p][q])
				t := 1 / (math.Abs(th) + math.Hypot(th, 1))
				if th < 0 {
					t = -t
				}
				c := 1 / math.Hypot(t, 1)
				s := t * c
				for k := 0; k < n; k++ {
					a, b := T[k][p], T[k][q]
					T[k][p], T[k][q] = c*a-s*b, s*a+c*b
				}
				for k := 0; k < n; k++ {
					a, b := T[p][k], T[q][k]
					T[p][k], T[q][k] = c*a-s*b, s*a+c*b
					a, b = V[p][k], V[q][k] // rows of V are the vectors
					V[p][k], V[q][k] = c*a-s*b, s*a+c*b
				}
			}
		}
	}
	m := 0
	for i := range T {
		if T[i][i] > T[m][m] {
			m = i
		}
	}
	u := V[m]
	backSub(L, u)
	return u
}

// shape turns bump heights into a signal with a largest value of 1.
func shape(name string, u []float64) Signal {
	e := make([]float64, bumps*20+60)
	for k := range e {
		for m, h := range u {
			e[k] += h * spline(float64(k)/20-float64(m))
		}
	}
	return Signal{name, scale(e, 1/maxAbs(e))}
}

// standard signals over the same window.
func standards() []Signal {
	n := bumps*20 + 60
	T := float64(n) * fine
	mk := func(name string, f func(t float64) float64) Signal {
		e := make([]float64, n)
		for k := range e {
			e[k] = f(float64(k) * fine)
		}
		return Signal{name, scale(e, 1/maxAbs(e))}
	}
	hann := func(t float64) float64 { return sq(math.Sin(math.Pi * t / T)) }
	return []Signal{
		mk("2 µs pulse", func(t float64) float64 {
			return math.Max(0, math.Min(1, math.Min(t/0.5e-6, (2.5e-6-t)/0.5e-6)))
		}),
		mk("sine burst 20.03 kHz", func(t float64) float64 { return hann(t) * math.Sin(2*math.Pi*20.03e3*t) }),
		mk("sine burst 183.5 kHz", func(t float64) float64 { return hann(t) * math.Sin(2*math.Pi*183.47e3*t) }),
		mk("chirp 10 to 300 kHz", func(t float64) float64 {
			return hann(t) * math.Sin(2*math.Pi*(10e3*t+290e3*t*t/(2*T)))
		}),
		mk("smooth hump, 84 µs", hann),
	}
}

// Shot is one signal through one coil.
type Shot struct {
	Tr                               *Trace
	Net, Back, Load, Peak, KV, Joule float64
}

// Fire runs a signal; energies are shares of what the generator offers,
// Peak, KV and Joule are at the corona limit.
func (b *Bench) Fire(s Signal) Shot {
	tr := b.Run(s.pulse(1))
	x := Shot{Tr: tr}
	dt := tr.Stop / float64(tr.Frames)
	pos, neg, peak := 0.0, 0.0, 0.0
	for _, st := range tr.St {
		p := flow(st, b.S.Mid)
		peak = math.Max(peak, p)
		if p > 0 {
			pos += p * dt
		} else {
			neg -= p * dt
		}
	}
	if b.C.Load > 0 {
		for _, i := range tr.Wave.I[b.C.N()] {
			x.Load += b.C.Load * i * i * fine
		}
	}
	a := s.available()
	v := CoronaField(b.C.A) / tr.ESurf
	x.Net, x.Back, x.Load = (pos-neg)/a, neg/pos, x.Load/a
	x.Peak, x.KV, x.Joule = peak*v*v, v, (pos-neg)*v*v
	return x
}

func awgPart(b *Bench, data string) error {
	fmt.Println("STEP 3: AN ARBITRARY SIGNAL GENERATOR at the centre, aiming E×H outward")
	fmt.Printf("  %d smooth bumps %.2f µs apart, an 84 µs signal, watched 60 µs longer; energies are shares of what the generator offers (∫e²/4R)\n", bumps, 1e6*knot)
	loads := []float64{0, 60, 125, 250, 500, 1000, 2000}
	type res struct {
		free, one Signal
		f, o      Shot
	}
	rs := make([]res, len(loads))
	parallel(len(loads), func(i int) {
		l := b.withLoad(loads[i])
		s := NewShaper(l)
		u, _, _ := s.Best(0)
		rs[i].free = shape("shaped, largest net", u)
		rs[i].f = l.Fire(rs[i].free)
		u, _, _ = s.Best(20)
		rs[i].one = shape("shaped, one way", u)
		rs[i].o = l.Fire(rs[i].one)
	})
	fmt.Println("  the best signal for each load at the rim:")
	fmt.Println("    load      largest net outward: net / back / in load     one way (back counted 21 times): net / back / in load")
	pick := 1
	for i, r := range loads {
		name := "open"
		if r > 0 {
			name = fmt.Sprintf("%.0f Ω", r)
		}
		f, o := rs[i].f, rs[i].o
		fmt.Printf("    %-7s          %5.1f %% / %5.1f %% / %5.1f %%                       %5.1f %% / %5.2f %% / %5.1f %%\n",
			name, 100*f.Net, 100*f.Back, 100*f.Load, 100*o.Net, 100*o.Back, 100*o.Load)
		if r > 0 && o.Net-o.Back > rs[pick].o.Net-rs[pick].o.Back {
			pick = i
		}
	}
	R := loads[pick]
	l := b.withLoad(R)
	fmt.Printf("  against ordinary signals, all with %.0f Ω at the rim:\n", R)
	fmt.Println("    signal                    net outward   flows back   in the load    at the corona limit: generator   peak outward   outward per shot")
	sigs := append(standards(), rs[pick].free, rs[pick].one)
	var sr, fr [][]float64
	for j, s := range sigs {
		x := l.Fire(s)
		fmt.Printf("    %-24s     %5.1f %%      %5.1f %%       %5.1f %%                      %6.1f kV      %7.0f kW       %7.2f J\n",
			s.Name, 100*x.Net, 100*x.Back, 100*x.Load, x.KV/1e3, x.Peak/1e3, x.Joule)
		sr = append(sr, []float64{float64(j), x.Net, x.Back, x.Load, x.KV, x.Peak, x.Joule})
		k2 := sq(x.KV)
		for k, st := range x.Tr.St {
			fr = append(fr, []float64{float64(j), x.Tr.T[k], x.Tr.Vs[k] * x.KV, flow(st, l.S.Mid) * k2, x.Tr.RTot[k]})
		}
		if j == len(sigs)-1 { // for the animation: flow by radius, voltage by turn
			var pr, vt [][]float64
			for f := 1; f <= 140; f++ {
				t := float64(f) * 0.6e-6
				k := int(math.Round(t / x.Tr.Stop * float64(x.Tr.Frames)))
				for g, r := range l.S.R {
					if r < 7 {
						pr = append(pr, []float64{float64(f - 1), r, flow(x.Tr.St[k], g) * k2})
					}
				}
				for i, pos := range l.C.Pos {
					vt = append(vt, []float64{float64(f - 1), float64(i), l.C.R[pos], x.Tr.Wave.V[pos][int(math.Round(t/fine))] * x.KV})
				}
			}
			if err := writeCSV(data, "awg_flow", "frame,r,p", pr); err != nil {
				return err
			}
			if err := writeCSV(data, "awg_volts", "frame,turn,r,v", vt); err != nil {
				return err
			}
		}
	}
	if err := writeCSV(data, "awg_table", "signal,net,back,load,kv,peak,joule", sr); err != nil {
		return err
	}
	if err := writeCSV(data, "awg_traces", "signal,t,vs,p,rtot", fr); err != nil {
		return err
	}
	return plateau(b, data)
}

// plateau is the steady answer: raise the voltage smoothly and hold it.
// The resistor at the rim is set so that the wire carries its continuous
// rating at the corona limit.
func plateau(b *Bench, data string) error {
	n := b.C.N()
	v, q := make([]float64, n), 0.0
	for i := range v {
		v[i] = 1
	}
	for i := range v { // all turns at one potential
		q = math.Max(q, b.C.SurfaceField(i, dot(b.C.C[i], v)))
	}
	kv := CoronaField(b.C.A) / q
	R := kv / amps
	fmt.Printf("  held on: with the whole coil at one potential corona starts at %.0f kV; %.0f Ω at the rim then draws the wire's %.0f A\n", kv/1e3, R, amps)
	pipe := WireRadius
	for kv/(pipe*math.Log(2*Height/pipe)) > CoronaField(pipe) {
		pipe *= 1.01
	}
	fmt.Printf("    (the feed and load leads stand alone at that voltage and need a pipe about %.0f mm across)\n", 2e3*pipe)
	l := b.withLoad(R)
	var rows [][]float64
	for _, rise := range []float64{1e-6, 10e-6, 30e-6, 100e-6} {
		var a []float64
		for k := 0; k <= 200; k++ {
			x := float64(k) / 200
			a = append(a, x*rise, sq(math.Sin(math.Pi*x/2)))
		}
		p := Pulse{Name: "hold", PWL: a, Width: 1 / (2 * 20e3), Stop: 250e-6, Samples: 5000, Frames: 1000}
		tr := l.Run(p)
		scale := sq(kv)
		neg, pos, end := 0.0, 0.0, 0.0
		for k, s := range tr.St {
			x := flow(s, l.S.Mid) * scale
			if x > 0 {
				pos += x
			} else {
				neg -= x
			}
			end = x
			rows = append(rows, []float64{rise, tr.T[k], tr.Vs[k] * kv, x})
		}
		fmt.Printf("    %3.0f µs rise: %5.2f %% flows back, then %.2f MW steadily outward; surface field peaks at %.2f of the limit\n",
			1e6*rise, 100*neg/pos, end/1e6, tr.ESurf*kv/CoronaField(b.C.A))
	}
	fmt.Println()
	return writeCSV(data, "awg_hold", "rise,t,vs,p", rows)
}
