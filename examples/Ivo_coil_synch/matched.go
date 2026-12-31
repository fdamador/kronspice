// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"fmt"
	"math"
	"math/cmplx"
	"sync"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
)

// Matched is the reference matched machine: evolved for 1 kΩ with both rules
// enforced, then rounded and cut again. The search as it stands now
// (evolveMatched) ends within 8 % of its output from four seeds. All three coils resonate at F and each wire is a
// quarter wave long, within 1.2 %, also by the tape measure.
func Matched() (*Quarter, error) {
	q := &Quarter{F: 8.23e6, RL: 1000, Rb: 45.2e-3, Ro: 126.4e-3, Rp: 276.4e-3, H: 0.6, NT: 10.92, N: 10}
	return q, q.Cut()
}

// Free is an upper estimate of what would be radiated without the can [W]:
// the electric and magnetic dipole radiation of all winding currents
// (Jackson §9.2–9.3) for the run r.
func (n *QNet) Free(s [2]*QState, r QRun) float64 {
	q := n.q
	h := cmplx.Rect(r.VH, r.Phase*math.Pi/180)
	var m, il complex128
	for i := range s[0].I {
		x := h*s[0].I[i] + complex(r.VB, 0)*s[1].I[i]
		w := n.ws[i/q.N]
		m += x * complex(w.n/float64(q.N)*math.Pi*w.r*w.r, 0)
		il += x * complex(q.height()/float64(q.N), 0)
	}
	k := 2 * math.Pi * q.F / 299792458
	return 376.73 / (12 * math.Pi) * (sq(k*cmplx.Abs(il)) + sq(k*k*cmplx.Abs(m)))
}

// Ends are the volts and amps at the fed ends of coils 1 and 3 [rms].
type Ends struct{ V1, I1, V3, I3 float64 }

func (n *QNet) Terminals(s [2]*QState, r QRun) Ends {
	h, a := cmplx.Rect(r.VH, r.Phase*math.Pi/180), complex(r.VB, 0)
	sum := func(x, y complex128) float64 { return cmplx.Abs(h*x+a*y) / rt2 }
	// Current into coil 1 is that of its first section, near enough: the
	// rest charges the first half slice.
	return Ends{sum(s[0].V["sec"], s[1].V["sec"]), sum(s[0].I[0], s[1].I[0]), r.VB / rt2, sum(s[0].Ia, s[1].Ia)}
}

// PortM is the matched machine for the control panel: coil 1's source at
// its lower end in place of the Tesla transformer, coil 3's source at the
// lower ends of A and B, coil 2 the output. Same port equations as Port.
func (q *Quarter) PortM() (Port, error) {
	p := Port{Gap: q.Rp - q.Ro, F: q.F}
	for c := 0; c < 3; c++ {
		var i1, i2, v3 complex128
		*[]*complex128{&i1, &i2, &v3}[c] = 1
		v, i3, err := q.portRun(func(b *circuit.Builder, ac func(string, circuit.Kind, string, complex128)) {
			ac("I1", circuit.CurrentSource, "sec", i1)
			ac("I2", circuit.CurrentSource, "out", i2)
			ac("V3", circuit.VoltageSource, "e4", v3)
		}, openLoad)
		if err != nil {
			return p, err
		}
		p.H[0][c], p.H[1][c], p.H[2][c] = v("sec"), v("out"), i3
	}
	return p, nil
}

// portRun solves the coils without the Tesla transformer in kronspice.
func (q *Quarter) portRun(src func(*circuit.Builder, func(string, circuit.Kind, string, complex128)), rl float64) (func(string) complex128, complex128, error) {
	b := circuit.NewBuilder("Ivo_coil_synch matched coils, ports")
	src(b, func(name string, k circuit.Kind, n string, x complex128) {
		e := circuit.Element{Name: name, Kind: k, ACMag: cmplx.Abs(x), ACPhase: cmplx.Phase(x) * 180 / math.Pi}
		if k == circuit.CurrentSource { // n+ → n− through the source: into n
			b.Add(e, "0", n)
		} else {
			b.Add(e, n, "0")
		}
	})
	b.Resistor("RSA", "e4", "ina", RsrcL)
	b.Resistor("RSB", "e4", "inb", RsrcL)
	q.coils(b)
	b.Resistor("RLOAD", "out", "0", rl)
	c, err := b.Build()
	if err != nil {
		return nil, 0, err
	}
	r, err := analysis.AC(c, analysis.ACSpec{Variation: "lin", Points: 1, FStart: q.F, FStop: q.F}, analysis.Options{})
	if err != nil {
		return nil, 0, err
	}
	v := func(n string) complex128 {
		x, _ := r.NodeVoltage(n)
		if x == nil {
			return cmplx.NaN()
		}
		return x[0]
	}
	return v, (2*v("e4") - v("ina") - v("inb")) / RsrcL, nil
}

// matched prints the study of the matched machine.
func matched(dir string) error {
	q, err := Matched()
	if err != nil {
		return err
	}
	own, err := q.Own()
	if err != nil {
		return err
	}
	fmt.Printf("All three coils cut to one frequency, %.3f MHz; a quarter wave in the oil is %.2f m.\n\n", q.F/1e6, q.Lambda4())
	fmt.Println("coil                       radius   turns     own resonance   wire")
	w := q.Wire()
	fmt.Printf("1  parallel bifilar, HV    %5.1f mm  2 × %.2f  %.4f MHz     %.2f m each\n", q.Rp*1e3, q.N1, own[0]/1e6, w[0])
	fmt.Printf("2  output                  %5.1f mm  %.2f      %.4f MHz     %.2f m\n", q.Ro*1e3, q.N2, own[1]/1e6, w[1])
	fmt.Printf("3  series bifilar B (A)    %5.1f mm  %.2f     %.4f MHz     %.2f m each\n", q.Rb*1e3, q.N3, own[2]/1e6, w[2])
	fmt.Printf("winding height %.0f mm; closed can Ø%.2f m; Tesla secondary %.1f turns\n\n", q.height()*1e3, 2*CanOver*q.Rp, q.NT)

	n := q.Net()
	s, err := n.At(q.F, q.RL)
	if err != nil {
		return err
	}
	r := n.Most(s, q.RL, -1)
	h := cmplx.Rect(r.VH, r.Phase*math.Pi/180)
	one := func(name string, x QRun) {
		fmt.Printf("%-28s %6.0f V  %5.2f A  %5.0f W   in: HV %4.0f W, half-bridges %4.0f W\n", name, x.Volts, x.Amps, x.Watts, math.Round(x.PH)+0, math.Round(x.PL)+0)
	}
	fmt.Printf("At the shared frequency, %g Ω load, largest output inside the ratings (limit: %s):\n", q.RL, r.Limit)
	one("coil 1's drive alone", n.Drive(s, h, 0, q.RL))
	one("coil 3's drive alone", n.Drive(s, 0, r.VB, q.RL))
	one("both, in step", r)
	one("both, a quarter cycle apart", n.Drive(s, h*1i, r.VB, q.RL))
	one("both, half a cycle apart", n.Drive(s, -h, r.VB, q.RL))
	fmt.Printf("efficiency %.2f; free end of coil 1 %.0f V peak; drives %.0f and %.0f V peak\n", r.Watts/(r.PH+r.PL), r.VTop, r.VH, r.VB)
	t := n.Terminals(s, r)
	fmt.Printf("coil 1 is fed %.0f V, %.2f A at its lower end; coil 3 %.0f V, %.2f A (A and B together), rms\n", t.V1, t.I1, t.V3, t.I3)
	fmt.Printf("without the can at most %.2f W would be radiated\n\n", n.Free(s, r))

	fmt.Println("Load at the shared frequency:")
	for _, rl := range []float64{30, 100, 300, 1000, 3000, 10000} {
		s, err := n.At(q.F, rl)
		if err != nil {
			return err
		}
		g := n.Most(s, rl, -1)
		fmt.Printf("  %6g Ω  %5.0f V  %5.3f A  %4.0f W\n", rl, g.Volts, g.Amps, g.Watts)
	}
	fmt.Println("\nDrive frequency, coils unchanged:")
	var rows [][]float64
	for i := -60; i <= 60; i++ {
		x := 1 + float64(i)/400
		s, err := n.At(q.F*x, q.RL)
		if err != nil {
			return err
		}
		g := n.Most(s, q.RL, -1)
		rows = append(rows, []float64{q.F * x, g.Watts})
		if i%8 == 0 && i >= -24 && i <= 24 {
			fmt.Printf("  %+5.1f %%  %4.0f W\n", (x-1)*100, g.Watts)
		}
	}
	if err := save(dir, "matched", []string{"f_Hz", "P_W"}, rows); err != nil {
		return err
	}
	fmt.Println("\nOne wire cut wrong, drive at the shared frequency / at its new best within 10 %:")
	for i := 0; i < 3; i++ {
		for _, x := range []float64{0.95, 0.99, 1.01, 1.05} {
			c := *q
			*[]*float64{&c.N1, &c.N2, &c.N3}[i] *= x
			m := c.Net()
			s, err := m.At(c.F, c.RL)
			if err != nil {
				return err
			}
			best := 0.0
			for k := -50; k <= 50; k++ {
				z, err := m.At(c.F*(1+float64(k)/500), c.RL)
				if err != nil {
					return err
				}
				best = math.Max(best, m.Most(z, c.RL, -1).Watts)
			}
			fmt.Printf("  coil %d %+.0f %%   %4.0f / %4.0f W\n", i+1, (x-1)*100, m.Most(s, c.RL, -1).Watts, best)
		}
	}
	fmt.Println("\nCoils at the first machine's close spacing, also matched and quarter wave:")
	c := &Quarter{F: 2e6, RL: 1000, Rb: RB, Ro: RO, Rp: RO + 57e-3, NT: 20, N: 10}
	if err := c.Cut(); err != nil {
		return err
	}
	cs, err := c.Net().At(c.F, c.RL)
	if err != nil {
		return err
	}
	fmt.Printf("  at %.0f MHz %.1f W: against %.0f W with the coils spaced apart\n", c.F/1e6, c.Net().Most(cs, c.RL, -1).Watts, r.Watts)
	fmt.Println("\nFiner slices:")
	for _, N := range []int{10, 14, 20} {
		c := *q
		c.N, c.fl, c.po = N, nil, nil
		if err := c.Cut(); err != nil {
			return err
		}
		m := c.Net()
		s, err := m.At(c.F, c.RL)
		if err != nil {
			return err
		}
		fmt.Printf("  %2d slices: turns %.3f, %.3f, %.3f; %.0f W\n", N, c.N1, c.N2, c.N3, m.Most(s, c.RL, -1).Watts)
	}
	return nil
}

// evolveMatched reruns the search for the matched machine from four seeds
// (minutes; run it in Docker).
func evolveMatched(string) error {
	var out [4]string
	var wg sync.WaitGroup
	for i := range out {
		wg.Add(1)
		go func(i int) {
			defer wg.Done()
			q, err := Match{Metres: true, RL: 1000, Pop: 64, Gen: 30, Seed: uint64(i + 1)}.Evolve(context.Background())
			if err != nil {
				out[i] = err.Error()
				return
			}
			n := q.Net()
			s, err := n.At(q.F, q.RL)
			if err != nil {
				out[i] = err.Error()
				return
			}
			r, w := n.Most(s, q.RL, -1), q.Wire()
			out[i] = fmt.Sprintf("%.3f MHz, radii %.1f %.1f %.1f mm, height %.0f mm, NT %.2f, wires %.2f %.2f %.2f m of %.2f: %.0f V %.2f A %.0f W",
				q.F/1e6, q.Rp*1e3, q.Ro*1e3, q.Rb*1e3, q.height()*1e3, q.NT, w[0], w[1], w[2], q.Lambda4(), r.Volts, r.Amps, r.Watts)
		}(i)
	}
	wg.Wait()
	for i, s := range out {
		fmt.Printf("seed %d: %s\n", i+1, s)
	}
	return nil
}
