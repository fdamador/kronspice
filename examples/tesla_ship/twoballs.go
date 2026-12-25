// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"encoding/json"
	"fmt"
	"io"
	"math"
	"math/cmplx"
)

// A plasma ball and a primary at each end of the Tesla column (user decision,
// 2026-12-23): the top ball lit and the bottom primary on for up, the bottom
// ball lit and the top primary on for down, one ball at a time. The user's first
// question, sharing the load between two lit balls, is the compared case.
//
// Each end has a change-over switch that connects either its primary or its
// ball between the coil's end and the return (hull at the top, quartz layers at
// the foot); the other is disconnected. The switches and the igniter's power
// are declared. The column runs on all three quartz layers.

const (
	igniterW = 20e3 // igniter's power into the gas [W], declared
	swapHold = 0.1  // first direction [s]
	swapBack = 0.6  // second change-over [s]
	swapStop = 1.1
)

// TwoBalls is the column with both ends fitted alike.
type TwoBalls struct {
	Up, Down       PlasmaColumn
	TabUp, TabDown BallTable
}

// NewTwoBalls sizes both balls for the given power [W] and solves both directions.
func NewTwoBalls(power float64) (TwoBalls, error) { return twoBallsOn(DefaultLayeredColumn(), power) }

func twoBallsOn(q LayeredColumn, power float64) (t TwoBalls, err error) {
	c := plasmaColumnOn(q.SwapColumn)
	c.CFloor = q.CFloor(LayerSetting{})
	_, _, z0, _ := c.Line()
	c.Ball.Power = power
	c.Ball.Match(z0)
	c.VFwd = math.Sqrt(2 * z0 * power)
	t.Up, t.Down = c, c
	t.Down.Down = true
	if t.TabUp, err = t.Up.Table(); err != nil {
		return t, err
	}
	t.TabDown, err = t.Down.Table()
	return t, err
}

// IgniteTime is how long a power takes the ball's gas from 300 K to T [s].
func (p PlasmaBall) IgniteTime(power, T float64) float64 {
	const dt = 1e-5
	x, t := 300., 0.
	for x < T {
		w, l := p.Losses(x)
		dx := dt * (power - w - l) / (p.vol() * argonRhoCp(x))
		if dx <= 0 {
			return math.Inf(1)
		}
		x += dx
		t += dt
	}
	return t
}

// SwapBalls is a run through up, down and up again.
type SwapBalls struct {
	Time, TTop, TBot []float64
	Mean, Lo, Hi     []float64 // flow at mid-height, up positive [W]
	State            []string  // up, down or lighting
	Lit              []float64 // when each igniter finished [s]
}

// Swap runs it with the primaries' voltage fixed.
func (t TwoBalls) Swap() SwapBalls {
	const dt = 2e-5
	var r SwapBalls
	T := [2]float64{t.Up.Ball.T0, 300} // top, bottom
	lit, on := true, 0
	for n := 0; float64(n)*dt <= swapStop; n++ {
		now := float64(n) * dt
		want := 0
		if now >= swapHold && now < swapBack {
			want = 1
		}
		if want != on {
			on, lit = want, T[want] >= ballSeed
		}
		if !lit && T[on] >= ballSeed {
			lit = true
			r.Lit = append(r.Lit, now)
		}
		c, tab := t.Up, t.TabUp
		if on == 1 {
			c, tab = t.Down, t.TabDown
		}
		k := c.VFwd * c.VFwd
		p := tab.at(T[on])
		if n%25 == 0 {
			s := "lighting"
			var m, lo, hi float64
			if lit {
				s = [2]string{"up", "down"}[on]
				m, lo, hi = k*p.Mean, k*p.Lo, k*p.Hi
			}
			r.Time = append(r.Time, now)
			r.TTop = append(r.TTop, T[0])
			r.TBot = append(r.TBot, T[1])
			r.Mean = append(r.Mean, m)
			r.Lo = append(r.Lo, lo)
			r.Hi = append(r.Hi, hi)
			r.State = append(r.State, s)
		}
		for j := range T {
			in := 0.
			if j == on {
				in = igniterW
				if lit {
					in = k * p.Ball
				}
			}
			w, l := c.Ball.Losses(T[j])
			T[j] = math.Max(300, T[j]+dt*(in-w-l)/(c.Ball.vol()*argonRhoCp(T[j])))
		}
	}
	return r
}

// zTank is the ball with its coil and capacitor [Ω].
func (p PlasmaBall) zTank(T float64) complex128 {
	rc, rp, l := p.branch(T)
	w := 2 * math.Pi * p.F
	return 1 / (complex(0, w*p.C) + 1/complex(rc+rp, w*l))
}

// Shared is the state with both balls lit and the primary at the foot.
type Shared struct {
	T         [2]float64 // top, bottom [K]
	Ball      [2]float64 // power into each [W]
	In        float64    // from the primary [W]
	Foot      float64    // peak volts at the foot [V]
	Mean      float64    // flow at mid-height [W]
	Lo, Hi    float64
	Reflected float64
}

// share solves the two balls in parallel on a primary of EMF e behind z: the
// column and top ball are Zin of the table, the foot's ball is its own tank.
func (t TwoBalls) share(T [2]float64, e, z float64) Shared {
	c := t.Up
	_, _, z0, _ := c.Line()
	// Zin has to be interpolated with the powers, so solve near T in the table
	i := int(math.Min(math.Max((T[0]-t.TabUp[0].T)/50, 0), float64(len(t.TabUp)-2)))
	u := math.Min(math.Max((T[0]-t.TabUp[i].T)/50, 0), 1)
	zin := t.TabUp[i].Zin*complex(1-u, 0) + t.TabUp[i+1].Zin*complex(u, 0)
	p := t.TabUp.at(T[0])
	zb := c.Ball.zTank(math.Max(T[1], 3000))
	zp := zin * zb / (zin + zb)
	v := complex(e, 0) * zp / (zp + complex(z, 0))
	one := cmplx.Abs(2 * zin / (zin + complex(z0, 0))) // foot volts per volt of forward wave
	k := math.Pow(cmplx.Abs(v)/one, 2)
	rc, rp, _ := c.Ball.branch(math.Max(T[1], 3000))
	pb := real(1/zb) * math.Pow(cmplx.Abs(v), 2) / 2
	return Shared{T: T, Ball: [2]float64{k * p.Ball, pb * rp / (rp + rc)}, In: k*p.In + pb,
		Foot: cmplx.Abs(v), Mean: k * p.Mean, Lo: k * p.Lo, Hi: k * p.Hi, Reflected: p.Refl}
}

// Share runs both balls' temperatures from T for stop seconds.
func (t TwoBalls) Share(T [2]float64, e, z, stop float64) Shared {
	const dt = 2e-5
	b := t.Up.Ball
	for n := 0; float64(n)*dt < stop; n++ {
		s := t.share(T, e, z)
		for j := range T {
			w, l := b.Losses(T[j])
			T[j] = math.Max(300, T[j]+dt*(s.Ball[j]-w-l)/(b.vol()*argonRhoCp(T[j])))
		}
	}
	return t.share(T, e, z)
}

// openFoot is the foot impedance of the column on the quartz layers with its
// top open (both top units disconnected) [Ω], with the top's volts and the
// deck's mean and swing of power per foot ampere.
func (c PlasmaColumn) openFoot() (z complex128, top, mean, swing float64) {
	l1, c1, _, _ := c.Line()
	l2, c2, _, _ := c.above().Line()
	f := c.Ball.F
	w := 2 * math.Pi * f
	v, i := complex(1, 0), complex(0, 0) // march down from the open top
	n := 4000
	dz := c.Len / float64(n)
	for k := n - 1; k >= 0; k-- {
		if k == n/2-1 {
			mean, swing = real(v*cmplx.Conj(i))/2, cmplx.Abs(v*i)/2
		}
		l, cc := l1, c1
		if (float64(k)+0.5)*dz > c.Deck {
			l, cc = l2, c2
		}
		i += complex(0, w*cc*dz/2) * v
		v += complex(w*l*dz/c.Q, w*l*dz) * i
		i += complex(0, w*cc*dz/2) * v
	}
	a := cmplx.Abs(i)
	return v/i + 1/complex(0, w*c.CFloor), 1 / a, mean / a / a, swing / a / a
}

func sharedLine(out io.Writer, name string, s Shared) {
	fmt.Fprintf(out, "  %s: top %.0f K %.2f kW, bottom %.0f K %.2f kW; primary puts in %.2f kW at %.1f kV; flow %+.2f to %+.2f kW, mean %+.2f\n",
		name, s.T[0], s.Ball[0]/1e3, s.T[1], s.Ball[1]/1e3, s.In/1e3, s.Foot/1e3, s.Lo/1e3, s.Hi/1e3, s.Mean/1e3)
}

func writeTwoBalls(out io.Writer) error { return twoBallsReport(out, DefaultLayeredColumn()) }

func twoBallsReport(out io.Writer, q LayeredColumn) error {
	t, err := twoBallsOn(q, 20e3)
	if err != nil {
		return err
	}
	b := t.Up.Ball
	k := t.Up.VFwd * t.Up.VFwd
	fmt.Fprintf(out, "A plasma ball and a primary at each end, one ball lit at a time; all three quartz layers, %.4g nF\n", t.Up.CFloor*1e9)
	fmt.Fprintf(out, "  both balls alike: %.0f turns, %.3g pF, %.3g kW, held near %.0f K\n", b.Turns, b.C*1e12, b.Power/1e3, b.T0)
	for _, x := range []struct {
		n string
		t BallTable
	}{{"up,   top ball lit, bottom primary on", t.TabUp}, {"down, bottom ball lit, top primary on", t.TabDown}} {
		p := x.t.at(b.T0)
		fmt.Fprintf(out, "  %s: flow %+.3f to %+.3f kW, mean %+.2f; largest against it anywhere %.2g kW; primary puts in %.2f kW, ball takes %.2f kW; reflected wave %.2g %%\n",
			x.n, k*p.Lo/1e3, k*p.Hi/1e3, k*p.Mean/1e3, k*p.Down/1e3, k*p.In/1e3, k*p.Ball/1e3, 100*p.Refl)
	}

	fmt.Fprintf(out, "\nchange-over: up, down from %.0f ms, up again from %.0f ms; igniter %.3g kW to %.0f K, primaries off meanwhile\n", swapHold*1e3, swapBack*1e3, igniterW/1e3, ballSeed)
	r := t.Swap()
	for _, ms := range []float64{99, 150, 300, 340, 350, 380, 599, 800, 1099} {
		i := int(ms / 0.5)
		fmt.Fprintf(out, "  %4.0f ms %-8s: top ball %5.0f K, bottom ball %5.0f K; flow %+7.2f to %+7.2f kW, mean %+7.2f\n",
			r.Time[i]*1e3, r.State[i], r.TTop[i], r.TBot[i], r.Lo[i]/1e3, r.Hi[i]/1e3, r.Mean[i]/1e3)
	}
	for j, at := range r.Lit {
		from := []float64{swapHold, swapBack}[j]
		full, clean := 0., 0.
		for i, x := range r.Time {
			if x < at {
				continue
			}
			if full == 0 && math.Abs(r.Mean[i]) > 0.95*20e3 {
				full = x
			}
			if clean == 0 && math.Min(math.Abs(r.Lo[i]), math.Abs(r.Hi[i])) < 0.01*20e3 {
				clean = x
			}
		}
		fmt.Fprintf(out, "  change-over %d: igniter takes %.0f ms; flow above 95 %% of 20 kW after %.0f ms; one-way (under 1 %% back) after %.0f ms\n", j+1, (at-from)*1e3, (full-from)*1e3, (clean-from)*1e3)
	}
	fmt.Fprintf(out, "  igniter time from cold against its power:")
	for _, p := range []float64{5e3, 10e3, 20e3, 50e3, 100e3} {
		fmt.Fprintf(out, " %.0f kW %.0f ms;", p/1e3, b.IgniteTime(p, ballSeed)*1e3)
	}
	T, off := b.T0, 0.
	for T > ballSeed {
		w, l := b.Losses(T)
		T -= 1e-5 * (w + l) / (b.vol() * argonRhoCp(T))
		off += 1e-5
	}
	fmt.Fprintf(out, "\n  a ball switched off is still at %.0f K after %.0f ms: swapping back before that needs no igniter\n", ballSeed, off*1e3)

	fmt.Fprintf(out, "\nsharing the load: primary at the foot, both balls lit (after 0.5 s)\n")
	h, err := twoBallsOn(q, 10e3)
	if err != nil {
		return err
	}
	_, _, z0, _ := h.Up.Line()
	hb := h.Up.Ball
	fmt.Fprintf(out, "  balls made for 10 kW: %.0f turns, %.3g pF, %.0f K; coil at %.3g kV\n", hb.Turns, hb.C*1e12, hb.T0, h.Up.VFwd/1e3)
	src := z0 / 2 // the primary matched to both
	start := [2]float64{ballSeed + 500, ballSeed + 500}
	sharedLine(out, "made for 10 kW each, coil at 19.5 kV", h.Share(start, 2*h.Up.VFwd, src, 0.5))
	hot := [2]float64{b.T0, b.T0}
	sharedLine(out, "the 20 kW balls at 19.5 kV", t.Share(hot, 2*h.Up.VFwd, src, 0.5))

	fmt.Fprintf(out, "\nall of the load at the foot, beside the primary, top open\n")
	zf, up, mean, swing := t.Up.openFoot()
	par := zf * b.zTank(b.T0) / (zf + b.zTank(b.T0))
	v := cmplx.Abs(complex(2*t.Up.VFwd, 0) * par / (par + complex(z0, 0)))
	i := v / cmplx.Abs(zf)
	pb := v * v / 2 * real(1/b.zTank(b.T0))
	fmt.Fprintf(out, "  the open coil is at its quarter wave: %.0f Ω at the foot against the ball's %.0f Ω, so it takes the current\n", cmplx.Abs(zf), cmplx.Abs(b.zTank(b.T0)))
	fmt.Fprintf(out, "  same primary: foot at %.3g kV, ball gets %.3g W of the 20 kW it needs and goes out; flow at the deck %+.3g to %+.3g kW, mean %.3g kW (lost in the winding above); top at %.3g kV\n", v/1e3, pb, i*i*(mean-swing)/1e3, i*i*(mean+swing)/1e3, i*i*mean/1e3, i*up/1e3)
	i = t.Up.VFwd / cmplx.Abs(zf)
	fmt.Fprintf(out, "  holding the foot at 27.6 kV to keep the ball lit: %.3g A, top at %.3g MV, %.3g MW lost in the winding\n", i, i*up/1e6, i*i/2*real(zf)/1e6)
	return nil
}

// writeTwoBallsJSON writes the change-over for viz/ship_cutaway.py.
func writeTwoBallsJSON(out io.Writer) error {
	t, err := NewTwoBalls(20e3)
	if err != nil {
		return err
	}
	return json.NewEncoder(out).Encode(t.Swap())
}
