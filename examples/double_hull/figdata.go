// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Figure data for viz/plot_double_hull.py (go run ./examples/double_hull
// -data examples/double_hull/viz/data):
//
//	ring.csv          gap phasor per section, travelling and standing (1 kW)
//	mp_map.csv        multipactor growth over (V_rf, bias), as-received copper
//	ringup.csv        growth along the ring-up, both coppers, three biases
//	trajectories.csv  the worst-phase electron, impact after impact, unbiased
//	                  and at 500 V bias (positions, impacts, energies, yields)
//	kilpatrick.csv    Kilpatrick's sparking field against frequency
//	ga.csv            the 20 kV GA, best per generation
package main

import (
	"context"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"runtime"
	"strings"
	"sync"

	"github.com/fdamador/kronspice/evo"
)

// Impact is one wall strike of a traced electron.
type Impact struct {
	T     float64 // time [s]
	Wall  int     // 0 inner hull, 1 outer hull
	E     float64 // impact energy [eV]
	Yield float64 // secondaries per primary
}

// Trace follows an electron launched from wall at RF phase t0·f, impact
// after impact, with the same integrator as em.Multipactor (velocity Verlet,
// 400 steps per period, 2 eV emission). It returns the path (t, x) sampled
// every `every` steps and the impacts; it stops after n impacts, at a zero
// yield, or if a flight exceeds 30 periods.
func Trace(d, f, vrf, vdc float64, sey SEY, t0 float64, wall, n, every int) (ts, xs []float64, imps []Impact) {
	w := 2 * math.Pi * f
	k := Qe / (Me * d)
	v0 := math.Sqrt(2 * 2 * Qe / Me)
	dt := 1 / f / 400
	t, wl := t0, wall
	for len(imps) < n {
		x, v := 0.0, v0
		if wl == 1 {
			x, v = d, -v0
		}
		ts, xs = append(ts, t), append(xs, x)
		hit := false
		for step := 0; step < 400*30; step++ {
			a := k * (vdc + vrf*math.Sin(w*t))
			xn := x + v*dt + 0.5*a*dt*dt
			an := k * (vdc + vrf*math.Sin(w*(t+dt)))
			vn := v + 0.5*(a+an)*dt
			if xn <= 0 || xn >= d {
				var frac float64
				w1 := 0
				if xn <= 0 {
					frac = x / (x - xn)
				} else {
					frac, w1 = (d-x)/(xn-x), 1
				}
				vi := v + (vn-v)*frac
				t += frac * dt
				e := 0.5 * Me * vi * vi / Qe
				imps = append(imps, Impact{T: t, Wall: w1, E: e, Yield: sey.Yield(e)})
				ts, xs = append(ts, t), append(xs, float64(w1)*d)
				wl, hit = w1, true
				break
			}
			x, v, t = xn, vn, t+dt
			if step%every == 0 {
				ts, xs = append(ts, t), append(xs, x)
			}
		}
		if !hit || imps[len(imps)-1].Yield <= 0 {
			break
		}
	}
	return ts, xs, imps
}

// WorstPhase scans the 144 launches of em.Multipactor (72 phases from each
// wall) and returns the one with the largest mean yield per impact over 20
// impacts, with that yield.
func WorstPhase(d, f, vrf, vdc float64, sey SEY) (t0 float64, wall int, growth float64) {
	for wl := 0; wl < 2; wl++ {
		for ph := 0; ph < 72; ph++ {
			t := float64(ph) / 72 / f
			_, _, imps := Trace(d, f, vrf, vdc, sey, t, wl, 20, 1<<30)
			if len(imps) < 20 {
				continue
			}
			var sum float64
			for _, im := range imps {
				sum += math.Log(im.Yield)
			}
			if g := math.Exp(sum / 20); g > growth {
				t0, wall, growth = t, wl, g
			}
		}
	}
	return t0, wall, growth
}

func writeCSV(dir, name, header string, rows [][]float64) error {
	var b strings.Builder
	b.WriteString(header + "\n")
	for _, r := range rows {
		for i, v := range r {
			if i > 0 {
				b.WriteByte(',')
			}
			fmt.Fprintf(&b, "%.9g", v)
		}
		b.WriteByte('\n')
	}
	return os.WriteFile(filepath.Join(dir, name), []byte(b.String()), 0o644)
}

// parallel evaluates fn(i) for i < n on all CPUs.
func parallel(n int, fn func(i int)) {
	var wg sync.WaitGroup
	next := make(chan int)
	for w := 0; w < runtime.NumCPU(); w++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			for i := range next {
				fn(i)
			}
		}()
	}
	for i := 0; i < n; i++ {
		next <- i
	}
	close(next)
	wg.Wait()
}

func writeFigData(dir string, target, minRF float64, pop, gens int) error {
	if err := os.MkdirAll(dir, 0o755); err != nil {
		return err
	}
	h := Example()
	f := h.Freq()

	// Ring phasors.
	var ring [][]float64
	rs := map[bool]*Result{}
	for _, st := range []bool{false, true} {
		hh := h
		hh.Standing = st
		r, err := hh.Solve()
		if err != nil {
			return err
		}
		rs[st] = r
	}
	for k := 0; k < h.N; k++ {
		vt, vs := rs[false].V[k], rs[true].V[k]
		ring = append(ring, []float64{float64(k), 2 * math.Pi * float64(k) / float64(h.N), real(vt), imag(vt), real(vs), imag(vs)})
	}
	if err := writeCSV(dir, "ring.csv", "k,theta,trav_re,trav_im,stand_re,stand_im", ring); err != nil {
		return err
	}
	fmt.Printf("ring: f %.4f MHz, travelling %.0f–%.0f V, standing up to %.0f V\n", f/1e6, rs[false].VrfMin, rs[false].VrfMax, rs[true].VrfMax)

	// Multipactor map.
	const nv, nb = 120, 41
	mp := make([][]float64, nv*nb)
	parallel(nv*nb, func(i int) {
		vrf := 20 + float64(i/nb)*(3000-20)/float64(nv-1)
		vdc := float64(i%nb) * 2000 / float64(nb-1)
		g, e := Multipactor(h.Gap, f, vrf, vdc, CopperAsReceived)
		mp[i] = []float64{vrf, vdc, g, e}
	})
	if err := writeCSV(dir, "mp_map.csv", "vrf,vdc,growth,eimpact", mp); err != nil {
		return err
	}

	// Ring-up curves.
	vmax := rs[true].VrfMax
	biases := []float64{0, 250, 500}
	seys := []SEY{CopperAsReceived, CopperConditioned}
	nr := int(math.Ceil(vmax / 10))
	ru := make([][]float64, nr)
	parallel(nr, func(i int) {
		v := vmax * float64(i+1) / float64(nr)
		row := []float64{v}
		for _, s := range seys {
			for _, b := range biases {
				g, _ := Multipactor(h.Gap, f, v, b, s)
				row = append(row, g)
			}
		}
		ru[i] = row
	})
	if err := writeCSV(dir, "ringup.csv", "vrf,recv_0,recv_250,recv_500,cond_0,cond_250,cond_500", ru); err != nil {
		return err
	}

	// Trajectories at the worst unbiased amplitude of the ring-up.
	_, vworst := RingUp(h.Gap, f, rs[false].VrfMax, 0, CopperAsReceived, ringSteps(rs[false].VrfMax))
	var traj [][]float64
	for ci, vdc := range []float64{0, 500} {
		t0, wl, g := WorstPhase(h.Gap, f, vworst, vdc, CopperAsReceived)
		if ci == 1 && g == 0 {
			// Biased: no launch survives 20 impacts; show the unbiased
			// worst launch under the bias instead.
			t0, wl, _ = WorstPhase(h.Gap, f, vworst, 0, CopperAsReceived)
		}
		ts, xs, imps := Trace(h.Gap, f, vworst, vdc, CopperAsReceived, t0, wl, 8, 4)
		pop := 1.0
		ii := 0
		for j := range ts {
			isImp := 0.0
			if ii < len(imps) && ts[j] == imps[ii].T {
				pop *= imps[ii].Yield
				isImp = 1
				ii++
			}
			traj = append(traj, []float64{float64(ci), vdc, vworst, ts[j] - t0, xs[j] / h.Gap, isImp, pop})
		}
		fmt.Printf("trace at %.0f V, bias %.0f V: worst growth %.3f, %d impacts:", vworst, vdc, g, len(imps))
		for _, im := range imps {
			fmt.Printf(" %.0f eV (δ %.2f)", im.E, im.Yield)
		}
		fmt.Println()
	}
	if err := writeCSV(dir, "trajectories.csv", "case,vdc,vrf,t,x_over_d,impact,population", traj); err != nil {
		return err
	}

	// Kilpatrick.
	var kp [][]float64
	for i := 0; i <= 60; i++ {
		fr := math.Pow(10, 6+3*float64(i)/60)
		kp = append(kp, []float64{fr, KilpatrickField(fr)})
	}
	if err := writeCSV(dir, "kilpatrick.csv", "f,E", kp); err != nil {
		return err
	}

	// GA history.
	var ga [][]float64
	obs := func(st *evo.State) error {
		hs := st.History[len(st.History)-1]
		v := st.Best.Values
		ga = append(ga, []float64{float64(hs.Generation), hs.Best, hs.Mean, v[0], math.Round(v[1]), v[2], v[3]})
		return nil
	}
	if _, err := evo.Run(context.Background(), Problem(target, minRF, h), evo.Options{Population: pop, Generations: gens, Seed: 1, Timeout: 120e9}, nil, obs); err != nil {
		return err
	}
	if err := writeCSV(dir, "ga.csv", "gen,best,mean,gap,mode,pin,vdc", ga); err != nil {
		return err
	}
	fmt.Println("wrote", dir)
	return nil
}
