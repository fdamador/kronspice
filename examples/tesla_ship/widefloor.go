// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"encoding/json"
	"fmt"
	"io"
	"math"
)

// The three quartz layers spread over the whole underside of the craft (user,
// 2026-12-23) instead of 1, 2 and 3 m² round the coil's foot. Thicknesses,
// switches and each switch's share of its layer stay as they were.
//
// The plates now reach the hull, so its size matters: the hull is the cutaway's,
// the user's drawing scaled to the 5 m column (floor radius 6 m, mean radius of
// the skirt 4.9 m), and the winding below the deck is respaced to keep Z0. The
// scale and the 10 cm insulation at the rim are declared.
//
// Each layer is a lumped capacitor: its radius is well under a hundredth of a
// wavelength in quartz. Fringing at the rim is left out.

const (
	floorRadius = 6.   // [m]
	rimGap      = 0.1  // [m]
	quartzRho   = 2200 // fused quartz [kg/m³]
)

// WideFloor is the column in the drawn hull with every layer covering the floor.
func WideFloor() LayeredColumn {
	t := DefaultLayeredColumn()
	t.SwapColumn = t.SwapColumn.inHull(wideHull)
	r := floorRadius - rimGap
	for i := range t.Layers {
		t.Layers[i].Area = math.Pi * r * r
	}
	return t
}

// Mass of the layer's quartz [kg].
func (q QuartzLayer) Mass() float64 { return quartzRho * q.Area * q.Thick }

// tuneCases are the switch positions compared before and after.
func tuneCases() []LayerSetting {
	return []LayerSetting{
		{Key: "all", Name: "all 13 closed"},
		{Key: "bottom", Name: "bottom layer only", On: []string{"S-15", "S-6", "S-16"}},
		{Key: "s7", Name: "S-7 alone", On: []string{"S-7"}},
		{Key: "s15", Name: "S-15 alone", On: []string{"S-15"}},
	}
}

func writeWideFloor(out io.Writer) error {
	t, old := WideFloor(), DefaultLayeredColumn()
	lam := 299792458 / math.Sqrt(quartzEps) / t.Freq()
	fmt.Fprintf(out, "Three quartz layers over the whole underside: radius %.3g m in a hull floor of %.3g m; %.2g of a wavelength in quartz\n", floorRadius-rimGap, floorRadius, (floorRadius-rimGap)/lam)
	m := 0.
	for i, q := range t.Layers {
		m += q.Mass()
		fmt.Fprintf(out, "  %-6s layer: %.4g m² (was %.3g), %.4g mm, %.4g nF (was %.4g), %.3g t of quartz\n", q.Name, q.Area, old.Layers[i].Area, q.Thick*1e3, q.C()*1e9, old.Layers[i].C()*1e9, q.Mass()/1e3)
		for _, g := range q.Seg {
			fmt.Fprintf(out, "      %-5s %.4g m², %.4g nF\n", g.Switch, q.Area*g.Share, q.C()*g.Share*1e9)
		}
	}
	all := LayerSetting{}
	fmt.Fprintf(out, "  together %.4g nF (was %.4g), %.3g t of quartz (was %.2g)\n", t.CFloor(all)*1e9, old.CFloor(all)*1e9, m/1e3, (old.Layers[0].Mass()+old.Layers[1].Mass()+old.Layers[2].Mass())/1e3)

	fmt.Fprintf(out, "\ntuning with an open top: the coil by itself %.2f kHz (was %.2f, in the 2 m hull)\n", t.Freq()/1e3, old.Freq()/1e3)
	for _, s := range tuneCases() {
		for _, x := range []struct {
			n string
			t LayeredColumn
		}{{"wide", t}, {"was", old}} {
			f0 := x.t.Freq()
			sp, err := x.t.Sweep(s, 0.995*f0, 1.25*f0, 5101)
			if err != nil {
				return err
			}
			p := sp.Peak(0, 1e9)
			c := x.t.CFloor(s)
			fmt.Fprintf(out, "  %-18s %-4s %8.4g nF: %.3f kHz (%+.2f %%; formula %.3f), step-up %.0f\n", s.Name, x.n, c*1e9, sp.F[p]/1e3, (sp.F[p]/f0-1)*100, x.t.Tuned(c)/1e3, sp.Top[p])
		}
	}
	fmt.Fprintf(out, "  the resonance is %.2f kHz wide\n", t.Freq()/t.Q/1e3)
	q := QuartzLayer{Thick: t.Layers[2].Thick}
	need := func(c float64) float64 { return c * q.Thick / (quartzEps * pcEps0) }
	fmt.Fprintf(out, "  a switched piece of the bottom layer as strong as the old S-15 (%.3g nF) would be %.2g m²\n", old.CFloor(tuneCases()[3])*1e9, need(old.CFloor(tuneCases()[3])))

	if err := ballShip(out, t); err != nil {
		return err
	}
	fmt.Fprintln(out)
	return twoBallsReport(out, t)
}

// writeWideFloorJSON writes the change-over and the spectra for
// viz/ship_cutaway.py.
func writeWideFloorJSON(out io.Writer) error {
	w, err := twoBallsOn(WideFloor(), 20e3)
	if err != nil {
		return err
	}
	doc := map[string]any{"swap": w.Swap()}
	for _, x := range []struct {
		n string
		t LayeredColumn
	}{{"wide", WideFloor()}, {"old", DefaultLayeredColumn()}} {
		f0 := x.t.Freq()
		m := map[string]any{"f0": f0}
		for _, s := range append(tuneCases(), LayerSetting{Key: "globe", TopLoad: w.z0()}) {
			sp, err := x.t.Sweep(s, 0.98*f0, 1.22*f0, 2401)
			if err != nil {
				return err
			}
			m[s.Key] = map[string]any{"F": sp.F, "Top": sp.Top}
		}
		doc[x.n] = m
	}
	return json.NewEncoder(out).Encode(doc)
}

func (t TwoBalls) z0() float64 { _, _, z, _ := t.Up.Line(); return z }
