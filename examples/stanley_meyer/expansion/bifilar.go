// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"math"
	"runtime"
	"sync"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

// E4. Meyer's coils wound bifilar (user, 2026-12-01: "let's focus on the
// bifilar coil and the circuit schematics"; "Stanley Meyer converted his
// output coil to a bifilar with the ends connected to create maximum
// current").
//
// Two coils of Fig. 1 are wound bifilar, each in the ways that a winding of
// two strands can be connected:
//
//   - the output (secondary) coil, 600 turns of 36 AWG on the toroid:
//     plain (the patent); bifilar with the strands in series, the end of
//     one joined to the start of the other (Tesla, US 512,340: 600 turns,
//     V/2 between neighbouring turns, so its self-capacitance across the
//     terminals is a quarter of the strand-to-strand capacitance); bifilar
//     with both ends joined, the strands in parallel (two 600-turn strands
//     at one potential: the same inductance, half the resistance, the most
//     current);
//   - the chokes L1 and L2, 100 turns of 24 AWG each: two separate coils
//     (the patent), or one bifilar pair on one 1 in former, wound so the
//     loop current's flux adds (aiding) or cancels (bucking).
//
// Coupling between strands of one former is declared 0.98 (Wheeler's
// current sheet gives 1; the gap between round wires leaves some leakage).
// Strand-to-strand capacitance is two touching enamelled wires,
// πε0εr/acosh(s/d) per metre with εr 2.0 declared (enamel 3.5 and the air
// beside it), times two neighbours per turn.

// Wire diameters, bare and over enamel [m] (NEMA MW 1000, single build).
const (
	d24, s24 = 0.511e-3, 0.56e-3
	d36, s36 = 0.127e-3, 0.152e-3
	epsBif   = 2.0  // declared effective permittivity between strands
	kBif     = 0.98 // declared coupling of two strands on one former
)

// pairC is the capacitance per metre between two touching enamelled wires.
func pairC(d, s float64) float64 { return math.Pi * common.Eps0 * epsBif / math.Acosh(s/d) }

// wheelerL is Wheeler's single-layer solenoid, r and ℓ in inches.
func wheelerL(n, rIn, lenIn float64) float64 { return 1e-6 * rIn * rIn * n * n / (9*rIn + 10*lenIn) }

// BifSec and BifChoke name the windings.
var (
	BifSecs   = []string{"plain", "series", "parallel"}
	BifChokes = []string{"separate", "aiding", "bucking"}
)

// BifSetup is one winding choice applied to Fig. 1.
type BifSetup struct {
	Sec, Choke string
	LLoop      float64 // the chokes' inductance seen by the loop current [H]
	CSec, CBif float64 // secondary self-capacitance, strand-to-strand of the chokes [F]
	SRF        float64 // the chokes' pair self-resonance with CBif [Hz] (0: no CBif)
}

// ApplyBifilar sets the windings on f.
func ApplyBifilar(f common.FuelCell, sec, choke string) (common.FuelCell, BifSetup, error) {
	s := BifSetup{Sec: sec, Choke: choke}
	od, id, h := 1.5*common.Inch, 0.75*common.Inch, 0.25*common.Inch
	turn := 2 * (h + (od-id)/2)
	switch sec {
	case "plain":
	case "series":
		// Two 300-turn strands, two neighbours per turn; V/2 between strands
		// everywhere, so the stored ½·Cbif·(V/2)² is ½·(Cbif/4)·V².
		cb := 2 * pairC(d36, s36) * 300 * turn
		s.CSec = cb / 4
		f.CSec = s.CSec
	case "parallel":
		f.Rs /= 2
	default:
		return f, s, fmt.Errorf("secondary %q", sec)
	}
	strand := 100 * math.Pi * common.Inch
	switch choke {
	case "separate":
		s.LLoop = f.L1 + f.L2
	case "aiding", "bucking":
		lb := wheelerL(100, 0.5, 2*2.2) // each strand spans twice the length
		f.L1, f.L2 = lb, lb
		f.KBif = kBif
		f.CBif = 2 * pairC(d24, s24) * strand
		s.CBif = f.CBif
		f.Bifilar = 1
		s.LLoop = 2 * lb * (1 + kBif)
		if choke == "bucking" {
			f.Bifilar = -1
			s.LLoop = 2 * lb * (1 - kBif)
		}
		// Self-resonance of the pair: its common-mode inductance (the strand
		// pair as one coil, lb(1+k)/2) against the strand capacitance.
		lcm := lb * (1 + kBif) / 2
		s.SRF = 1 / (2 * math.Pi * math.Sqrt(lcm*f.CBif))
	default:
		return f, s, fmt.Errorf("chokes %q", choke)
	}
	return f, s, nil
}

// BifRun is one measured run.
type BifRun struct {
	Cell  string
	Setup BifSetup
	Res   common.Result
	Err   error
	// Start says how the run started. "UIC": double layers pre-charged
	// (common.Run.Steady). "OP": the UIC start failed to converge with the
	// strand capacitance, so the run started from the operating point and
	// charged them itself (on the separate chokes the two starts agree
	// within 0.1 % at 200 cycles, 1 % at 40). "UIC, 128/period": both
	// stalled at the first pulse with 100 steps per period (one step equal
	// to the pulse's rise time, the engine issue in the README), so the run
	// used 128.
	Start string
}

// BifCells are the two cells of Fig. 1's figure: bare in tap water, and
// painted with epoxy in distilled water.
func BifCells() []struct {
	Name string
	Cell common.Cell
} {
	g := common.MeyerExampleI()
	ep := common.EpoxyPaint(50e-6)
	return []struct {
		Name string
		Cell common.Cell
	}{
		{"bare, tap", common.Cell{Geom: g, Water: common.Tap, Iface: common.StainlessDefault()}},
		{"epoxy, distilled", common.Cell{Geom: g, Water: common.Distilled, Coat: &ep}},
	}
}

// RunBifilar runs Example I (26 V, 10 kHz) with every winding on each cell.
func RunBifilar(quick bool) []*BifRun {
	cy, win, per := 200, 40, 100
	if quick {
		cy, win, per = 40, 10, 60
	}
	var jobs []*BifRun
	var runs []common.Run
	for _, c := range BifCells() {
		for _, sec := range BifSecs {
			for _, ch := range BifChokes {
				f, s, err := ApplyBifilar(common.MeyerFig1(c.Cell), sec, ch)
				jobs = append(jobs, &BifRun{Cell: c.Name, Setup: s, Err: err})
				runs = append(runs, common.Run{FuelCell: f, Cycles: cy, Window: win, PerCycle: per})
			}
		}
	}
	ch := make(chan int)
	var wg sync.WaitGroup
	for w := 0; w < runtime.NumCPU(); w++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			for i := range ch {
				if jobs[i].Err != nil {
					continue
				}
				j, r := jobs[i], runs[i]
				j.Start = "UIC"
				j.Res, j.Err = r.Steady(analysis.Options{})
				if j.Err != nil {
					j.Start = "OP"
					j.Res, j.Err = r.Measure(analysis.Options{})
				}
				if j.Err != nil {
					j.Start = "UIC, 128/period"
					r.PerCycle = 128
					j.Res, j.Err = r.Steady(analysis.Options{})
				}
			}
		}()
	}
	for i := range jobs {
		ch <- i
	}
	close(ch)
	wg.Wait()
	return jobs
}
