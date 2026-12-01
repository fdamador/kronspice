// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command bifilar_ladder models a Tesla bifilar coil (US 512,340) as a
// per-turn ladder: each strand is N series inductors, one per turn, with a
// capacitor to ground at every node between them and a capacitor between
// neighbouring turns of the two strands. It is Kron's Schrödinger network
// (Phys. Rev. 67, 39, 1945, Fig. 3) with the shunt inductor removed, plus
// the magnetic coupling of every turn to every other turn (K elements).
//
// Every element value comes from the geometry, so the same ladder covers a
// tube (cone angle 0°), a cone and a flat spiral (90°):
//
//   - turn self-inductance μ0R(ln(8R/r_w) − 2) (Grover 1946, high-frequency);
//   - mutual inductance of every pair of turns from Maxwell's formula for
//     coaxial circles (em.MutualCircles, Treatise art. 701);
//   - capacitance between physically neighbouring wires by the two-wire
//     formula π·ε0εr·(mean circumference)/acosh(p/2r_w), half to each end
//     node pair (as examples/pulsed_bifilar);
//   - capacitance to ground: the tube stands in a grounded can of twice its
//     radius (2πε0/ln 2 per metre of winding), the cone and the spiral above
//     a grounded plane (ε0·projected strip area/height), as pulsed_bifilar;
//   - wire resistance with skin effect at each frequency.
//
// The base terminal a0 is driven against ground, the top terminal is open.
// The sweep reports the input impedance and the top-terminal voltage per
// volt of drive, for the Tesla bifilar winding and for the ordinary winding
// with the same wire positions, and checks the low-frequency inductance
// against Nagaoka's solenoid formula and the ordinary tube's first
// resonance against Medhurst's measured self-capacitance.
//
//	go run ./examples/bifilar_ladder -shape tube -turns 10
package main

import (
	"flag"
	"fmt"
	"log"
	"math"
	"math/cmplx"
	"os"
	"path/filepath"
	"sort"
	"strings"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
	"github.com/fdamador/kronspice/material"
)

// Declared wire and surroundings.
const (
	WireRadius = 0.5e-3 // m (1.0 mm copper)
	Pitch      = 1.4e-3 // m between neighbouring wire centres along the winding surface
	EnamelEps  = 3.0
	R0         = 0.025 // m, radius of the first turn
	PlaneGap   = 0.05  // m from the base of a cone or spiral to its ground plane
)

// Geometry places 2N wire positions along a cone's generatrix at angle
// Alpha from the axis: 0 = tube, π/2 = flat spiral.
type Geometry struct {
	Name    string
	Alpha   float64
	R, Z    []float64
	CGround []float64 // per position [F]
}

// NewGeometry builds positions p = 0 … 2N−1 a pitch apart along the surface.
// The geometry named "tube" stands in its grounded can; every other one,
// including a 0° cone in the angle sweep, faces a plane PlaneGap below its
// base (a tube then sees only its projected edge, so no ground capacitance).
func NewGeometry(name string, alphaDeg float64, positions int) Geometry {
	a := alphaDeg * math.Pi / 180
	g := Geometry{Name: name, Alpha: a}
	for p := 0; p < positions; p++ {
		s := float64(p) * Pitch
		r, z := R0+s*math.Sin(a), s*math.Cos(a)
		g.R = append(g.R, r)
		g.Z = append(g.Z, z)
		var cg float64
		if name == "tube" {
			cg = 2 * math.Pi * em.Eps0 / math.Log(2) * Pitch // grounded can at 2R
		} else {
			cg = em.Eps0 * 2 * math.Pi * r * Pitch * math.Sin(a) / (z + PlaneGap)
		}
		g.CGround = append(g.CGround, cg)
	}
	return g
}

// Ladder is the per-turn network: turn t runs from node t to node t+1.
type Ladder struct {
	G       Geometry
	Bifilar bool
	N       int         // turns per strand; 2N turns, nodes 0 … 2N
	Pos     []int       // physical position of turn t
	L       [][]float64 // turn inductance matrix [H]
	CNode   []float64   // node-to-ground capacitance [F]
	CPair   map[[2]int]float64
}

// NewLadder fills the element values of a Tesla bifilar (strand A on the
// even positions joined at its end to strand B on the odd positions, both
// wound the same way) or an ordinary winding on the same positions.
func NewLadder(g Geometry, n int, bifilar bool) *Ladder {
	nt := 2 * n
	l := &Ladder{G: g, Bifilar: bifilar, N: n, Pos: make([]int, nt), CNode: make([]float64, nt+1), CPair: map[[2]int]float64{}}
	at := make([]int, nt)
	for t := range l.Pos {
		switch {
		case !bifilar:
			l.Pos[t] = t
		case t < n:
			l.Pos[t] = 2 * t
		default:
			l.Pos[t] = 2*(t-n) + 1
		}
		at[l.Pos[t]] = t
	}
	l.L = make([][]float64, nt)
	for i := range l.L {
		l.L[i] = make([]float64, nt)
		for j := range l.L[i] {
			pi, pj := l.Pos[i], l.Pos[j]
			if i == j {
				l.L[i][j] = em.Mu0 * g.R[pi] * (math.Log(8*g.R[pi]/WireRadius) - 2)
			} else {
				l.L[i][j] = em.MutualCircles(g.R[pi], g.R[pj], math.Abs(g.Z[pi]-g.Z[pj]))
			}
		}
	}
	for t := 0; t < nt; t++ {
		cg := g.CGround[l.Pos[t]]
		l.CNode[t] += cg / 2
		l.CNode[t+1] += cg / 2
	}
	for p := 0; p+1 < nt; p++ {
		c := math.Pi * em.Eps0 * EnamelEps * math.Pi * (g.R[p] + g.R[p+1]) / math.Acosh(Pitch/(2*WireRadius))
		ta, tb := at[p], at[p+1]
		for _, e := range [][2]int{{ta, tb}, {ta + 1, tb + 1}} {
			if e[0] == e[1] {
				continue
			}
			if e[0] > e[1] {
				e[0], e[1] = e[1], e[0]
			}
			l.CPair[e] += c / 2
		}
	}
	return l
}

// WireLength is Σ 2πR over the turns.
func (l *Ladder) WireLength() float64 {
	s := 0.0
	for _, p := range l.Pos {
		s += 2 * math.Pi * l.G.R[p]
	}
	return s
}

// TotalL is the terminal inductance at low frequency, Σ L_ij.
func (l *Ladder) TotalL() float64 {
	s := 0.0
	for i := range l.L {
		for j := range l.L[i] {
			s += l.L[i][j]
		}
	}
	return s
}

// node names: a0 … aN, then b1 … bN (b0 is aN, the junction J).
func (l *Ladder) node(k int) string {
	if k <= l.N {
		return fmt.Sprintf("a%d", k)
	}
	return fmt.Sprintf("b%d", k-l.N)
}

func (l *Ladder) turnName(t int) string {
	if !l.Bifilar {
		return fmt.Sprintf("L%d", t+1)
	}
	if t < l.N {
		return fmt.Sprintf("LA%d", t+1)
	}
	return fmt.Sprintf("LB%d", t-l.N+1)
}

// turnResistance is one turn's wire resistance at f with skin effect.
func (l *Ladder) turnResistance(t int, f float64) float64 {
	length := 2 * math.Pi * l.G.R[l.Pos[t]]
	rdc := material.Copper.Resistivity * length / (math.Pi * WireRadius * WireRadius)
	if f <= 0 {
		return rdc
	}
	delta := math.Sqrt(material.Copper.Resistivity / (math.Pi * f * em.Mu0))
	return rdc * math.Max(1, 2*WireRadius/(4*delta))
}

// Build makes the circuit at frequency f (sets the skin-effect resistance).
// With across false the base a0 is driven against ground and the top is
// open (a Tesla secondary fed at its base); with across true the base is
// grounded and the top driven, so the source sees the coil between its two
// terminals (the arrangement of Medhurst's self-capacitance measurements).
func (l *Ladder) Build(f float64, across bool) (*circuit.Circuit, error) {
	b := circuit.NewBuilder("per-turn ladder: " + l.G.Name)
	if across {
		b.Add(circuit.Element{Kind: circuit.VoltageSource, ACMag: 1, Name: "VDRIVE"}, l.node(2*l.N), "0")
		b.Add(circuit.Element{Kind: circuit.VoltageSource, Name: "VBASE"}, "a0", "0")
	} else {
		b.Add(circuit.Element{Kind: circuit.VoltageSource, ACMag: 1, Name: "VDRIVE"}, "a0", "0")
	}
	nt := 2 * l.N
	for t := 0; t < nt; t++ {
		mid := fmt.Sprintf("m%d", t)
		b.Inductor(l.turnName(t), l.node(t), mid, l.L[t][t])
		b.Resistor("R"+l.turnName(t)[1:], mid, l.node(t+1), l.turnResistance(t, f))
	}
	for k := 0; k <= nt; k++ {
		if l.CNode[k] == 0 {
			continue
		}
		b.Capacitor("CG"+l.node(k), l.node(k), "0", l.CNode[k])
	}
	pairs := make([][2]int, 0, len(l.CPair))
	for e := range l.CPair {
		pairs = append(pairs, e)
	}
	sort.Slice(pairs, func(i, j int) bool {
		return pairs[i][0] < pairs[j][0] || pairs[i][0] == pairs[j][0] && pairs[i][1] < pairs[j][1]
	})
	for _, e := range pairs {
		b.Capacitor("CT"+l.node(e[0])+l.node(e[1]), l.node(e[0]), l.node(e[1]), l.CPair[e])
	}
	for i := 0; i < nt; i++ {
		for j := i + 1; j < nt; j++ {
			k := l.L[i][j] / math.Sqrt(l.L[i][i]*l.L[j][j])
			b.Mutual(fmt.Sprintf("K_%s_%s", l.turnName(i), l.turnName(j)), l.turnName(i), l.turnName(j), k)
		}
	}
	return b.Build()
}

// Point is one frequency of the sweep.
type Point struct {
	F, Z, PhaseDeg, Gain float64
}

// Sweep returns |Z_in|, its phase and |V(top)/V(drive)| on a log grid.
func (l *Ladder) Sweep(f0, f1 float64, perDecade int, across bool) ([]Point, error) {
	var out []Point
	n := int(math.Round(math.Log10(f1/f0) * float64(perDecade)))
	top := l.node(2 * l.N)
	for i := 0; i <= n; i++ {
		f := f0 * math.Pow(10, float64(i)/float64(perDecade))
		ckt, err := l.Build(f, across)
		if err != nil {
			return nil, err
		}
		res, err := analysis.AC(ckt, analysis.ACSpec{Variation: "lin", Points: 1, FStart: f, FStop: f}, analysis.Options{})
		if err != nil {
			return nil, err
		}
		iv, ok := res.ElementCurrent("VDRIVE")
		vt, ok2 := res.NodeVoltage(top)
		if !ok || !ok2 {
			return nil, fmt.Errorf("missing result vectors")
		}
		z := -1 / iv[0] // current into the + terminal is −I_source
		out = append(out, Point{F: f, Z: cmplx.Abs(z), PhaseDeg: cmplx.Phase(z) * 180 / math.Pi, Gain: cmplx.Abs(vt[0])})
	}
	return out, nil
}

// Resonances lists |Z| maxima (parallel, anti-resonances) and minima (series).
func Resonances(pts []Point) (par, ser []float64) {
	for i := 1; i+1 < len(pts); i++ {
		if pts[i].Z > pts[i-1].Z && pts[i].Z >= pts[i+1].Z {
			par = append(par, pts[i].F)
		}
		if pts[i].Z < pts[i-1].Z && pts[i].Z <= pts[i+1].Z {
			ser = append(ser, pts[i].F)
		}
	}
	return
}

// Medhurst is the self-capacitance of a single-layer solenoid measured by
// Medhurst (Wireless Engineer 24, 1947), in the fit quoted by Knight (2016,
// §5): C[pF] = D[cm]·(0.1126·ℓ/D + 0.08 + 0.27/√(ℓ/D)).
func Medhurst(d, length float64) float64 {
	x := length / d
	return d * 100 * (0.1126*x + 0.08 + 0.27/math.Sqrt(x)) * 1e-12
}

func writeCSV(path string, pts []Point) error {
	var s strings.Builder
	s.WriteString("f_Hz,Zin_ohm,phase_deg,Vtop_per_V\n")
	for _, p := range pts {
		fmt.Fprintf(&s, "%.6g,%.6g,%.4f,%.6g\n", p.F, p.Z, p.PhaseDeg, p.Gain)
	}
	return os.WriteFile(path, []byte(s.String()), 0o644)
}

// writeNetlist saves the base-driven circuit (resistance at the first
// resonance) as a SPICE netlist with an AC sweep, for ngspice or LTspice.
func writeNetlist(path string, l *Ladder, pts []Point) error {
	par, _ := Resonances(pts)
	f := 1e6
	if len(par) > 0 {
		f = par[0]
	}
	ckt, err := l.Build(f, false)
	if err != nil {
		return err
	}
	fh, err := os.Create(path)
	if err != nil {
		return err
	}
	defer fh.Close()
	return ckt.WriteNetlist(fh, fmt.Sprintf(".ac dec 200 100k %.4g", pts[len(pts)-1].F))
}

// writeAngleSweep writes, for cone angles 0° … 90°, the coupling k between
// the first wire position and every later one (ordinary order, so the
// separation is in wire positions), the k matrix of the bifilar for the
// three named shapes, and the terminal inductance and first resonances.
func writeAngleSweep(dir string, turns int) error {
	np := 2 * turns
	var ks, sum strings.Builder
	ks.WriteString("angle_deg,separation,k_from_first,k_from_middle\n")
	sum.WriteString("angle_deg,L_uH,f1_bifilar_MHz,f1_ordinary_MHz,k_nn_mean,k_all_mean,height_mm,outer_radius_mm\n")
	for a := 0; a <= 90; a += 5 {
		g := NewGeometry("sweep", float64(a), np)
		lo := NewLadder(g, turns, false)
		mid := np/2 - 1
		for d := 1; d < np; d++ {
			km := math.NaN()
			if mid+d < np {
				km = lo.L[mid][mid+d] / math.Sqrt(lo.L[mid][mid]*lo.L[mid+d][mid+d])
			}
			fmt.Fprintf(&ks, "%d,%d,%.6f,%.6f\n", a, d, lo.L[0][d]/math.Sqrt(lo.L[0][0]*lo.L[d][d]), km)
		}
		var knn, kall float64
		var nall int
		for i := 0; i < np; i++ {
			for j := i + 1; j < np; j++ {
				k := lo.L[i][j] / math.Sqrt(lo.L[i][i]*lo.L[j][j])
				kall += k
				nall++
				if j == i+1 {
					knn += k
				}
			}
		}
		f1 := func(bif bool) (float64, error) {
			pts, err := NewLadder(g, turns, bif).Sweep(5e5, 9e7, 300, true)
			if err != nil {
				return 0, err
			}
			par, _ := Resonances(pts)
			if len(par) == 0 {
				return math.NaN(), nil
			}
			return par[0], nil
		}
		fb, err := f1(true)
		if err != nil {
			return err
		}
		fo, err := f1(false)
		if err != nil {
			return err
		}
		fmt.Fprintf(&sum, "%d,%.5f,%.4f,%.4f,%.5f,%.5f,%.3f,%.3f\n", a, lo.TotalL()*1e6, fb/1e6, fo/1e6,
			knn/float64(np-1), kall/float64(nall), g.Z[np-1]*1e3, g.R[np-1]*1e3)
	}
	if err := os.WriteFile(filepath.Join(dir, "k_vs_separation.csv"), []byte(ks.String()), 0o644); err != nil {
		return err
	}
	if err := os.WriteFile(filepath.Join(dir, "angle_sweep.csv"), []byte(sum.String()), 0o644); err != nil {
		return err
	}
	for _, sh := range []struct {
		tag string
		a   float64
	}{{"tube", 0}, {"cone45", 45}, {"flat", 90}} {
		l := NewLadder(NewGeometry(sh.tag, sh.a, np), turns, true)
		var m strings.Builder
		for i := 0; i < np; i++ {
			for j := 0; j < np; j++ {
				if j > 0 {
					m.WriteString(",")
				}
				fmt.Fprintf(&m, "%.6f", l.L[i][j]/math.Sqrt(l.L[i][i]*l.L[j][j]))
			}
			m.WriteString("\n")
		}
		if err := os.WriteFile(filepath.Join(dir, "kmatrix_"+sh.tag+"_bifilar.csv"), []byte(m.String()), 0o644); err != nil {
			return err
		}
	}
	return nil
}

func main() {
	turns := flag.Int("turns", 10, "turns per strand")
	outDir := flag.String("out", "viz", "directory for the sweep CSVs")
	flag.Parse()
	if err := os.MkdirAll(*outDir, 0o755); err != nil {
		log.Fatal(err)
	}
	if err := writeAngleSweep(*outDir, *turns); err != nil {
		log.Fatal(err)
	}
	shapes := []struct {
		tag   string
		alpha float64
	}{{"tube", 0}, {"cone45", 45}, {"flat", 90}}
	for _, s := range shapes {
		g := NewGeometry(s.tag, s.alpha, 2**turns)
		for _, bif := range []bool{true, false} {
			l := NewLadder(g, *turns, bif)
			kind := "ordinary"
			if bif {
				kind = "bifilar"
			}
			lim := em.SpeedOfLight / (10 * 2 * math.Pi * g.R[len(g.R)-1]) // one turn shorter than λ/10
			pts, err := l.Sweep(1e5, math.Min(lim, 1e9), 200, false)
			if err != nil {
				log.Fatal(err)
			}
			acr, err := l.Sweep(1e5, math.Min(lim, 1e9), 200, true)
			if err != nil {
				log.Fatal(err)
			}
			if err := writeCSV(filepath.Join(*outDir, fmt.Sprintf("%s_%s_across.csv", s.tag, kind)), acr); err != nil {
				log.Fatal(err)
			}
			apar, _ := Resonances(acr)
			if bif {
				if err := writeFieldSources(*outDir, l, s.tag); err != nil {
					log.Fatal(err)
				}
				if err := writeNetwork(*outDir, l, s.tag); err != nil {
					log.Fatal(err)
				}
			}
			if err := writeNetlist(filepath.Join(*outDir, fmt.Sprintf("%s_%s.cir", s.tag, kind)), l, pts); err != nil {
				log.Fatal(err)
			}
			if err := writeCSV(filepath.Join(*outDir, fmt.Sprintf("%s_%s.csv", s.tag, kind)), pts); err != nil {
				log.Fatal(err)
			}
			par, ser := Resonances(pts)
			fmt.Printf("%-7s %-8s wire %.3f m, L(Σ) %.3f µH, Z(100 kHz) %.3f Ω, per-turn model valid to %.0f MHz\n",
				s.tag, kind, l.WireLength(), l.TotalL()*1e6, pts[0].Z, lim/1e6)
			fmt.Printf("        base driven, top open:  |Z| maxima (MHz): %s\n                                |Z| minima (MHz): %s\n", mhz(par), mhz(ser))
			fmt.Printf("        across terminals:       |Z| maxima (MHz): %s\n", mhz(apar))
			if s.alpha == 0 {
				length := float64(2**turns) * Pitch
				ln := em.Nagaoka(R0, length, float64(2**turns))
				fmt.Printf("        Nagaoka current sheet L = %.3f µH (ladder/Nagaoka %.3f)\n", ln*1e6, l.TotalL()/ln)
				if !bif {
					cm := Medhurst(2*R0, length)
					fmt.Printf("        Medhurst C_self = %.2f pF → 1/(2π√(L·C)) = %.2f MHz\n", cm*1e12, 1/(2*math.Pi*math.Sqrt(l.TotalL()*cm))/1e6)
				}
			}
		}
	}
}

func mhz(fs []float64) string {
	var s []string
	for i, f := range fs {
		if i == 6 {
			s = append(s, "…")
			break
		}
		s = append(s, fmt.Sprintf("%.2f", f/1e6))
	}
	return strings.Join(s, ", ")
}
