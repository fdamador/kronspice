// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Command higgs_field builds the Higgs field of a YouTube short (PiFerret,
// "What the Higgs Boson Really Is", 25 December 2026) as circuits, and checks
// the short's statements one by one. This is the standard account. Part 10
// sets its vortex beside Tewari's space-vortex electron (hypothesis H13).
//
//	Part 1  the bowl and the hat: three identical branches in delta
//	Part 2  the fall: symmetry kept by the law, lost by the state
//	Part 3  across the valley: the ringing, and how its pitch drops when loud
//	Part 4  along the valley: free, a three-phase set
//	Part 5  the hat from passive parts: Josephson junctions at phase π
//	Part 6  the free motion absorbed: light becomes heavy
//	Part 7  W, Z and photon
//	Part 8  the electron's mass and the size of the atom
//	Part 9  what the field weighs
//	Part 10 the field wound round a point: a void opens (beside H13)
package main

import (
	"encoding/csv"
	"flag"
	"fmt"
	"math"
	"os"
	"path/filepath"
	"strconv"

	"github.com/fdamador/kronspice/device"
)

// Measured values. PDG 2026 gauge and Higgs boson summary table; PDG 2024
// quark summary table (MS-bar, 2 GeV); PDG 2025 electroweak review (G_F and
// α at the Z); CODATA 2022 for the electron, proton and Bohr radius.
const (
	MHiggs   = 125.13 // ± 0.11 GeV
	GHiggs   = 3.0e-3 // +1.5 −0.7 MeV, assumes equal on- and off-shell couplings
	MWmeas   = 80.3625
	MZmeas   = 91.1879
	GF       = 1.1663785e-5 // GeV⁻²
	AlphaInv = 127.930      // α̂⁻¹(M_Z)
	MeMeV    = 0.51099895069
	MpMeV    = 938.27208943
	A0nm     = 0.0529177210544
	HartEV   = 27.211386245981
	MuMeV    = 2.16
	MdMeV    = 4.70
	HbarGeVs = 6.582119569e-25
)

// VEV is the field strength in the valley [GeV].
func VEV() float64 { return 1 / math.Sqrt(math.Sqrt2*GF) }

func main() {
	out := flag.String("data", "", "directory for the figures' CSV files")
	flag.Parse()
	if err := run(*out); err != nil {
		fmt.Fprintln(os.Stderr, "higgs_field:", err)
		os.Exit(1)
	}
}

func save(dir, name string, head []string, rows [][]float64) error {
	if dir == "" {
		return nil
	}
	f, err := os.Create(filepath.Join(dir, name))
	if err != nil {
		return err
	}
	w := csv.NewWriter(f)
	_ = w.Write(head)
	for _, r := range rows {
		s := make([]string, len(r))
		for i, x := range r {
			s[i] = strconv.FormatFloat(x, 'g', 8, 64)
		}
		_ = w.Write(s)
	}
	w.Flush()
	if err := w.Error(); err != nil {
		f.Close()
		return err
	}
	return f.Close()
}

func run(dir string) error {
	v := VEV()
	h := NewHat(MHiggs, v)
	deg := 180 / math.Pi
	T := 2 * math.Pi / h.Wh

	fmt.Println("Scale: 1 GeV of mass = 1 kHz of ringing; 1 GeV of field = 1 microweber.")
	fmt.Printf("\nPart 1. Three equal branches in delta\n")
	fmt.Printf("  v = %.3f GeV; mu = m_h/sqrt2 = %.2f GeV; lambda = m_h^2/2v^2 = %.4f\n", v, MHiggs/math.Sqrt2, MHiggs*MHiggs/(2*v*v))
	fmt.Printf("  branch: C = %.0f nF, reactor i = a*phi + b*phi^3 with 1/a = %.4f mH, b = %.4g A/Wb^3\n", h.C*1e9, 1e3/h.A, h.B)
	worst := 0.0
	ref := sumU(h, h.V, 0)
	for i := 0; i < 360; i++ {
		worst = math.Max(worst, math.Abs(sumU(h, h.V, float64(i)/deg)/ref-1))
	}
	two := twoAxis(h)
	fmt.Printf("  energy round the valley, summed branch by branch: varies by %.1e (two branches at right angles: by %.0f %%)\n", worst, 100*two)
	fmt.Printf("  depth of the valley below the peak: %.4g J\n", -h.U(h.V, 0, -1))
	bowl, err := h.Run(false, 0, Start{X: 0.01 * h.V}, 12*T, T/400)
	if err != nil {
		return err
	}
	fmt.Printf("  bowl (+): rings about zero at %.3f kHz (mu = %.3f)\n", Tone(bowl.T, bowl.X, 0)/1e3, MHiggs/math.Sqrt2)

	fmt.Printf("\nPart 2. The fall from the peak (nudge 0.001 v, loss resistors)\n")
	const nd = 12
	r := 2.0 / (h.Wh * h.C) // Q about 2 across the valley
	var fall [][]float64
	var worstR, worstTh, worstE, worstL float64
	for i := 0; i < nd; i++ {
		th := 2*math.Pi*float64(i)/nd + 0.13
		tr, err := h.Run(true, r, Start{X: 1e-3 * h.V * math.Cos(th), Y: 1e-3 * h.V * math.Sin(th)}, 25*T, T/200)
		if err != nil {
			return err
		}
		n := len(tr.T) - 1
		rad, ang := math.Hypot(tr.X[n], tr.Y[n])/h.V, math.Atan2(tr.Y[n], tr.X[n])
		worstR = math.Max(worstR, math.Abs(rad-1))
		worstTh = math.Max(worstTh, math.Abs(math.Remainder(ang-th, 2*math.Pi)))
		drop := h.U(tr.X[0], tr.Y[0], -1) - h.U(tr.X[n], tr.Y[n], -1)
		worstE = math.Max(worstE, math.Abs(tr.W.Ledger.EnergyDissipated/drop-1))
		worstL = math.Max(worstL, math.Abs(tr.W.Ledger.IntegrationMismatch)/tr.W.Ledger.EnergyDissipated)
		for j := 0; j <= n; j += 10 {
			fall = append(fall, []float64{float64(i), tr.T[j] * 1e6, tr.X[j] / h.V, tr.Y[j] / h.V})
		}
	}
	if err := save(dir, "fall.csv", []string{"run", "t_us", "x", "y"}, fall); err != nil {
		return err
	}
	fmt.Printf("  %d directions: every run ends at |field| = v (to %.1e), pointing where it was nudged (to %.1e deg)\n", nd, worstR, worstTh*deg)
	fmt.Printf("  heat in the resistors = energy of the fall, to %.1e; energy ledger closes to %.1e of the heat\n", worstE, worstL)

	fmt.Printf("\nPart 3. Across the valley\n")
	fmt.Println("  swing/v   circuit kHz   exact kHz   small-swing law")
	var ring [][]float64
	for _, e := range []float64{0.01, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35} {
		tr, err := h.Run(true, 0, Start{X: (1 + e) * h.V}, 30*T, T/800)
		if err != nil {
			return err
		}
		f, ex := Tone(tr.T, tr.X, h.V)/1e3, h.ExactRing(e)/1e3
		lo, hi := h.V*math.Sqrt(2-(1+e)*(1+e)), (1+e)*h.V
		amp := (hi - lo) / 2 / h.V
		law := MHiggs * (1 - 0.75*amp*amp)
		fmt.Printf("  %.2f      %8.3f     %8.3f     %8.3f\n", e, f, ex, law)
		ring = append(ring, []float64{e, amp, f, ex, law})
		if e == 0.1 {
			var w [][]float64
			for j := range tr.T {
				if j%8 == 0 && tr.T[j] < 6*T {
					w = append(w, []float64{tr.T[j] * 1e6, tr.X[j]/h.V - 1})
				}
			}
			if err := save(dir, "ringing.csv", []string{"t_us", "h"}, w); err != nil {
				return err
			}
		}
	}
	if err := save(dir, "pitch.csv", []string{"release", "amp", "circuit", "exact", "law"}, ring); err != nil {
		return err
	}
	fmt.Printf("  real boson: %.4g Hz; width 3.0 MeV gives Q = %.0f and a lifetime of %.1e s\n",
		MHiggs/(2*math.Pi*HbarGeVs), MHiggs/GHiggs, HbarGeVs/GHiggs)

	fmt.Printf("\nPart 4. Along the valley\n")
	om := h.Wh / 40
	rc := h.V * math.Sqrt(1+2*om*om/(h.Wh*h.Wh)) // radius where the turn is steady
	tr, err := h.Run(true, 0, Start{X: rc, VY: om * rc}, 80*T, T/200)
	if err != nil {
		return err
	}
	var rmin, rmax = math.Inf(1), 0.0
	turn, prev := 0.0, math.Atan2(tr.Y[0], tr.X[0])
	var phase [][]float64
	va, _ := tr.W.NodeVoltage("a")
	vb, _ := tr.W.NodeVoltage("b")
	for j := range tr.T {
		rad := math.Hypot(tr.X[j], tr.Y[j])
		rmin, rmax = math.Min(rmin, rad), math.Max(rmax, rad)
		a := math.Atan2(tr.Y[j], tr.X[j])
		turn += math.Remainder(a-prev, 2*math.Pi)
		prev = a
		if j%40 == 0 {
			phase = append(phase, []float64{tr.T[j] * 1e6, va[j] - vb[j], vb[j], -va[j]})
		}
	}
	if err := save(dir, "threephase.csv", []string{"t_us", "v0", "v1", "v2"}, phase); err != nil {
		return err
	}
	fmt.Printf("  pushed to %.4f kHz it turns at %.4f kHz, radius steady to %.1e; the three branch voltages are a balanced three-phase set\n",
		om/(2*math.Pi)/1e3, turn/(2*math.Pi)/tr.T[len(tr.T)-1]/1e3, rmax/rmin-1)
	fmt.Println("  any slower push gives a slower turn: no lowest frequency, so no mass")

	if err := junctionPart(dir); err != nil {
		return err
	}

	fmt.Printf("\nPart 6. The free motion absorbed (24 cells, AC resonances)\n")
	ch := Chain{N: 24, L: 1e-3, C0: 1e-9}
	ch.M = 0.5 / math.Sqrt(ch.L*ch.C0)
	unit := ch.M / (2 * math.Pi)
	var disp [][]float64
	for w := Goldstone; w <= Transverse; w++ {
		c, err := ch.Build(w)
		if err != nil {
			return err
		}
		res, err := Resonances(c, "a0", 0.02*unit, 4.5*unit, 9000)
		if err != nil {
			return err
		}
		// A uniform motion (m = 0) exists only where the shunt inductor
		// holds it; elsewhere it is a free drift at zero frequency.
		first := 1
		if w == Transverse {
			first = 0
		}
		bad := 0.0
		for i, f := range res {
			ex := ch.Exact(w, i+first)
			bad = math.Max(bad, math.Abs(f/ex-1))
			disp = append(disp, []float64{float64(w), float64(i+first) / float64(ch.N), f / unit, ex / unit})
		}
		kd, err := KronCheck(c, []float64{0.37 * unit, 1.51 * unit, 2.93 * unit})
		if err != nil {
			return err
		}
		fmt.Printf("  %-32s %2d resonances, lowest %.4f m; formula met to %.1e; Kron node form = MNA to %.1e\n", w, len(res), res[0]/unit, bad, kd)
	}
	if err := save(dir, "dispersion.csv", []string{"wave", "k", "circuit", "exact"}, disp); err != nil {
		return err
	}
	fmt.Println("  two kinds of light + one valley motion = one heavy particle with three directions of swing")

	fmt.Printf("\nPart 7. W, Z and photon\n")
	ew := Predict(AlphaInv, v, MZmeas)
	fmt.Printf("  in: 1/alpha = %.3f, v = %.3f GeV, m_Z = %.4f GeV\n", AlphaInv, v, MZmeas)
	fmt.Printf("  capacitors: W %.4f nF, B %.4f nF, together %.4f nF = 1/e^2; three inductors of %.4f mH\n",
		ew.CW*ew.K*1e9, ew.CB*ew.K*1e9, (ew.CW+ew.CB)*ew.K*1e9, ew.inductor()*1e3)
	cw, err := ew.Build("w1")
	if err != nil {
		return err
	}
	fw, err := Resonances(cw, "w1", 1e3, 2e5, 400)
	if err != nil {
		return err
	}
	cz, err := ew.Build("w3")
	if err != nil {
		return err
	}
	fz, err := Resonances(cz, "w3", 1e3, 2e5, 400)
	if err != nil {
		return err
	}
	if len(fw) != 1 || len(fz) != 1 {
		return fmt.Errorf("expected one W and one Z tone, got %d and %d", len(fw), len(fz))
	}
	b1, err := susceptance(cz, "w3", []float64{10})
	if err != nil {
		return err
	}
	fmt.Printf("  circuit: W rings at %.3f kHz (tree %.3f; measured %.4f GeV, %+.2f %%), Z at %.4f kHz\n",
		fw[0]/1e3, ew.MW, MWmeas, 100*(fw[0]/1e3/MWmeas-1), fz[0]/1e3)
	fmt.Printf("  photon: at 10 Hz the W3-B pair is one capacitor of %.4f nF, and the Z is the only ringing from 1 to 200 kHz\n", b1[0]/(2*math.Pi*10)*1e9)
	fmt.Printf("  sin^2(theta_W) = C_W/(C_W + C_B) = %.4f; 1 - m_W^2/m_Z^2 from the measured masses = %.4f\n", ew.Sin2, 1-MWmeas*MWmeas/(MZmeas*MZmeas))
	var vs [][]float64
	for _, x := range []float64{0.1, 0.25, 0.5, 0.75, 1, 1.25} {
		e2 := ew
		e2.V = x * v
		var f [2]float64
		for i, n := range []string{"w1", "w3"} {
			c, err := e2.Build(n)
			if err != nil {
				return err
			}
			r, err := Resonances(c, n, 1e3, 2e5, 400)
			if err != nil {
				return err
			}
			f[i] = r[0] / 1e3
		}
		vs = append(vs, []float64{x * v, f[0], f[1]})
	}
	if err := save(dir, "wz_vs_v.csv", []string{"v", "w", "z"}, vs); err != nil {
		return err
	}
	fmt.Printf("  field at a tenth of v: W %.3f, Z %.3f kHz (both proportional to v)\n", vs[0][1], vs[0][2])

	fmt.Printf("\nPart 8. The electron and the atom (y_e = %.3e)\n", math.Sqrt2*MeMeV*1e-3/v)
	fmt.Println("  field/v   m_e MeV   a0/m nm    network nm   binding eV   circuit - matrix Ha")
	var at [][]float64
	for _, x := range []float64{1, 0.75, 0.5, 0.192 / MeMeV, 0.154 / MeMeV, 0.2, 0.1, 0.05, 0.02, 0.01} {
		e, rad := Atom{M: x, H: 0.01, Box: 60}.Ground()
		note := ""
		if x >= 0.2 {
			tw := Atom{M: x, H: 0.2, Box: 60}
			ec, err := tw.Circuit()
			if err != nil {
				return err
			}
			em, _ := tw.Ground()
			note = fmt.Sprintf("%.1e", math.Abs(ec-em))
		}
		nm := rad / 1.5 * A0nm
		fmt.Printf("  %.4f    %.4f    %.4f     %.4f      %8.4f     %s\n", x, x*MeMeV, A0nm/x, nm, -e*HartEV, note)
		at = append(at, []float64{x, x * MeMeV, A0nm / x, nm, -e * HartEV})
	}
	if err := save(dir, "atom.csv", []string{"x", "me", "a0", "nm", "ev"}, at); err != nil {
		return err
	}
	fmt.Printf("  box radius %.2f nm: below about a twentieth of the real mass the cloud fills the box, and the box holds it, not the nucleus\n", 60*A0nm)

	fmt.Printf("\nPart 9. What the field weighs\n")
	q := 2*MuMeV + MdMeV
	fmt.Printf("  proton: quark masses 2u + d = %.2f MeV of %.2f = %.2f %%; electron in hydrogen: %.3f %%\n", q, MpMeV, 100*q/MpMeV, 100*MeMeV/(MpMeV+MeMeV))
	fmt.Println("  lattice QCD (Yang et al. 2018): u, d and s scalar condensates 9(2)(1) %, quark energy 33 %, gluon energy 37 %, anomaly 23 %")
	return vortexPart(dir)
}

func sumU(h Hat, r, th float64) float64 {
	u := 0.0
	for k := 0; k < 3; k++ {
		p := r * math.Cos(th-2*math.Pi*float64(k)/3)
		u += -h.A*p*p/2 + h.B*p*p*p*p/4
	}
	return u
}

// twoAxis is the spread of the energy at fixed radius for two branches at
// right angles with the same mean valley, relative to the valley's depth.
func twoAxis(h Hat) float64 {
	lo, hi := math.Inf(1), math.Inf(-1)
	b := h.A * 4 / (3 * h.V * h.V)
	for i := 0; i < 360; i++ {
		x, y := h.V*math.Cos(float64(i)*math.Pi/180), h.V*math.Sin(float64(i)*math.Pi/180)
		u := -h.A*(x*x+y*y)/2 + b*(x*x*x*x+y*y*y*y)/4
		lo, hi = math.Min(lo, u), math.Max(hi, u)
	}
	return (hi - lo) / -lo
}

func junctionPart(dir string) error {
	fmt.Printf("\nPart 5. The hat from passive parts: C, L and a Josephson junction at phase pi\n")
	fmt.Println("  beta    valley/flux quantum   ripple/depth   across GHz   along GHz   along/across   circuit across, along GHz")
	var rows [][]float64
	for _, beta := range []float64{1.05, 1.1, 1.2, 1.35, 1.5} {
		j := Junction{C: 1e-12, Ic: 1e-6}
		j.L = beta * device.FluxQuantum / (2 * math.Pi * j.Ic)
		best, high, thb := math.Inf(1), math.Inf(-1), 0.0
		for i := 0; i <= 60; i++ {
			th := float64(i) * math.Pi / 180
			if _, u := j.Valley(th); u < best {
				best, thb = u, th
			}
			_, u := j.Valley(th)
			high = math.Max(high, u)
		}
		r, _ := j.Valley(thb)
		fa, fl := j.Tones(r, thb)
		c, s := math.Cos(thb), math.Sin(thb)
		x, err := j.Run(0, Start{X: r * c * 1.002, Y: r * s * 1.002}, 12/fa, 1/fa/800)
		if err != nil {
			return err
		}
		y, err := j.Run(0, Start{X: r*c - 0.002*r*s, Y: r*s + 0.002*r*c}, 6/fl, 1/fl/2000)
		if err != nil {
			return err
		}
		pr, pt := make([]float64, len(x.T)), make([]float64, len(y.T))
		for i := range x.T {
			pr[i] = x.X[i]*c + x.Y[i]*s
		}
		for i := range y.T {
			pt[i] = -y.X[i]*s + y.Y[i]*c
		}
		ca, cl := Tone(x.T, pr, r), Tone(y.T, pt, 0)
		rip := (high - best) / -best
		fmt.Printf("  %.2f    %.4f                %.2e       %7.3f      %7.4f     %.4f         %7.3f, %7.4f\n",
			beta, r/device.FluxQuantum, rip, fa/1e9, fl/1e9, fl/fa, ca/1e9, cl/1e9)
		rows = append(rows, []float64{beta, r / device.FluxQuantum, rip, fa / 1e9, fl / 1e9, ca / 1e9, cl / 1e9, thb * 180 / math.Pi})
		if beta == 1.1 {
			res := 2.0 / (2 * math.Pi * fa * j.C)
			f, err := j.Run(res, Start{X: 1e-3 * r * math.Cos(0.3), Y: 1e-3 * r * math.Sin(0.3)}, 40/fa, 1/fa/400)
			if err != nil {
				return err
			}
			n := len(f.T) - 1
			drop := j.U(f.X[0], f.Y[0]) - j.U(f.X[n], f.Y[n])
			defer fmt.Printf("  fall at beta 1.1: |field| ends at %.4f of the valley, heat/drop - 1 = %.1e, model-supplied energy %.1g J, ledger closes to %.1e of the heat\n",
				math.Hypot(f.X[n], f.Y[n])/r, f.W.Ledger.EnergyDissipated/drop-1, f.W.Ledger.EnergyModelSupplied, math.Abs(f.W.Ledger.IntegrationMismatch)/f.W.Ledger.EnergyDissipated)
		}
	}
	return save(dir, "junction.csv", []string{"beta", "radius", "ripple", "across", "along", "c_across", "c_along", "theta"}, rows)
}
