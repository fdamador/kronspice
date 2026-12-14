// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

// Layer 9: permanent (NdFeB) magnets under the disks of Rikitake's machine,
// to start the dynamo and bias it.
//
// A magnet under a disk adds a fixed field through it. In the circuit it
// is an Amperian current (a DC current source) threading a sense winding
// of the disk's machine element: speed EMF M·ω·Mag in the loop and back
// torque M·I·Mag on the shaft, exactly as a coil carrying the current Mag
// would give. Its own row of the speed tensor is zero: an axisymmetric
// magnet turning about its own axis changes no linkage, so it takes no
// speed voltage and does no work whether it stands on the frame or turns
// with the disk. That is the standard reading of Faraday's co-rotating
// magnet (Faraday 1832, Experimental Researches, second series; Feynman
// Lectures II §17-2): the EMF comes from the disk's motion relative to the
// circuit, not to the magnet. In the circuit the magnet is a second
// machine element whose port is either the disk's shaft (co-rotating) or
// a frame held at zero speed; the two runs must agree.
//
// The magnets supply no energy: their sources see zero voltage. Everything
// the loops gain comes from the shaft drives, booked on the ledger.

import (
	"fmt"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
	"github.com/fdamador/kronspice/exchange"
)

// magnets adds each magnet: an Amperian current source IMk through the
// disk's sense winding (m_k a → m_k b) and the magnet's own machine
// element NMk (m_k b → m_k c), on the disk's shaft or on the frame.
func (p Params) magnets(b *circuit.Builder) {
	frame := false
	for k, mag := range []float64{p.Mag1, p.Mag2} {
		n := fmt.Sprint(k + 1)
		ma, mb, mc := "m"+n+"a", "m"+n+"b", "m"+n+"c"
		s := circuit.NewMachineSpec(1)
		s.L0[0][0], s.IC[0] = 1e-9, mag // G = 0: axisymmetric, its spin links nothing
		b.MachineModel("magnet"+n, s)
		port := "w" + n
		if !p.MagCoRotate {
			port, frame = "wf", true
		}
		b.Machine("NM"+n, "magnet"+n, [][2]string{{mb, mc}}, port, "0")
		src := circuit.Element{Name: "IM" + n, Kind: circuit.CurrentSource, Value: mag, HasDC: true}
		if p.MagTau != 0 {
			src.Wave = circuit.Waveform{Kind: circuit.WaveExp, Args: []float64{mag, 0, p.MagOff, p.MagTau, 1e30, 1}}
		}
		b.Add(src, mc, ma)
		for _, nd := range []string{ma, mb, mc} {
			b.Resistor("RREF"+nd, nd, "0", 1e7)
		}
	}
	if frame {
		b.Add(circuit.Element{Name: "VF", Kind: circuit.VoltageSource, Value: 0, HasDC: true, Channel: exchange.Mechanical}, "wf", "0")
	}
}

// magnetRun runs the circuit; emag is the energy the magnets' Amperian
// sources delivered (∫ V·I), zero if the magnets do no work.
func (p Params) magnetRun(tEnd, dt float64) (tr Trace, mis, emag float64, err error) {
	c, err := p.Circuit()
	if err != nil {
		return
	}
	wf, err := analysis.Tran(c, analysis.TranSpec{Step: dt, Stop: tEnd, MaxStep: dt, UIC: true}, analysis.TranOptions{})
	if err != nil {
		return
	}
	tr.T = wf.Time
	tr.W1, _ = wf.NodeVoltage("w1")
	tr.W2, _ = wf.NodeVoltage("w2")
	i1, _ := wf.ElementCurrent("R1")
	i2, _ := wf.ElementCurrent("R2")
	for k := range i1 {
		tr.I1, tr.I2 = append(tr.I1, -i1[k]), append(tr.I2, -i2[k])
	}
	magOf := func(k int, t float64) float64 {
		a, b := p.magAt(t)
		if k == 0 {
			return a
		}
		return b
	}
	for k := 0; k < 2; k++ {
		n := fmt.Sprint(k + 1)
		va, _ := wf.NodeVoltage("m" + n + "a")
		vc, _ := wf.NodeVoltage("m" + n + "c")
		for j := 1; j < len(wf.Time); j++ {
			t0, t1 := wf.Time[j-1], wf.Time[j]
			// the source drives its current from m_c to m_a through itself: power out = I·(V_a − V_c)
			emag += 0.5 * (t1 - t0) * (magOf(k, t0)*(va[j-1]-vc[j-1]) + magOf(k, t1)*(va[j]-vc[j]))
		}
	}
	return tr, wf.Ledger.IntegrationMismatch, emag, nil
}

// MagnetCylinder is an axially magnetized cylinder (NdFeB disc) under a
// Faraday disk: radius A, height H, remanence Br, top face Gap below the
// disk. It is a current sheet K = Br/μ0 on its side (Amperian currents).
type MagnetCylinder struct{ A, H, Br, Gap float64 }

// Flux is the magnet's flux through a circle of radius r in the disk's
// plane: Σ K·dz·M(A, r, z), with Maxwell's mutual inductance of coaxial
// circles (em.MutualCircles), midpoint rule over the height.
func (m MagnetCylinder) Flux(r float64) float64 {
	const n = 400
	dz := m.H / n
	k := m.Br / em.Mu0
	var phi float64
	for i := 0; i < n; i++ {
		z := m.Gap + (float64(i)+0.5)*dz
		phi += k * dz * em.MutualCircles(m.A, r, z)
	}
	return phi
}

// AxisField is the exact on-axis field at the disk plane (textbook
// cylinder-magnet formula), for checking Flux.
func (m MagnetCylinder) AxisField() float64 {
	z := m.Gap
	return m.Br / 2 * ((z+m.H)/math.Hypot(z+m.H, m.A) - z/math.Hypot(z, m.A))
}

// magStat counts reversals of I1 after tSkip and the share of time I1 has
// the sign of magnet 1 (or of I1's starting sign without a magnet).
type magStat struct {
	start               float64 // first time |I1| > 0.5
	rev                 int
	meanInt, longMx, cv float64
	minInt              float64
	polarity            float64 // share of time sign(I1) = sign(Mag1)
	meanAbs             float64
	aSkip, aEnd         float64 // speed difference A = ω1 − ω2 where the statistics start, and at the end
}

func (p Params) magStat(tEnd, dt, tSkip float64) magStat {
	tr := p.RunRK4(tEnd, dt)
	st := magStat{start: math.NaN()}
	for k, t := range tr.T {
		if math.Abs(tr.I1[k]) > 0.5 {
			st.start = t
			break
		}
	}
	if math.IsNaN(st.start) {
		return st
	}
	skip := math.Max(tSkip, st.start)
	n := len(tr.T) - 1
	st.aEnd = tr.W1[n] - tr.W2[n]
	if j := int(math.Round(skip / dt)); j <= n {
		st.aSkip = tr.W1[j] - tr.W2[j]
	}
	rev := Reversals(tr, skip, 1e-2)
	st.rev = len(rev)
	if len(rev) > 1 {
		_, st.minInt, st.meanInt, st.longMx, st.cv = Stats(rev)
		st.longMx /= st.meanInt
	}
	sgn := 1.0
	if p.Mag1 < 0 {
		sgn = -1
	}
	var cnt, same int
	for k, t := range tr.T {
		if t < skip {
			continue
		}
		cnt++
		if tr.I1[k]*sgn > 0 {
			same++
		}
		st.meanAbs += math.Abs(tr.I1[k])
	}
	st.polarity = float64(same) / float64(cnt)
	st.meanAbs /= float64(cnt)
	return st
}

func fmtMagStat(s magStat) string {
	if math.IsNaN(s.start) {
		return "never starts (|I1| stays below 0.5)"
	}
	in := "—"
	if s.rev > 1 {
		in = fmt.Sprintf("%.2f (shortest %.2f, longest %.1f×, CV %.2f)", s.meanInt, s.minInt, s.longMx, s.cv)
	}
	return fmt.Sprintf("starts t = %5.1f; reversals %4d, interval %s; magnet's polarity %.2f of the time; A %.3f → %.3f",
		s.start, s.rev, in, s.polarity, s.aSkip, s.aEnd)
}

// withMagnets is Rikitake's machine started from zero current with
// magnets of coupling m1, m2 (same sign: both aid the polarity I1, I2 > 0).
func withMagnets(m1, m2 float64) Params {
	p := Rikitake()
	p.I1, p.I2 = 0, 0
	p.Mag1, p.Mag2 = m1, m2
	return p
}

func runMagnets() error {
	fmt.Println("Layer 9 — NdFeB magnets under the disks: starting and biasing the dynamo")

	// (a) A laboratory magnet's field through a disk.
	mc := MagnetCylinder{A: 0.025, H: 0.010, Br: 1.32, Gap: 0.002} // N42 disc, Ø50 × 10 mm
	w := 2 * math.Pi * 3000 / 60
	fmt.Printf("  N42 disc Ø50×10 mm (Br %.2f T, declared datasheet value), 2 mm under a copper disk at 3000 rpm:\n", mc.Br)
	fmt.Printf("    on-axis B %.3f T (exact) vs flux of a 1 mm circle/πr² %.3f T\n", mc.AxisField(), mc.Flux(1e-3)/(math.Pi*1e-6))
	for _, r := range []float64{0.010, 0.025, 0.035, 0.050, 0.10, 0.5} {
		phi := mc.Flux(r)
		fmt.Printf("    brush at r = %3.0f mm: flux %.3g Wb, EMF ω·Φ/2π = %.3g V\n", 1000*r, phi, w*phi/(2*math.Pi))
	}
	fmt.Println("    the EMF peaks with the brush at the magnet's edge and falls beyond it (return flux), toward 0 far out")

	// (b) Starting from zero current.
	fmt.Println("  Starting from I1 = I2 = 0 (ω1 = 1, ω2 = 0), RK4 to t = 5000, statistics after the start:")
	for _, m := range []float64{0, 1e-4, 1e-3, 1e-2, 0.1} {
		p := withMagnets(m, m)
		fmt.Printf("    Mag %-6g %s\n", m, fmtMagStat(p.magStat(5000, 0.01, 50)))
	}
	fmt.Println("    no magnet: I = 0 is an equilibrium, the dynamo never starts (a real one needs remanence or a stray field)")

	// (c) Reversals against magnet strength (permanent magnets).
	fmt.Println("  Reversals with the magnets left in place (both aiding the same polarity):")
	ref := Rikitake()
	fmt.Printf("    no magnet (Rikitake's start) %s\n", fmtMagStat(ref.magStat(5000, 0.01, 50)))
	for _, m := range []float64{0.01, 0.03, 0.1, 0.2, 0.3, 0.5, 1} {
		fmt.Printf("    Mag %-5g %s\n", m, fmtMagStat(withMagnets(m, m).magStat(5000, 0.01, 50)))
	}
	fmt.Println("  Magnets opposed (Mag1 = +m, Mag2 = −m: each favours a different polarity):")
	for _, m := range []float64{0.001, 0.01, 0.03, 0.1, 0.3, 1} {
		fmt.Printf("    m %-5g %s\n", m, fmtMagStat(withMagnets(m, -m).magStat(5000, 0.01, 50)))
	}

	// (d) Loosely coupled: the magnet starts the machine, then is slid
	// away (coupling e^(−(t−t_off)/1)). After it has gone A is conserved
	// again, at whatever the magnet left.
	fmt.Println("  Starter magnets slid away at t_off (coupling e^(−(t−t_off)/1)); statistics from t_off + 50:")
	for _, m := range []float64{0.01, 0.03, 0.1, 1} {
		for _, off := range []float64{5, 25, 100} {
			p := withMagnets(m, m)
			p.MagOff, p.MagTau = off, 1
			fmt.Printf("    Mag %-5g off at %3.0f: %s\n", m, off, fmtMagStat(p.magStat(5000, 0.01, off+50)))
		}
	}
	fmt.Println("  Opposed starter magnets slid away the same way:")
	for _, m := range []float64{0.1, 1} {
		for _, off := range []float64{5, 25, 100} {
			p := withMagnets(m, -m)
			p.MagOff, p.MagTau = off, 1
			fmt.Printf("    ±%-5g off at %3.0f: %s\n", m, off, fmtMagStat(p.magStat(5000, 0.01, off+50)))
		}
	}
	fmt.Println("    plain Rikitake started within ~0.2 of its equilibrium also never reverses (A = 1, I1 = k + 0.2: 0 reversals; + 0.3: 18)")

	// (e) Circuit: kronspice against RK4, the ledger, the magnets' work,
	// and stationary against co-rotating magnets.
	p := withMagnets(0.1, 0.1)
	trS, misS, emS, err := p.magnetRun(200, 0.01)
	if err != nil {
		return err
	}
	q := p
	q.MagCoRotate = true
	trC, _, emC, err := q.magnetRun(200, 0.01)
	if err != nil {
		return err
	}
	rk := p.RunRK4(10, 0.01)
	var dRK, dSC float64
	for k := 1; k < len(trS.T); k++ {
		if trS.T[k] <= 10 {
			j := int(math.Round(trS.T[k] / 0.01))
			dRK = math.Max(dRK, math.Abs(trS.I1[k]-rk.I1[j]))
		}
		dSC = math.Max(dSC, math.Abs(trS.I1[k]-trC.I1[k]))
	}
	in, heat, ds, res := p.Books(trS)
	fmt.Println("  Circuit (Mag 0.1, from zero current, t = 200):")
	fmt.Printf("    kronspice vs RK4, t ≤ 10: max |ΔI1| %.2g\n", dRK)
	fmt.Printf("    drive in %.4g = heat %.4g + Δstored %.4g; residual %.2g; engine mismatch %.2g J\n", in, heat, ds, res, misS)
	fmt.Printf("    energy from the magnets' sources: %.2g J (stationary), %.2g J (co-rotating)\n", emS, emC)
	fmt.Printf("    stationary vs co-rotating magnets: max |ΔI1| %.2g (the field, not the magnet's motion, matters)\n", dSC)
	q.MagJ = 0.5
	trJ, _, _, err := q.magnetRun(200, 0.01)
	if err != nil {
		return err
	}
	r := p
	r.C = 1.5
	trH, _, _, err := r.magnetRun(200, 0.01)
	if err != nil {
		return err
	}
	var dJ float64
	for k := range trJ.T {
		dJ = math.Max(dJ, math.Abs(trJ.I1[k]-trH.I1[k]))
	}
	fmt.Printf("    co-rotating magnets of inertia 0.5 = stationary magnets on shafts of inertia 1.5: max |ΔI1| %.2g\n", dJ)
	fmt.Println()
	return nil
}
