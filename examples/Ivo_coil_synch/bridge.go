// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"context"
	"math"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/output"
)

// Half-bridge parts (declared): two MOSFETs as 20 mΩ switches with their
// body diodes, 150 ns dead time. The series capacitor of the drawing blocks
// the bridge's DC level.
const (
	deadTime = 150e-9
	gateEdge = 30e-9
)

// BusVolts is the DC bus whose square wave has the design's fundamental:
// 2·Vbus/π for a half-bridge.
func (d Design) BusVolts() float64 { return d.VB * math.Pi / 2 }

// BuildBridge is the machine with the two half-bridges switching. The HV
// drive is a full bridge, taken as a square wave of ±VH·π/4.
func (d Design) BuildBridge(st *Stack) (*circuit.Circuit, error) {
	T := 1 / d.F
	return d.build(st, "Ivo_coil_synch with switching half-bridges", func(b *circuit.Builder) {
		b.Model("SWM", "sw", map[string]float64{"vt": 2.5, "vh": -1, "ron": 0.02, "roff": 1e5})
		b.Model("DBODY", "d", map[string]float64{"is": 1e-9, "n": 1.2, "rs": 0.01})
		b.VoltageSource("VBUS", "bus", "0", d.BusVolts())
		gate := func(name, n string, delay float64) {
			b.VoltageWave(name, n, "0", circuit.Waveform{Kind: circuit.WavePulse,
				Args: []float64{0, 5, delay + deadTime/2, gateEdge, gateEdge, T/2 - deadTime - gateEdge, T}})
		}
		half := func(x, hi, lo, node string) {
			b.VSwitch("SH"+x, "bus", node, hi, "0", "SWM")
			b.VSwitch("SL"+x, node, "0", lo, "0", "SWM")
			b.Diode("DH"+x, node, "bus", "DBODY")
			b.Diode("DL"+x, "0", node, "DBODY")
		}
		gate("VG1", "g1", 0)
		gate("VG2", "g2", T/2)
		half("A", "g1", "g2", "sa")
		if d.Anti {
			half("B", "g2", "g1", "sb")
		} else {
			half("B", "g1", "g2", "sb")
		}
		// v(eh) = fundamental VH·sin(ωt + φ): a square wave delayed by −φ.
		v := d.VH * math.Pi / 4
		delay := math.Mod(720-d.Phase, 360) / 360 * T
		b.VoltageWave("VH", "eh", "0", circuit.Waveform{Kind: circuit.WavePulse,
			Args: []float64{-v, v, delay - gateEdge/2, gateEdge, gateEdge, T/2 - gateEdge, T}})
		b.Resistor("RSH", "eh", "hs", RsrcH)
	})
}

// BridgeRun is the switching machine near its steady state.
type BridgeRun struct {
	Volts, Watts, PBus, PHV float64
	Residual, Mismatch      float64 // ledger, relative
	Steps                   int
}

// RunBridge integrates from switch-on and measures the last cycles.
func (d Design) RunBridge(ctx context.Context, st *Stack, cycles, perCycle int) (BridgeRun, *output.Waveforms, error) {
	var r BridgeRun
	c, err := d.BuildBridge(st)
	if err != nil {
		return r, nil, err
	}
	T := 1 / d.F
	stop := float64(cycles) * T
	const last = 20
	w, err := analysis.Tran(c, analysis.TranSpec{Step: T / float64(perCycle), Stop: stop, MaxStep: T / float64(perCycle), UIC: true},
		analysis.TranOptions{Options: analysis.Options{Context: ctx, AbsTol: 1e-6, VnTol: 1e-3}, ChgTol: 1e-10, TrTol: 1000})
	if err != nil {
		return r, nil, err
	}
	vo, _ := w.NodeVoltage("out")
	bus, _ := w.ElementCurrent("VBUS")
	ih, _ := w.ElementCurrent("VH")
	eh, _ := w.NodeVoltage("eh")
	var v2, pb, ph, tt float64
	for k := 1; k < len(w.Time); k++ {
		if w.Time[k] < stop-last*T {
			continue
		}
		h := w.Time[k] - w.Time[k-1]
		tt += h
		v2 += h * (vo[k]*vo[k] + vo[k-1]*vo[k-1]) / 2
		pb -= h * d.BusVolts() * (bus[k] + bus[k-1]) / 2
		ph -= h * (eh[k]*ih[k] + eh[k-1]*ih[k-1]) / 2
	}
	r.Volts = math.Sqrt(v2 / tt)
	r.Watts = r.Volts * r.Volts / d.RL
	r.PBus, r.PHV = pb/tt, ph/tt
	r.Residual = w.Ledger.MaxRelativeResidual
	r.Mismatch = w.Ledger.IntegrationMismatch / w.Ledger.EnergyIn
	r.Steps = len(w.Time)
	return r, w, nil
}
