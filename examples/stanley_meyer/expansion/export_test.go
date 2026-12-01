// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
	"github.com/fdamador/kronspice/internal/export"
	sheet "github.com/fdamador/kronspice/report"
)

// Three catalyst drives on the Meyer cell in KOH with precious-metal
// electrodes (DC, Meyer's diode, the buck), at the amplitudes the study
// finds for 10 mA/cm²; netlists, KiCad schematics and results sheets go
// to export/ (KRONSPICE_EXPORT=1).
func TestExport(t *testing.T) {
	e := Electrodes[3]
	cell := common.Cell{Geom: common.MeyerExampleI(), Water: KOH30, Iface: e.Lumped(10, 1000)}
	ai, _ := cell.Geom.Areas()
	target := 100 * ai
	cell.DLInit = common.ReversibleVoltage() + cell.OverpotentialFor(target)
	var items []export.Item
	for _, x := range []struct {
		name string
		k    int
		v    float64
	}{{"expansion_dc_koh_pt", 0, 1.596}, {"expansion_diode_koh_pt", 4, 2.418}, {"expansion_buck_koh_pt", 5, 3.189}} {
		c := Candidates[x.k]
		v := x.v
		items = append(items, export.Item{
			Name: x.name,
			Build: func() (*circuit.Circuit, error) {
				ckt, _, err := BuildCandidate(c, cell, v, target)
				return ckt, err
			},
			Control: []string{".tran 0.1u 1m uic"},
			Opt:     sheet.Options{Freq: fPulse},
			Tol:     1e-6,
		})
	}
	export.Test(t, "export", items...)
}
