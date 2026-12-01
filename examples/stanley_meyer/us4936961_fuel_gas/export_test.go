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

// The Fig. 1 circuit with the three cells (bare in tap water, epoxy and Al
// oxide in distilled), as Measure builds them; the transient card runs 20
// drive periods. Netlist, KiCad schematic and results sheet go to export/
// (KRONSPICE_EXPORT=1).
func TestExport(t *testing.T) {
	var items []export.Item
	for _, x := range []struct {
		name string
		c    Case
	}{
		{"us4936961_fig1_bare_tap", Cases(common.Tap, false)[0]},
		{"us4936961_fig1_epoxy_distilled", Cases(common.Distilled, false)[1]},
		{"us4936961_fig1_aloxide_distilled", Cases(common.Distilled, false)[2]},
	} {
		f := common.MeyerFig1(x.c.Cell)
		tran := ".tran 1u 2m"
		if f.Cell.Coat == nil {
			tran += " uic" // the bare cell starts from UIC, as Measure runs it
		}
		items = append(items, export.Item{
			Name: x.name,
			Build: func() (*circuit.Circuit, error) {
				c, _, err := f.Build()
				return c, err
			},
			Control: []string{tran},
			Opt:     sheet.Options{Freq: f.F},
			// The 1 TΩ start-up references beside ohm-level windings and
			// the µF coupling capacitor spread the element values over 12
			// decades.
			Tol: 1e-6,
		})
	}
	export.Test(t, "export", items...)
}
