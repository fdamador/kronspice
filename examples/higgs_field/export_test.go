// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/device"
	"github.com/fdamador/kronspice/internal/export"
)

// Netlist, KiCad schematic and results sheet go to export/
// (KRONSPICE_EXPORT=1). The hat's reactor curve is sampled coarsely here to
// keep the netlist readable.
func TestExport(t *testing.T) {
	h := NewHat(MHiggs, VEV())
	h.Points = 25
	j := Junction{C: 1e-12, Ic: 1e-6}
	j.L = 1.1 * device.FluxQuantum / (2e-6 * 3.141592653589793)
	export.Test(t, "export",
		export.Item{Name: "higgs_hat_delta", Control: []string{".tran 40n 200u 0 40n uic"},
			Build: func() (*circuit.Circuit, error) { return h.Build(true, 2/(h.Wh*h.C), Start{X: 1e-3 * h.V}) }},
		export.Item{Name: "higgs_hat_junctions", Control: []string{".tran 1p 10n 0 1p uic"},
			Build: func() (*circuit.Circuit, error) { return j.Build(1e3, Start{X: 1e-4 * device.FluxQuantum}) }},
		export.Item{Name: "higgs_vortex_sheet", Control: []string{".tran 200n 64u 0 200n uic"},
			Build: func() (*circuit.Circuit, error) {
				return Sheet{H: h, N: 2, Xi: 1, Wind: 1}.Build(1 / (h.Wh * h.C))
			}},
		export.Item{Name: "w_z_photon", Control: []string{".ac lin 1 50k 50k"},
			Build: func() (*circuit.Circuit, error) { return Predict(AlphaInv, VEV(), MZmeas).Build("w3") }},
	)
}
