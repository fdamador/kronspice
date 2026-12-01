// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/internal/export"
	sheet "github.com/fdamador/kronspice/report"
)

// The VIC (12 V, 30:1) on the application's 3 in cell, coated and bare.
func TestExport(t *testing.T) {
	var items []export.Item
	for i, name := range []string{"wo9207861_vic_epoxy_distilled", "wo9207861_vic_bare_tap"} {
		v := VIC(Cells()[i].Cell)
		tran := ".tran 1u 2m"
		if v.Cell.Coat == nil {
			tran += " uic"
		}
		items = append(items, export.Item{
			Name: name,
			Build: func() (*circuit.Circuit, error) {
				c, _, err := v.Build()
				return c, err
			},
			Control: []string{tran},
			Opt:     sheet.Options{Freq: v.F},
			Tol:     1e-6,
		})
	}
	export.Test(t, "export", items...)
}
