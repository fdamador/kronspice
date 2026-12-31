// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"fmt"
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/internal/export"
)

// Both reference designs as netlists, KiCad schematics and results sheets in
// export/ (KRONSPICE_EXPORT=1). The tolerance is 1e-6 instead of 1e-9: 20 mΩ
// bridges, 10 kΩ reactances and 37 windings coupled turn by turn in one
// matrix cost about three digits.
func TestExport(t *testing.T) {
	item := func(name string, d Design) export.Item {
		var f float64
		if _, _, _, err := d.Operate(); err != nil {
			t.Fatal(err)
		}
		f = d.F
		return export.Item{Name: name, Tol: 1e-6, Build: func() (*circuit.Circuit, error) {
			return d.BuildAC(NewStack(d), d.drives())
		}, Control: []string{fmt.Sprintf(".ac lin 1 %.9g %.9g", f, f)}}
	}
	export.Test(t, "export", item("ivo_kva", KVA()), item("ivo_balanced", Balanced()))
}
