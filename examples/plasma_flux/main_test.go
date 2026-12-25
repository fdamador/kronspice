// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"math"
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/internal/export"

	"github.com/fdamador/kronspice/examples/flux_squeeze_ship/squeeze"
)

func near(t *testing.T, what string, got, want, rel float64) {
	t.Helper()
	if !(math.Abs(got-want) <= rel*math.Abs(want)) {
		t.Errorf("%s: got %.6g, want %.6g within %.2g", what, got, want, rel)
	}
}

// The paper prints ×54 in current (p. 4) and 3.7 MJ from 126.5 kJ.
func TestPaperExample(t *testing.T) {
	g, e := fowler.Exact()
	near(t, "current gain", g, 54, 0.01)
	near(t, "load energy", e*126.5e3, 3.7e6, 0.02)
	kg, ke, un, err := fowler.Run()
	if err != nil {
		t.Fatal(err)
	}
	near(t, "kronspice current gain", kg, g, 1e-3)
	near(t, "kronspice energy gain", ke, e, 2e-3)
	if un > 1e-3 {
		t.Errorf("unbooked energy %.2g", un)
	}
}

func TestExport(t *testing.T) {
	export.Test(t, "export",
		export.Item{Name: "la5890_example", Build: fowler.Circuit, Control: []string{".tran 2.5n 10u 0 2.5n uic"}},
		export.Item{Name: "plasma_squeeze_hydrogen", Build: func() (*circuit.Circuit, error) {
			u := squeeze.Base(squeeze.Hydrogen)
			return u.Twin(u.Run().Thin(120))
		}, Control: []string{".tran 1n 2.1u 0 1n uic"}})
}
