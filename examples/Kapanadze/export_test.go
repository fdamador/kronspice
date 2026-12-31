// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/internal/export"
)

// The drawing with its pulser at 2 kV, the balanced evolved design, and its tank side alone with 1 V
// between the rods (KRONSPICE_EXPORT=1 writes export/).
func TestExport(t *testing.T) {
	ground := func() (*circuit.Circuit, error) { return Drawn(0).GroundCircuit(1) }
	export.Test(t, "export",
		export.Item{Name: "kapanadze_drawing", Build: Drawn(2000).Circuit, Control: []string{".tran 100u 200m 0 100u uic"}},
		export.Item{Name: "kapanadze_evolved", Build: EvolvedBalanced.Circuit, Control: []string{".tran 100u 120m 80m 100u uic"}},
		export.Item{Name: "kapanadze_ground", Build: ground, Control: []string{".ac lin 1 50 50"}})
}
