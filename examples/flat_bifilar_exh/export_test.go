// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"testing"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/internal/export"
)

// The same coil with 10 turns instead of 90 (0.5 m apart), small enough to
// draw: the full one has 8,000 coupling elements. KRONSPICE_EXPORT=1 writes
// export/.
func TestExport(t *testing.T) {
	export.Test(t, "export", export.Item{Name: "flat_bifilar_10_turns", Build: func() (*circuit.Circuit, error) {
		c := NewCoil(Config{Bifilar: true, Pitch: 0.5})
		return c.Circuit(circuit.Element{Kind: circuit.VoltageSource, ACMag: 1}, OhmsPerMetre(500e3))
	}, Control: []string{".ac dec 50 10k 3meg"}})
}
