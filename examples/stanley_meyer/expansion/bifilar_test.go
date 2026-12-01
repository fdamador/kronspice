// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"testing"

	"github.com/fdamador/kronspice/examples/stanley_meyer/common"
)

// E5: every winding runs with its books closed and under Faraday's ceiling;
// the output coil with its strands in parallel (both ends joined) carries
// more electrolysis current than the plain one, and painted cells make no gas.
func TestBifilar(t *testing.T) {
	ifar := map[string]float64{}
	for _, j := range RunBifilar(true) {
		if j.Err != nil {
			t.Errorf("%s %s %s: %v", j.Cell, j.Setup.Sec, j.Setup.Choke, j.Err)
			continue
		}
		r := j.Res
		if r.Mismatch > 1e-2 {
			t.Errorf("%s %s %s: ledger mismatch %g", j.Cell, j.Setup.Sec, j.Setup.Choke, r.Mismatch)
		}
		if r.Yield.LitresPerKJ > common.FaradayCeiling() {
			t.Errorf("%s %s %s: %g L/kJ above the ceiling", j.Cell, j.Setup.Sec, j.Setup.Choke, r.Yield.LitresPerKJ)
		}
		if j.Cell == BifCells()[1].Name && r.Ifaradaic != 0 {
			t.Errorf("painted cell made gas: %g A", r.Ifaradaic)
		}
		if j.Cell == BifCells()[0].Name && j.Setup.Choke == "separate" {
			ifar[j.Setup.Sec] = r.Ifaradaic
		}
	}
	if !(ifar["parallel"] > 1.2*ifar["plain"]) {
		t.Errorf("parallel output coil %g A, plain %g A", ifar["parallel"], ifar["plain"])
	}
}
