// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package analysis

import (
	"math"
	"testing"
)

// A slow reversal made of steps far smaller than the core's direction
// dead band (a·1e-3 = 1.1 A/m) must still be followed: H rises to 5 kA/m,
// then comes back to 0 in steps of 0.5 A/m, and the flux left is the
// reference's remanence. A core that judged each step alone kept sweeping
// "up" and ended at another remanence.
func TestCoreSlowReversal(t *testing.T) {
	c := deckCircuit(t, "core\nI1 0 a PWL(0 0 10m 5 20m 0)\n"+jaCore+"\n.end\n")
	w := runTran(t, c, 1e-6, 20e-3, 1e-6)
	v, _ := w.NodeVoltage("a")
	b := 0.0
	for k := 1; k < len(v); k++ {
		b += 0.5 * (v[k] + v[k-1]) * (w.Time[k] - w.Time[k-1]) / (jaN * jaArea)
	}
	ref := &jaRef{}
	ref.to(5000)
	ref.to(0)
	if want := mu0Test * ref.m; math.Abs(b-want) > 0.01*want {
		t.Errorf("remanence %.4f T after a slow reversal, reference %.4f T", b, want)
	}
}
