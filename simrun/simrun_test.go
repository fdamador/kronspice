// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package simrun

import (
	"context"
	"math"
	"testing"
)

func TestNetlist(t *testing.T) {
	doc, err := NetlistString(context.Background(), "div\nV1 in 0 10\nR1 in out 3k\nR2 out 0 1k\n.op\n.dc V1 0 10 5\n.end\n", Options{Version: "x"})
	if err != nil || !doc.OK || doc.Version != "x" || doc.Title != "div" || len(doc.Analyses) != 2 {
		t.Fatalf("doc %+v, err %v", doc, err)
	}
	if v := doc.Analyses[0].OP.Nodes["out"]; math.Abs(v-2.5) > 1e-12 {
		t.Errorf("V(out) = %g", v)
	}
	if v := doc.Analyses[1].DC.V["out"]; len(v) != 3 || math.Abs(v[2]-2.5) > 1e-12 {
		t.Errorf("dc %v", v)
	}
	// No analysis: .op.
	doc, _ = NetlistString(context.Background(), "x\nV1 a 0 1\nR1 a 0 1\n.end\n", Options{})
	if !doc.OK || doc.Version != "dev" || len(doc.Analyses) != 1 || doc.Analyses[0].Kind != "op" {
		t.Errorf("default op: %+v", doc)
	}
}

func TestErrorClasses(t *testing.T) {
	ctx, cancel := context.WithCancel(context.Background())
	cancel()
	for _, tc := range []struct {
		ctx     context.Context
		netlist string
		class   string
	}{
		{context.Background(), "x\nR1 a 0 zz\n.end\n", "syntax"},
		{context.Background(), "x\nR1 a b 1\n.end\n", "invalid"},
		{context.Background(), "x\nV1 a 0 1\nV2 a 0 2\n.op\n.end\n", "singular"},
		{ctx, "x\nV1 a 0 1\nR1 a 0 1\n.op\n.end\n", "timeout"},
	} {
		doc, err := NetlistString(tc.ctx, tc.netlist, Options{})
		if err == nil || doc.OK || doc.Error == nil || doc.Error.Class != tc.class || ErrorClass(err) != tc.class {
			t.Errorf("%q: err %v, doc error %+v, want %s", tc.netlist, err, doc.Error, tc.class)
		}
	}
}
