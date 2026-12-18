// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package main

import (
	"bytes"
	"strings"
	"testing"
)

func TestRun(t *testing.T) {
	if testing.Short() {
		t.Skip("example run")
	}
	var b bytes.Buffer
	if err := run(&b, 0); err != nil {
		t.Fatal(err)
	}
	for _, want := range []string{"Part 1", "Part 2", "Part 3", "Part 4", "2.828427", "ledger"} {
		if !strings.Contains(b.String(), want) {
			t.Errorf("output lacks %q", want)
		}
	}
	t.Log("\n" + b.String())
}
