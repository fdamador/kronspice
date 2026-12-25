// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package mcpserver

import "github.com/fdamador/kronspice/output"

// thin keeps at most max samples of every series in a document's .dc, .ac
// and .tran analyses, taking every k-th point and always the last, so a
// long transient does not flood the assistant's context. Scalars (ledger
// energies, residual maxima, statistics) are computed on the full run and
// are kept as they are. max ≤ 0 keeps everything.
func thin(doc *output.Document, max int) {
	if max <= 0 {
		return
	}
	for i := range doc.Analyses {
		a := &doc.Analyses[i]
		switch {
		case a.Tran != nil:
			t := a.Tran
			idx := picks(len(t.Time), max)
			if idx == nil {
				continue
			}
			t.Time = take(t.Time, idx)
			for k, v := range t.V {
				t.V[k] = take(v, idx)
			}
			for k, v := range t.I {
				t.I[k] = take(v, idx)
			}
			l := &t.Ledger
			for _, p := range []*[]float64{&l.Inflow, &l.Outflow, &l.Dissipation, &l.StorageRate, &l.ModelSupplied, &l.StoredEnergy, &l.Residual} {
				*p = take(*p, idx)
			}
		case a.AC != nil:
			ac := a.AC
			idx := picks(len(ac.Freq), max)
			if idx == nil {
				continue
			}
			ac.Freq = take(ac.Freq, idx)
			for _, m := range []map[string]output.PhasorSeries{ac.V, ac.I} {
				for k, v := range m {
					m[k] = output.PhasorSeries{Mag: take(v.Mag, idx), PhaseDeg: take(v.PhaseDeg, idx)}
				}
			}
			l := &ac.Ledger
			for _, p := range []*[]float64{&l.Inflow, &l.Outflow, &l.Dissipation, &l.Reactive, &l.ModelSupplied, &l.Residual} {
				*p = take(*p, idx)
			}
		case a.DC != nil:
			dc := a.DC
			n := 0
			if len(dc.Values) > 0 {
				n = len(dc.Values[0])
			}
			for _, v := range dc.V {
				n = len(v)
				break
			}
			idx := picks(n, max)
			if idx == nil {
				continue
			}
			for s := range dc.Values {
				if len(dc.Values[s]) == n {
					dc.Values[s] = take(dc.Values[s], idx)
				}
			}
			for k, v := range dc.V {
				dc.V[k] = take(v, idx)
			}
			for k, v := range dc.I {
				dc.I[k] = take(v, idx)
			}
		}
	}
}

// picks returns the indices kept from n samples (nil: keep all).
func picks(n, max int) []int {
	if n <= max || max < 2 {
		return nil
	}
	idx := make([]int, 0, max)
	for j := 0; j < max-1; j++ {
		idx = append(idx, j*(n-1)/(max-1))
	}
	return append(idx, n-1)
}

func take(v []float64, idx []int) []float64 {
	if len(v) == 0 {
		return v
	}
	out := make([]float64, 0, len(idx))
	for _, i := range idx {
		if i < len(v) {
			out = append(out, v[i])
		}
	}
	return out
}
