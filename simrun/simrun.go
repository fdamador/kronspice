// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Package simrun runs a SPICE netlist through every analysis it requests
// and returns the machine-readable result (output.Document), the same
// document `kronspice -json` writes. It is the shared entry point of the
// command-line tool's JSON mode and the MCP server (mcpserver), so that a
// program, a script and an AI assistant all see one result format.
package simrun

import (
	"context"
	"errors"
	"io"
	"strings"

	"github.com/fdamador/kronspice/analysis"
	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/em"
	"github.com/fdamador/kronspice/netlist"
	"github.com/fdamador/kronspice/output"
	"github.com/fdamador/kronspice/solver"
)

// Options for Netlist.
type Options struct {
	// Dir is the directory .include paths resolve against ("" = working
	// directory).
	Dir string
	// Backend selects the linear solver (default solver.Auto).
	Backend solver.Backend
	// Version is copied into the document ("dev" when empty).
	Version string
}

// Netlist parses src, runs its analyses (.op when none is requested) and
// returns the document. Analyses completed before a failure are kept, and
// the failure is reported inside the document (OK false, Error with its
// class) as well as returned. ctx bounds every analysis; cancelling it
// stops the run with class "timeout".
func Netlist(ctx context.Context, src io.Reader, opt Options) (*output.Document, error) {
	v := opt.Version
	if v == "" {
		v = "dev"
	}
	doc := &output.Document{Tool: "kronspice", Version: v, Analyses: []output.AnalysisDoc{}}
	err := run(ctx, src, opt, doc)
	doc.OK = err == nil
	if err != nil {
		doc.Error = &output.ErrorInfo{Class: ErrorClass(err), Message: err.Error()}
	}
	return doc, err
}

// NetlistString is Netlist on a string.
func NetlistString(ctx context.Context, src string, opt Options) (*output.Document, error) {
	return Netlist(ctx, strings.NewReader(src), opt)
}

func run(ctx context.Context, src io.Reader, opt Options, doc *output.Document) error {
	if ctx == nil {
		ctx = context.Background()
	}
	dir := opt.Dir
	if dir == "" {
		dir = "."
	}
	deck, err := netlist.ParseWith(src, netlist.FileOptions(dir))
	if err != nil {
		return err
	}
	doc.Title = deck.Title
	c, err := circuit.FromDeck(deck)
	if err != nil {
		return err
	}
	analyses := deck.Analyses
	if len(analyses) == 0 {
		analyses = []netlist.Analysis{{Kind: "op"}}
	}
	ao := analysis.Options{Backend: opt.Backend, Context: ctx}
	for _, a := range analyses {
		if err := ctx.Err(); err != nil {
			return err
		}
		switch a.Kind {
		case "op":
			r, err := analysis.OP(c, ao)
			if err != nil {
				return err
			}
			doc.Analyses = append(doc.Analyses, output.AnalysisDoc{Kind: "op", OP: output.OPDocument(r)})
		case "tran":
			spec := analysis.TranSpec{Step: a.Step, Stop: a.Stop, Start: a.Start, MaxStep: a.MaxStep, UIC: a.UIC}
			wf, err := analysis.Tran(c, spec, analysis.TranOptions{Options: ao})
			if err != nil {
				return err
			}
			doc.Analyses = append(doc.Analyses, output.AnalysisDoc{Kind: "tran", Tran: output.TranDocument(wf, a.Step)})
		case "ac":
			r, err := analysis.AC(c, analysis.ACSpec{Variation: a.Variation, Points: a.Points, FStart: a.FStart, FStop: a.FStop}, ao)
			if err != nil {
				return err
			}
			doc.Analyses = append(doc.Analyses, output.AnalysisDoc{Kind: "ac", AC: output.ACDocument(r)})
		case "dc":
			var sweeps []analysis.DCSweep
			for _, sw := range a.Sweeps {
				sweeps = append(sweeps, analysis.DCSweep{Source: sw.Source, Start: sw.Start, Stop: sw.Stop, Step: sw.Step})
			}
			r, err := analysis.DC(c, sweeps, ao)
			if err != nil {
				return err
			}
			doc.Analyses = append(doc.Analyses, output.AnalysisDoc{Kind: "dc", DC: output.DCDocument(r)})
		}
	}
	return nil
}

// ErrorClass names an error's class with the same words evo.Penalty uses
// for its penalty classes (CLAUDE.md §4), plus "syntax" for netlist errors,
// so a caller can branch on the class instead of the message.
func ErrorClass(err error) string {
	switch {
	case errors.Is(err, netlist.ErrSyntax), errors.Is(err, netlist.ErrBadValue):
		return "syntax"
	case errors.Is(err, context.DeadlineExceeded), errors.Is(err, context.Canceled):
		return "timeout"
	case errors.Is(err, em.ErrLedgerResidual):
		return "ledger"
	case errors.Is(err, analysis.ErrNoConvergence), errors.Is(err, analysis.ErrTimestepTooSmall), errors.Is(err, analysis.ErrTooManySteps):
		return "no-convergence"
	case errors.Is(err, solver.ErrSingularMatrix), errors.Is(err, solver.ErrNonFinite):
		return "singular"
	case errors.Is(err, circuit.ErrNoGround), errors.Is(err, circuit.ErrFloatingNode), errors.Is(err, circuit.ErrBadValue),
		errors.Is(err, circuit.ErrBadModel), errors.Is(err, circuit.ErrSelfConnected), errors.Is(err, circuit.ErrDuplicateName),
		errors.Is(err, circuit.ErrUnknownKind), errors.Is(err, circuit.ErrEmptyCircuit), errors.Is(err, circuit.ErrTooLarge),
		errors.Is(err, circuit.ErrBadWaveform), errors.Is(err, em.ErrNotQuasiStatic), errors.Is(err, em.ErrOutsideModelValidity),
		errors.Is(err, analysis.ErrBadACSpec), errors.Is(err, analysis.ErrBadDCSpec), errors.Is(err, analysis.ErrBadTranSpec),
		errors.Is(err, analysis.ErrUnknownSource), errors.Is(err, analysis.ErrUnknownNode), errors.Is(err, analysis.ErrBadReference):
		return "invalid"
	}
	return "error"
}
