// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package mcpserver

import (
	"bytes"
	"context"
	"encoding/json"
	"errors"
	"fmt"
	"strings"
	"time"

	"github.com/fdamador/kronspice/circuit"
	"github.com/fdamador/kronspice/kicad"
	"github.com/fdamador/kronspice/netlist"
	"github.com/fdamador/kronspice/output"
	"github.com/fdamador/kronspice/report"
	"github.com/fdamador/kronspice/simrun"
	"github.com/fdamador/kronspice/solver"
)

// tool is one MCP tool: its descriptor and its handler. run returns the
// structured result and whether it reports a failure the caller should
// see (isError); a returned error is a bad call (missing argument …).
type tool struct {
	name, title, description string
	input                    map[string]any
	readOnly                 bool
	run                      func(ctx context.Context, args json.RawMessage) (any, bool, error)
}

func (t tool) descriptor() map[string]any {
	return map[string]any{
		"name":        t.name,
		"title":       t.title,
		"description": t.description,
		"inputSchema": t.input,
		"annotations": map[string]any{"readOnlyHint": t.readOnly, "openWorldHint": false},
	}
}

// schema builds an object input schema.
func schema(required []string, props map[string]any) map[string]any {
	s := map[string]any{"type": "object", "properties": props, "additionalProperties": false}
	if len(required) > 0 {
		s["required"] = required
	}
	return s
}

func prop(typ, desc string) map[string]any { return map[string]any{"type": typ, "description": desc} }

// decode unmarshals tool arguments strictly, so a misspelt argument is an
// error rather than silently ignored.
func decode(args json.RawMessage, v any) error {
	dec := json.NewDecoder(bytes.NewReader(args))
	dec.DisallowUnknownFields()
	if err := dec.Decode(v); err != nil {
		return fmt.Errorf("invalid arguments: %v", err)
	}
	return nil
}

// timeout clamps a requested limit in seconds to (0, max], default def.
func timeout(sec, def, max float64) time.Duration {
	if sec <= 0 {
		sec = def
	}
	if sec > max {
		sec = max
	}
	return time.Duration(sec * float64(time.Second))
}

func (s *Server) toolSet() []tool {
	return []tool{
		{
			name:  "kronspice_simulate",
			title: "Simulate a SPICE netlist",
			description: "Run a SPICE netlist through kronspice and return the JSON result document: every analysis the netlist requests " +
				"(.op, .dc, .ac, .tran; .op when none) with node voltages, branch currents and the energy ledger. " +
				"On failure ok is false and error.class is one of syntax, invalid, singular, no-convergence, ledger, timeout, error; " +
				"analyses finished before the failure are kept. Long sweeps and transients are thinned to max_points samples (default 400; 0 keeps all).",
			input: schema([]string{"netlist"}, map[string]any{
				"netlist":     prop("string", "SPICE netlist text: title line, elements, .model cards, analyses, .end. Ground is node 0."),
				"solver":      map[string]any{"type": "string", "enum": []string{"auto", "dense", "sparse"}, "description": "Linear solver backend (default auto)."},
				"max_points":  prop("integer", "Largest number of samples kept per series in .dc, .ac and .tran results (default 400, 0 = all)."),
				"timeout_sec": prop("number", "Wall-clock limit in seconds (default 60, at most 600)."),
			}),
			readOnly: true,
			run:      s.simulate,
		},
		{
			name:  "kronspice_check_netlist",
			title: "Check a netlist without simulating",
			description: "Parse and validate a SPICE netlist and describe it: title, nodes, elements with their kinds, nodes and values, " +
				"and the analyses it requests. Use it to find syntax or topology errors before simulating.",
			input: schema([]string{"netlist"}, map[string]any{
				"netlist": prop("string", "SPICE netlist text."),
			}),
			readOnly: true,
			run:      s.check,
		},
		{
			name:  "kronspice_list_examples",
			title: "List the kronspice examples",
			description: "List the examples in the repository's examples/ folder: name, one-line summary from its README, whether it is a " +
				"runnable Go program, and the evolve configs it ships (usable with kronspice_evolve's config_path).",
			input:    schema(nil, map[string]any{"filter": prop("string", "Only examples whose name or summary contains this text (case ignored).")}),
			readOnly: true,
			run:      s.listExamples,
		},
		{
			name:  "kronspice_run_example",
			title: "Run a kronspice example",
			description: "Run one example program (go run ./examples/NAME) from the repository root and return its exit status and output " +
				"(the last max_output_bytes, default 32768). Examples may write their result files (CSV, figures, exports) inside their own folder. " +
				"Some examples take minutes; set timeout_sec (default 300, at most 3600).",
			input: schema([]string{"name"}, map[string]any{
				"name":             prop("string", "Example folder name, as kronspice_list_examples gives it."),
				"args":             map[string]any{"type": "array", "items": map[string]any{"type": "string"}, "description": "Command-line arguments passed to the example program."},
				"timeout_sec":      prop("number", "Wall-clock limit in seconds (default 300, at most 3600)."),
				"max_output_bytes": prop("integer", "Bytes of output returned, from the end (default 32768)."),
			}),
			run: s.runExample,
		},
		{
			name:  "kronspice_evolve",
			title: "Evolve a circuit with the genetic algorithm",
			description: "Run a kronspice genetic-algorithm experiment in memory and return the best design: fitness, gene values (or evolved parts), " +
				"per-objective errors, model-supplied power, the best netlist, per-generation statistics and, for NSGA-II, the Pareto front. " +
				"Give either config (the evolve JSON config object, as in examples/*/config.json, without its netlist field) together with netlist " +
				"(the template or embryo netlist text), or config_path (a config file inside the repository, e.g. examples/rc_lowpass_values/config.json). " +
				"generations, population and seed override the config. Nothing is written to disk.",
			input: schema(nil, map[string]any{
				"config":      map[string]any{"type": "object", "description": "Evolve config object (evo.Config: name, genes or topology, objectives, ga)."},
				"netlist":     prop("string", "Template or embryo netlist text, used with config."),
				"config_path": prop("string", "Path of a config file inside the repository, relative to its root."),
				"generations": prop("integer", "Override ga.generations."),
				"population":  prop("integer", "Override ga.population."),
				"seed":        prop("integer", "Override ga.seed."),
				"workers":     prop("integer", "Worker goroutines (default: all CPUs)."),
				"timeout_sec": prop("number", "Wall-clock limit for the whole run in seconds (default 300, at most 3600); the best so far is returned if it is reached."),
			}),
			readOnly: true,
			run:      s.evolve,
		},
		{
			name:  "kronspice_export_kicad",
			title: "Export a netlist to KiCad",
			description: "Convert a SPICE netlist to a KiCad 8 schematic (.kicad_sch text, connectivity checked by reading it back) and, with results " +
				"(default true), compute the results sheet: the MNA solution beside Kron's automatically torn solution, the torn links and power invariance, " +
				"as Markdown and CSV. Returns the file contents; save them where you need them.",
			input: schema([]string{"netlist"}, map[string]any{
				"netlist": prop("string", "SPICE netlist text."),
				"project": prop("string", "KiCad project name (default kronspice)."),
				"results": prop("boolean", "Also compute the MNA vs Kron results sheet (default true)."),
				"pieces":  prop("integer", "Pieces asked of the automatic Kron tearing (default 4)."),
				"freq":    prop("number", "AC frequency for the results sheet in Hz (0: middle of the netlist's .ac sweep, or DC)."),
			}),
			readOnly: true,
			run:      s.exportKiCad,
		},
	}
}

// simulate runs kronspice_simulate.
func (s *Server) simulate(ctx context.Context, args json.RawMessage) (any, bool, error) {
	var a struct {
		Netlist    string  `json:"netlist"`
		Solver     string  `json:"solver"`
		MaxPoints  *int    `json:"max_points"`
		TimeoutSec float64 `json:"timeout_sec"`
	}
	if err := decode(args, &a); err != nil {
		return nil, false, err
	}
	if strings.TrimSpace(a.Netlist) == "" {
		return nil, false, errors.New("netlist is empty")
	}
	be, ok := map[string]solver.Backend{"": solver.Auto, "auto": solver.Auto, "dense": solver.DenseLU, "sparse": solver.SparseLU}[a.Solver]
	if !ok {
		return nil, false, fmt.Errorf("unknown solver %q (auto, dense or sparse)", a.Solver)
	}
	ctx, cancel := context.WithTimeout(ctx, timeout(a.TimeoutSec, 60, 600))
	defer cancel()
	doc, _ := simrun.NetlistString(ctx, a.Netlist, simrun.Options{Dir: s.includeDir(), Backend: be, Version: s.cfg.Version})
	max := 400
	if a.MaxPoints != nil {
		max = *a.MaxPoints
	}
	thin(doc, max)
	return doc, !doc.OK, nil
}

// includeDir is where .include paths in a netlist given as text resolve:
// the repository root when known.
func (s *Server) includeDir() string {
	if s.cfg.Repo != "" {
		return s.cfg.Repo
	}
	return "."
}

// netlistSummary is kronspice_check_netlist's result.
type netlistSummary struct {
	OK       bool              `json:"ok"`
	Error    *output.ErrorInfo `json:"error,omitempty"`
	Title    string            `json:"title,omitempty"`
	Nodes    []string          `json:"nodes,omitempty"`
	Elements []elementInfo     `json:"elements,omitempty"`
	Analyses []string          `json:"analyses,omitempty"`
}

type elementInfo struct {
	Name  string   `json:"name"`
	Kind  string   `json:"kind"`
	Nodes []string `json:"nodes"`
	Value float64  `json:"value"`
	Model string   `json:"model,omitempty"`
}

func (s *Server) check(_ context.Context, args json.RawMessage) (any, bool, error) {
	var a struct {
		Netlist string `json:"netlist"`
	}
	if err := decode(args, &a); err != nil {
		return nil, false, err
	}
	fail := func(err error) (any, bool, error) {
		return netlistSummary{Error: &output.ErrorInfo{Class: simrun.ErrorClass(err), Message: err.Error()}}, true, nil
	}
	deck, err := netlist.ParseWith(strings.NewReader(a.Netlist), netlist.FileOptions(s.includeDir()))
	if err != nil {
		return fail(err)
	}
	c, err := circuit.FromDeck(deck)
	if err != nil {
		return fail(err)
	}
	if err := c.Validate(); err != nil {
		return fail(err)
	}
	sum := netlistSummary{OK: true, Title: deck.Title, Nodes: append([]string(nil), c.NodeNames...)}
	for _, e := range c.Elements {
		ei := elementInfo{Name: e.Name, Kind: string(rune(e.Kind)), Value: e.Value, Model: e.Model}
		for _, n := range e.Nodes {
			ei.Nodes = append(ei.Nodes, c.NodeNames[n])
		}
		for _, n := range e.Extra {
			ei.Nodes = append(ei.Nodes, c.NodeNames[n])
		}
		sum.Elements = append(sum.Elements, ei)
	}
	for _, an := range deck.Analyses {
		sum.Analyses = append(sum.Analyses, an.Kind)
	}
	return sum, false, nil
}

// kicadResult is kronspice_export_kicad's result.
type kicadResult struct {
	Schematic       string  `json:"kicad_sch"`
	ResultsMarkdown string  `json:"results_md,omitempty"`
	ResultsCSV      string  `json:"results_csv,omitempty"`
	ResultsError    string  `json:"results_error,omitempty"`
	MaxDiff         float64 `json:"max_relative_difference_torn_vs_mna,omitempty"`
}

func (s *Server) exportKiCad(_ context.Context, args json.RawMessage) (any, bool, error) {
	var a struct {
		Netlist string  `json:"netlist"`
		Project string  `json:"project"`
		Results *bool   `json:"results"`
		Pieces  int     `json:"pieces"`
		Freq    float64 `json:"freq"`
	}
	if err := decode(args, &a); err != nil {
		return nil, false, err
	}
	if strings.TrimSpace(a.Netlist) == "" {
		return nil, false, errors.New("netlist is empty")
	}
	var b bytes.Buffer
	if err := kicad.Write(&b, a.Netlist, kicad.Options{Project: a.Project}); err != nil {
		return kicadResult{ResultsError: err.Error()}, true, nil
	}
	if _, err := kicad.Read(b.String()); err != nil {
		return kicadResult{ResultsError: "schematic check: " + err.Error()}, true, nil
	}
	res := kicadResult{Schematic: b.String()}
	if a.Results != nil && !*a.Results {
		return res, false, nil
	}
	sh, err := report.Compute(a.Netlist, report.Options{Source: a.Project, Pieces: a.Pieces, Freq: a.Freq})
	if err != nil {
		res.ResultsError = err.Error()
		return res, false, nil
	}
	var md, csv bytes.Buffer
	sh.Markdown(&md, 40)
	sh.CSV(&csv)
	res.ResultsMarkdown, res.ResultsCSV, res.MaxDiff = md.String(), csv.String(), sh.MaxDiff
	return res, false, nil
}
