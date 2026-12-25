// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

package mcpserver

import (
	"bufio"
	"context"
	"encoding/json"
	"io"
	"math"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
	"time"

	"github.com/fdamador/kronspice/output"
)

// client drives a Server over in-memory pipes, as an MCP client would.
type client struct {
	t    *testing.T
	in   *io.PipeWriter
	out  *bufio.Scanner
	done chan error
	id   int
}

func start(t *testing.T, cfg Config) *client {
	t.Helper()
	inR, inW := io.Pipe()
	outR, outW := io.Pipe()
	c := &client{t: t, in: inW, done: make(chan error, 1)}
	c.out = bufio.NewScanner(outR)
	c.out.Buffer(make([]byte, 0, 1<<16), 64<<20)
	go func() {
		c.done <- New(cfg).Serve(context.Background(), inR, outW)
		outW.Close()
	}()
	t.Cleanup(func() {
		inW.Close()
		select {
		case <-c.done:
		case <-time.After(30 * time.Second):
			t.Error("server did not stop")
		}
	})
	return c
}

func (c *client) send(v any) {
	c.t.Helper()
	b, err := json.Marshal(v)
	if err != nil {
		c.t.Fatal(err)
	}
	if _, err := c.in.Write(append(b, '\n')); err != nil {
		c.t.Fatal(err)
	}
}

type reply struct {
	ID     json.RawMessage `json:"id"`
	Result json.RawMessage `json:"result"`
	Error  *rpcError       `json:"error"`
}

func (c *client) read() reply {
	c.t.Helper()
	if !c.out.Scan() {
		c.t.Fatalf("no reply: %v", c.out.Err())
	}
	var r reply
	if err := json.Unmarshal(c.out.Bytes(), &r); err != nil {
		c.t.Fatalf("bad reply %q: %v", c.out.Text(), err)
	}
	return r
}

// request sends a request and returns its reply (calls are answered in
// order here because each test waits for one before the next).
func (c *client) request(method string, params any) reply {
	c.t.Helper()
	c.id++
	c.send(map[string]any{"jsonrpc": "2.0", "id": c.id, "method": method, "params": params})
	r := c.read()
	if string(r.ID) != strings.TrimSpace(string(mustJSON(c.id))) {
		c.t.Fatalf("reply id %s, want %d", r.ID, c.id)
	}
	return r
}

type callResult struct {
	Content []struct {
		Type, Text string
	} `json:"content"`
	Structured json.RawMessage `json:"structuredContent"`
	IsError    bool            `json:"isError"`
}

// call runs a tool and decodes its structured result into v (if not nil).
func (c *client) call(name string, args any, v any) callResult {
	c.t.Helper()
	r := c.request("tools/call", map[string]any{"name": name, "arguments": args})
	if r.Error != nil {
		c.t.Fatalf("%s: rpc error %d %s", name, r.Error.Code, r.Error.Message)
	}
	var cr callResult
	if err := json.Unmarshal(r.Result, &cr); err != nil {
		c.t.Fatal(err)
	}
	if len(cr.Content) != 1 || cr.Content[0].Type != "text" {
		c.t.Fatalf("%s: content %+v", name, cr.Content)
	}
	if v != nil {
		if len(cr.Structured) == 0 {
			c.t.Fatalf("%s: no structured content: %s", name, cr.Content[0].Text)
		}
		if err := json.Unmarshal(cr.Structured, v); err != nil {
			c.t.Fatal(err)
		}
		// The text block carries the same JSON for clients without
		// structured content.
		var fromText any
		if err := json.Unmarshal([]byte(cr.Content[0].Text), &fromText); err != nil {
			c.t.Fatalf("%s: text is not JSON: %v", name, err)
		}
	}
	return cr
}

func mustJSON(v any) []byte { b, _ := json.Marshal(v); return b }

const divider = `divider
V1 in 0 10
R1 in out 1k
R2 out 0 1k
.op
.end
`

func TestInitializeAndList(t *testing.T) {
	c := start(t, Config{Version: "v-test"})
	for _, tc := range []struct{ asked, want string }{
		{"2025-06-18", "2025-06-18"},
		{"2024-11-05", "2024-11-05"},
		{"1999-01-01", ProtocolVersion},
	} {
		r := c.request("initialize", map[string]any{"protocolVersion": tc.asked, "capabilities": map[string]any{},
			"clientInfo": map[string]any{"name": "test", "version": "1"}})
		var res struct {
			ProtocolVersion string `json:"protocolVersion"`
			ServerInfo      struct{ Name, Version string }
			Capabilities    map[string]any
		}
		if err := json.Unmarshal(r.Result, &res); err != nil {
			t.Fatal(err)
		}
		if res.ProtocolVersion != tc.want || res.ServerInfo.Name != "kronspice" || res.ServerInfo.Version != "v-test" || res.Capabilities["tools"] == nil {
			t.Errorf("initialize %s: %+v", tc.asked, res)
		}
	}
	c.send(map[string]any{"jsonrpc": "2.0", "method": "notifications/initialized"}) // no reply expected
	if r := c.request("ping", nil); r.Error != nil || string(r.Result) != "{}" {
		t.Errorf("ping: %+v", r)
	}
	r := c.request("tools/list", nil)
	var lr struct {
		Tools []struct {
			Name        string
			Description string
			InputSchema map[string]any `json:"inputSchema"`
		}
	}
	if err := json.Unmarshal(r.Result, &lr); err != nil {
		t.Fatal(err)
	}
	want := []string{"kronspice_simulate", "kronspice_check_netlist", "kronspice_list_examples", "kronspice_run_example", "kronspice_evolve", "kronspice_export_kicad"}
	if len(lr.Tools) != len(want) {
		t.Fatalf("%d tools, want %d", len(lr.Tools), len(want))
	}
	for i, tl := range lr.Tools {
		if tl.Name != want[i] || tl.Description == "" || tl.InputSchema["type"] != "object" {
			t.Errorf("tool %d: %+v", i, tl)
		}
	}
	if r := c.request("no/such", nil); r.Error == nil || r.Error.Code != codeMethodNotFound {
		t.Errorf("unknown method: %+v", r)
	}
	if r := c.request("tools/call", map[string]any{"name": "nope"}); r.Error == nil || r.Error.Code != codeInvalidParams {
		t.Errorf("unknown tool: %+v", r)
	}
	// A malformed line gets a parse error and the server keeps going.
	c.in.Write([]byte("{not json\n"))
	if r := c.read(); r.Error == nil || r.Error.Code != codeParse {
		t.Errorf("parse error: %+v", r)
	}
	if r := c.request("ping", nil); r.Error != nil {
		t.Errorf("ping after parse error: %+v", r)
	}
}

func TestSimulate(t *testing.T) {
	c := start(t, Config{})
	var doc output.Document
	cr := c.call("kronspice_simulate", map[string]any{"netlist": divider}, &doc)
	if cr.IsError || !doc.OK || len(doc.Analyses) != 1 || doc.Analyses[0].OP == nil {
		t.Fatalf("divider: %+v", doc)
	}
	op := doc.Analyses[0].OP
	if v := op.Nodes["out"]; math.Abs(v-5) > 1e-12 {
		t.Errorf("V(out) = %g, want 5", v)
	}
	if l := op.Ledger; l == nil || math.Abs(l.Inflow-0.05) > 1e-12 || math.Abs(l.Residual) > 1e-12 {
		t.Errorf("ledger %+v", l)
	}

	// Failures come back as a document with the error class, isError set.
	for _, tc := range []struct{ netlist, class string }{
		{"bad\nR1 a 0 1k\nV1 a 0 xyz\n.op\n.end\n", "syntax"},
		{"float\nV1 a 0 1\nR1 a 0 1k\nR2 b c 1k\n.op\n.end\n", "invalid"},
		{"loop\nV1 a 0 1\nV2 a 0 2\n.op\n.end\n", "singular"},
	} {
		var d output.Document
		cr := c.call("kronspice_simulate", map[string]any{"netlist": tc.netlist}, &d)
		if !cr.IsError || d.OK || d.Error == nil || d.Error.Class != tc.class {
			t.Errorf("%q: isError %v, %+v", strings.SplitN(tc.netlist, "\n", 2)[0], cr.IsError, d.Error)
		}
	}

	// A bad argument is a tool error with a message, not a document.
	cr = c.call("kronspice_simulate", map[string]any{"netlist": divider, "solvr": "dense"}, nil)
	if !cr.IsError || !strings.Contains(cr.Content[0].Text, "solvr") {
		t.Errorf("unknown argument: %+v", cr)
	}
	cr = c.call("kronspice_simulate", map[string]any{"netlist": divider, "solver": "qr"}, nil)
	if !cr.IsError {
		t.Errorf("bad solver accepted")
	}
}

func TestSimulateThinsLongSeries(t *testing.T) {
	c := start(t, Config{})
	rc := "rc\nV1 in 0 PULSE(0 1 0 1n 1n 1 2)\nR1 in out 1k\nC1 out 0 1u\n.tran 1u 5m\n.ac dec 100 1 1meg\n.end\n"
	var full, thinned output.Document
	c.call("kronspice_simulate", map[string]any{"netlist": rc, "max_points": 0}, &full)
	c.call("kronspice_simulate", map[string]any{"netlist": rc, "max_points": 50}, &thinned)
	if !full.OK || !thinned.OK {
		t.Fatalf("rc failed: %+v %+v", full.Error, thinned.Error)
	}
	ft, tt := full.Analyses[0].Tran, thinned.Analyses[0].Tran
	if len(ft.Time) != 5001 || len(tt.Time) != 50 || len(tt.V["out"]) != 50 || len(tt.Ledger.Inflow) != 50 {
		t.Fatalf("tran lengths full %d, thinned %d/%d/%d", len(ft.Time), len(tt.Time), len(tt.V["out"]), len(tt.Ledger.Inflow))
	}
	if tt.Time[0] != ft.Time[0] || tt.Time[49] != ft.Time[5000] || tt.V["out"][49] != ft.V["out"][5000] {
		t.Error("thinning lost an end point")
	}
	if tt.Ledger.EnergyIn != ft.Ledger.EnergyIn || tt.Ledger.MaxRelativeResidual != ft.Ledger.MaxRelativeResidual {
		t.Error("run totals changed by thinning")
	}
	fa, ta := full.Analyses[1].AC, thinned.Analyses[1].AC
	if len(fa.Freq) <= 50 || len(ta.Freq) != 50 || len(ta.V["out"].Mag) != 50 || len(ta.Ledger.Residual) != 50 {
		t.Errorf("ac lengths full %d, thinned %d", len(fa.Freq), len(ta.Freq))
	}
	// Default keeps at most 400.
	var def output.Document
	c.call("kronspice_simulate", map[string]any{"netlist": rc}, &def)
	if n := len(def.Analyses[0].Tran.Time); n != 400 {
		t.Errorf("default max_points kept %d", n)
	}
}

func TestPicks(t *testing.T) {
	if picks(10, 20) != nil || picks(10, 10) != nil {
		t.Error("short series thinned")
	}
	idx := picks(1001, 5)
	want := []int{0, 250, 500, 750, 1000}
	for i := range want {
		if idx[i] != want[i] {
			t.Fatalf("picks = %v, want %v", idx, want)
		}
	}
}

func TestCheckNetlist(t *testing.T) {
	c := start(t, Config{})
	var s netlistSummary
	if cr := c.call("kronspice_check_netlist", map[string]any{"netlist": divider}, &s); cr.IsError || !s.OK {
		t.Fatalf("divider: %+v", s)
	}
	if len(s.Elements) != 3 || s.Elements[1].Name != "R1" || s.Elements[1].Kind != "R" || s.Elements[1].Value != 1000 ||
		strings.Join(s.Elements[1].Nodes, ",") != "in,out" || len(s.Analyses) != 1 || s.Analyses[0] != "op" {
		t.Errorf("summary %+v", s)
	}
	s = netlistSummary{}
	if cr := c.call("kronspice_check_netlist", map[string]any{"netlist": "x\nR1 a b 1k\n.end\n"}, &s); !cr.IsError || s.OK || s.Error.Class != "invalid" {
		t.Errorf("no ground: %+v", s)
	}
}

func TestExportKiCad(t *testing.T) {
	c := start(t, Config{})
	var r kicadResult
	if cr := c.call("kronspice_export_kicad", map[string]any{"netlist": divider, "project": "div"}, &r); cr.IsError {
		t.Fatalf("export: %+v", r)
	}
	if !strings.HasPrefix(r.Schematic, "(kicad_sch") || !strings.Contains(r.ResultsMarkdown, "MNA") || r.ResultsCSV == "" || r.MaxDiff > 1e-9 {
		t.Errorf("export: sch %d bytes, md %q, diff %g, err %q", len(r.Schematic), firstLine(r.ResultsMarkdown), r.MaxDiff, r.ResultsError)
	}
	r = kicadResult{}
	c.call("kronspice_export_kicad", map[string]any{"netlist": divider, "results": false}, &r)
	if r.Schematic == "" || r.ResultsMarkdown != "" {
		t.Errorf("results false: md %q", r.ResultsMarkdown)
	}
}

func firstLine(s string) string { return strings.SplitN(s, "\n", 2)[0] }

const rcTemplate = `rc template
V1 in 0 DC 0 AC 1
R1 in out 1k
C1 out 0 1n
.ac dec 20 10 100k
.end
`

func TestEvolveInline(t *testing.T) {
	c := start(t, Config{})
	cfg := map[string]any{
		"name": "rc_test",
		"genes": []map[string]any{
			{"element": "R1", "min": 100, "max": 1e6},
			{"element": "C1", "min": 1e-10, "max": 1e-5},
		},
		"objectives": []map[string]any{{"kind": "cutoff", "node": "out", "target_hz": 1000}},
		"ga":         map[string]any{"population": 24, "generations": 30, "seed": 7, "timeout_ms": 20000},
	}
	var r evolveResult
	cr := c.call("kronspice_evolve", map[string]any{"config": cfg, "netlist": rcTemplate, "workers": 2}, &r)
	if cr.IsError || r.Stopped != "" {
		t.Fatalf("evolve: %+v", r)
	}
	if r.Name != "rc_test" || r.Algorithm != "weighted" || !r.Done || len(r.History) == 0 || r.Evaluations == 0 {
		t.Errorf("run: %+v", r)
	}
	b := r.Best
	if b.Values["R1"] <= 0 || b.Values["C1"] <= 0 || len(b.Objectives) != 1 || !strings.Contains(b.Netlist, ".ac dec 20 10 100k") {
		t.Errorf("best: %+v", b)
	}
	// The best design's cutoff 1/(2πRC) is near 1 kHz.
	if f := 1 / (2 * math.Pi * b.Values["R1"] * b.Values["C1"]); math.Abs(f-1000)/1000 > 0.1 {
		t.Errorf("cutoff %g Hz", f)
	}

	// Determinism (CLAUDE.md §1 goal 5): the same seed gives the same best.
	var r2 evolveResult
	c.call("kronspice_evolve", map[string]any{"config": cfg, "netlist": rcTemplate, "workers": 3}, &r2)
	if r2.Best.Fitness != b.Fitness || r2.Best.Values["R1"] != b.Values["R1"] {
		t.Errorf("not deterministic: %g vs %g", r2.Best.Fitness, b.Fitness)
	}

	for name, args := range map[string]map[string]any{
		"no netlist":   {"config": cfg},
		"both":         {"config": cfg, "netlist": rcTemplate, "config_path": "x.json"},
		"neither":      {},
		"unknown key":  {"config": map[string]any{"nme": "x"}, "netlist": rcTemplate},
		"path no repo": {"config_path": "examples/rc_lowpass_values/config.json"},
	} {
		if cr := c.call("kronspice_evolve", args, nil); !cr.IsError {
			t.Errorf("%s: accepted", name)
		}
	}
}

// fakeRepo makes a minimal repository with one runnable example and one
// config-only example.
func fakeRepo(t *testing.T) string {
	t.Helper()
	dir := t.TempDir()
	write := func(p, s string) {
		p = filepath.Join(dir, p)
		if err := os.MkdirAll(filepath.Dir(p), 0o755); err != nil {
			t.Fatal(err)
		}
		if err := os.WriteFile(p, []byte(s), 0o644); err != nil {
			t.Fatal(err)
		}
	}
	write("go.mod", "module github.com/fdamador/kronspice\n\ngo 1.21\n")
	write("examples/hello/README.md", "# Hello\n\nSays hello and its arguments.\n\nMore text.\n")
	write("examples/hello/main.go", "package main\n\nimport (\n\t\"fmt\"\n\t\"os\"\n)\n\nfunc main() {\n\tfmt.Println(\"hello\", os.Args[1:])\n\tif len(os.Args) > 1 && os.Args[1] == \"fail\" {\n\t\tos.Exit(3)\n\t}\n}\n")
	write("examples/rc/README.md", "# RC\n\nEvolve an RC low-pass.\n")
	write("examples/rc/config.json", `{"name":"rc","netlist":"circuit.cir","genes":[{"element":"R1","min":100,"max":1e6},{"element":"C1","min":1e-10,"max":1e-5}],"objectives":[{"kind":"cutoff","node":"out","target_hz":1000}],"ga":{"population":10,"generations":3,"seed":1,"timeout_ms":20000}}`)
	write("examples/rc/circuit.cir", rcTemplate)
	write("examples/rc/escape.json", `{"name":"x","netlist":"../../../outside.cir","genes":[{"element":"R1","min":1,"max":2}],"objectives":[{"kind":"cutoff","node":"out","target_hz":1}]}`)
	write("examples/notes/README.md", "# Notes only\n")
	return dir
}

func TestExamplesAndRepoTools(t *testing.T) {
	repo := fakeRepo(t)
	if got := FindRepo(filepath.Join(repo, "examples", "hello")); got != repo {
		t.Errorf("FindRepo = %q, want %q", got, repo)
	}
	if got := FindRepo(t.TempDir()); got != "" {
		t.Errorf("FindRepo outside = %q", got)
	}
	c := start(t, Config{Repo: repo})
	var lr struct {
		Examples []exampleInfo `json:"examples"`
	}
	c.call("kronspice_list_examples", map[string]any{}, &lr)
	if len(lr.Examples) != 2 || lr.Examples[0].Name != "hello" || !lr.Examples[0].Runnable ||
		lr.Examples[0].Summary != "Says hello and its arguments." || lr.Examples[1].Name != "rc" || lr.Examples[1].Runnable ||
		len(lr.Examples[1].Configs) != 1 || lr.Examples[1].Configs[0] != "examples/rc/config.json" {
		t.Errorf("examples %+v", lr.Examples)
	}
	c.call("kronspice_list_examples", map[string]any{"filter": "LOW-PASS"}, &lr)
	if len(lr.Examples) != 1 || lr.Examples[0].Name != "rc" {
		t.Errorf("filter: %+v", lr.Examples)
	}

	var r evolveResult
	if cr := c.call("kronspice_evolve", map[string]any{"config_path": "examples/rc/config.json"}, &r); cr.IsError || r.Name != "rc" || !r.Done {
		t.Errorf("config_path: %+v", r)
	}
	for _, p := range []string{"../outside.json", "examples/rc/escape.json", filepath.Join(t.TempDir(), "abs.json")} {
		if cr := c.call("kronspice_evolve", map[string]any{"config_path": p}, nil); !cr.IsError || !strings.Contains(cr.Content[0].Text, "outside") {
			t.Errorf("%s: %s", p, cr.Content[0].Text)
		}
	}

	for _, name := range []string{"../hello", "nope", "notes", "rc"} {
		if cr := c.call("kronspice_run_example", map[string]any{"name": name}, nil); !cr.IsError {
			t.Errorf("run %q accepted", name)
		}
	}
	if _, err := exec.LookPath("go"); err != nil {
		t.Skip("no go command")
	}
	var rr runResult
	cr := c.call("kronspice_run_example", map[string]any{"name": "hello", "args": []string{"a", "b c"}}, &rr)
	if cr.IsError || rr.ExitCode != 0 || !strings.Contains(rr.Output, "hello [a b c]") {
		t.Errorf("run hello: %+v", rr)
	}
	cr = c.call("kronspice_run_example", map[string]any{"name": "hello", "args": []string{"fail"}, "max_output_bytes": 4}, &rr)
	if !cr.IsError || rr.ExitCode == 0 || !rr.Truncated || len(rr.Output) != 4 {
		t.Errorf("run fail: %+v", rr)
	}
}

func TestNoRepo(t *testing.T) {
	c := start(t, Config{})
	for _, tool := range []string{"kronspice_list_examples", "kronspice_run_example"} {
		cr := c.call(tool, map[string]any{"name": "x"}, nil)
		if tool == "kronspice_list_examples" {
			cr = c.call(tool, map[string]any{}, nil)
		}
		if !cr.IsError || !strings.Contains(cr.Content[0].Text, "-repo") {
			t.Errorf("%s: %+v", tool, cr)
		}
	}
}

func TestCancel(t *testing.T) {
	c := start(t, Config{})
	// A long transient, cancelled by the client: no reply is sent for it,
	// and the server stays responsive.
	long := "long\nV1 in 0 SIN(0 1 1meg)\nR1 in out 1k\nC1 out 0 1n\n.tran 1n 1\n.end\n"
	c.id++
	slow := c.id
	c.send(map[string]any{"jsonrpc": "2.0", "id": slow, "method": "tools/call",
		"params": map[string]any{"name": "kronspice_simulate", "arguments": map[string]any{"netlist": long}}})
	time.Sleep(100 * time.Millisecond)
	c.send(map[string]any{"jsonrpc": "2.0", "method": "notifications/cancelled", "params": map[string]any{"requestId": slow}})
	r := c.request("ping", nil)
	if r.Error != nil {
		t.Fatalf("ping: %+v", r)
	}
}

func TestReadmeSummary(t *testing.T) {
	p := filepath.Join(t.TempDir(), "README.md")
	os.WriteFile(p, []byte("# T\n\n![fig](x.png)\n\nFirst line\nsecond line.\n\nNext.\n"), 0o644)
	if s := readmeSummary(p); s != "First line second line." {
		t.Errorf("summary %q", s)
	}
	os.WriteFile(p, []byte("# T\n\n"+strings.Repeat("word ", 200)), 0o644)
	if s := readmeSummary(p); len([]rune(s)) != 298 || !strings.HasSuffix(s, "…") {
		t.Errorf("long summary %d runes", len([]rune(s)))
	}
}
