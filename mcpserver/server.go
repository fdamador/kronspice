// SPDX-License-Identifier: GPL-3.0-only OR LicenseRef-kronspice-Commercial
// Copyright (C) 2026 Franklin Amador

// Package mcpserver exposes kronspice to AI assistants through the Model
// Context Protocol (MCP): a JSON-RPC 2.0 server on standard input and
// output whose tools simulate netlists, check them, list and run the
// examples, evolve circuits and export KiCad schematics. Every tool
// returns structured data (the same output.Document `kronspice -json`
// writes, or a documented result object), never prose to be parsed.
//
// The server is a thin layer: it calls the library (simrun, evo, kicad,
// report) in process and adds no simulation logic of its own. It is
// written on the standard library only, following the MCP specification
// (https://modelcontextprotocol.io/specification/2025-06-18): the stdio
// transport carries one JSON-RPC message per line, and the methods served
// are initialize, ping, tools/list and tools/call, with
// notifications/cancelled stopping a running call.
package mcpserver

import (
	"bufio"
	"context"
	"encoding/json"
	"fmt"
	"io"
	"sync"
)

// ProtocolVersion is the newest MCP revision the server speaks.
const ProtocolVersion = "2025-06-18"

// supported lists the revisions the server accepts from a client; any
// other request is answered with ProtocolVersion, as the spec allows.
var supported = map[string]bool{"2025-06-18": true, "2025-03-26": true, "2024-11-05": true}

// JSON-RPC error codes.
const (
	codeParse          = -32700
	codeInvalidRequest = -32600
	codeMethodNotFound = -32601
	codeInvalidParams  = -32602
)

// Config sets up a Server.
type Config struct {
	// Repo is the kronspice repository root (the directory holding go.mod
	// and examples/). Needed by the example tools and by evolve with a
	// config_path; "" disables them with a clear error.
	Repo string
	// Version is reported in serverInfo and in every simulation document.
	Version string
	// GoCmd is the go command used to run examples (default "go").
	GoCmd string
}

// Server is an MCP server. Create it with New and call Serve.
type Server struct {
	cfg   Config
	tools []tool

	wmu sync.Mutex // serializes writes to the output stream
	out io.Writer

	cmu     sync.Mutex
	running map[string]context.CancelFunc // in-flight tools/call by request id
	wg      sync.WaitGroup
}

// New returns a server with the kronspice tools.
func New(cfg Config) *Server {
	if cfg.Version == "" {
		cfg.Version = "dev"
	}
	if cfg.GoCmd == "" {
		cfg.GoCmd = "go"
	}
	s := &Server{cfg: cfg, running: map[string]context.CancelFunc{}}
	s.tools = s.toolSet()
	return s
}

type request struct {
	JSONRPC string          `json:"jsonrpc"`
	ID      json.RawMessage `json:"id,omitempty"`
	Method  string          `json:"method"`
	Params  json.RawMessage `json:"params,omitempty"`
}

type response struct {
	JSONRPC string          `json:"jsonrpc"`
	ID      json.RawMessage `json:"id"`
	Result  any             `json:"result,omitempty"`
	Error   *rpcError       `json:"error,omitempty"`
}

type rpcError struct {
	Code    int    `json:"code"`
	Message string `json:"message"`
}

// Serve reads requests from in and writes responses to out until in ends
// or ctx is cancelled. Tool calls run concurrently. When in ends, Serve
// waits for the calls in flight and answers them before it returns;
// cancelling ctx stops them.
func (s *Server) Serve(ctx context.Context, in io.Reader, out io.Writer) error {
	s.out = out
	ctx, cancel := context.WithCancel(ctx)
	defer func() {
		s.wg.Wait()
		cancel()
	}()
	sc := bufio.NewScanner(in)
	sc.Buffer(make([]byte, 0, 1<<16), 64<<20) // netlists can be large
	for sc.Scan() {
		line := sc.Bytes()
		if len(trimSpace(line)) == 0 {
			continue
		}
		var req request
		if err := json.Unmarshal(line, &req); err != nil {
			s.reply(json.RawMessage("null"), nil, &rpcError{codeParse, "parse error: " + err.Error()})
			continue
		}
		if req.Method == "" {
			// A response from the client (we send no requests) or junk.
			if len(req.ID) > 0 && req.JSONRPC == "" {
				s.reply(req.ID, nil, &rpcError{codeInvalidRequest, "invalid request"})
			}
			continue
		}
		s.dispatch(ctx, req)
		if ctx.Err() != nil {
			break
		}
	}
	return sc.Err()
}

func trimSpace(b []byte) []byte {
	for len(b) > 0 && (b[0] == ' ' || b[0] == '\t' || b[0] == '\r' || b[0] == '\n') {
		b = b[1:]
	}
	for len(b) > 0 && (b[len(b)-1] == ' ' || b[len(b)-1] == '\t' || b[len(b)-1] == '\r' || b[len(b)-1] == '\n') {
		b = b[:len(b)-1]
	}
	return b
}

func (s *Server) dispatch(ctx context.Context, req request) {
	notification := len(req.ID) == 0
	switch req.Method {
	case "initialize":
		var p struct {
			ProtocolVersion string `json:"protocolVersion"`
		}
		_ = json.Unmarshal(req.Params, &p)
		v := ProtocolVersion
		if supported[p.ProtocolVersion] {
			v = p.ProtocolVersion
		}
		s.reply(req.ID, map[string]any{
			"protocolVersion": v,
			"capabilities":    map[string]any{"tools": map[string]any{"listChanged": false}},
			"serverInfo":      map[string]any{"name": "kronspice", "title": "kronspice circuit simulator", "version": s.cfg.Version},
			"instructions":    instructions,
		}, nil)
	case "ping":
		s.reply(req.ID, map[string]any{}, nil)
	case "tools/list":
		list := make([]map[string]any, len(s.tools))
		for i, t := range s.tools {
			list[i] = t.descriptor()
		}
		s.reply(req.ID, map[string]any{"tools": list}, nil)
	case "tools/call":
		if notification {
			return
		}
		var p struct {
			Name      string          `json:"name"`
			Arguments json.RawMessage `json:"arguments"`
		}
		if err := json.Unmarshal(req.Params, &p); err != nil {
			s.reply(req.ID, nil, &rpcError{codeInvalidParams, "invalid params: " + err.Error()})
			return
		}
		t, ok := s.find(p.Name)
		if !ok {
			s.reply(req.ID, nil, &rpcError{codeInvalidParams, fmt.Sprintf("unknown tool %q", p.Name)})
			return
		}
		cctx, cancel := context.WithCancel(ctx)
		key := string(req.ID)
		s.cmu.Lock()
		s.running[key] = cancel
		s.cmu.Unlock()
		s.wg.Add(1)
		go func() {
			defer s.wg.Done()
			defer func() {
				s.cmu.Lock()
				delete(s.running, key)
				s.cmu.Unlock()
				cancel()
			}()
			res := s.call(cctx, t, p.Arguments)
			if cctx.Err() != nil && ctx.Err() == nil {
				// Cancelled by the client: the spec says not to answer.
				return
			}
			s.reply(req.ID, res, nil)
		}()
	case "notifications/cancelled":
		var p struct {
			RequestID json.RawMessage `json:"requestId"`
		}
		if json.Unmarshal(req.Params, &p) == nil {
			s.cmu.Lock()
			if c, ok := s.running[string(p.RequestID)]; ok {
				c()
			}
			s.cmu.Unlock()
		}
	default:
		if notification {
			return // notifications/initialized and others need no answer
		}
		s.reply(req.ID, nil, &rpcError{codeMethodNotFound, "method not found: " + req.Method})
	}
}

func (s *Server) find(name string) (tool, bool) {
	for _, t := range s.tools {
		if t.name == name {
			return t, true
		}
	}
	return tool{}, false
}

// call runs a tool and turns its result or error into a CallToolResult.
// A panic in the library is caught and reported as a tool error (and is a
// bug: CLAUDE.md §8 rule 1).
func (s *Server) call(ctx context.Context, t tool, args json.RawMessage) (res map[string]any) {
	defer func() {
		if r := recover(); r != nil {
			res = toolError(fmt.Sprintf("internal error (please report): %v", r))
		}
	}()
	if len(args) == 0 || string(args) == "null" {
		args = json.RawMessage("{}")
	}
	out, isErr, err := t.run(ctx, args)
	if err != nil {
		return toolError(err.Error())
	}
	text, err := json.MarshalIndent(out, "", "  ")
	if err != nil {
		return toolError("encoding the result: " + err.Error())
	}
	return map[string]any{
		"content":           []map[string]any{{"type": "text", "text": string(text)}},
		"structuredContent": out,
		"isError":           isErr,
	}
}

func toolError(msg string) map[string]any {
	return map[string]any{
		"content": []map[string]any{{"type": "text", "text": msg}},
		"isError": true,
	}
}

func (s *Server) reply(id json.RawMessage, result any, e *rpcError) {
	if len(id) == 0 {
		return
	}
	b, err := json.Marshal(response{JSONRPC: "2.0", ID: id, Result: result, Error: e})
	if err != nil {
		b, _ = json.Marshal(response{JSONRPC: "2.0", ID: id, Error: &rpcError{-32603, "encoding the response: " + err.Error()}})
	}
	s.wmu.Lock()
	defer s.wmu.Unlock()
	s.out.Write(append(b, '\n'))
}

const instructions = `kronspice is a SPICE-compatible analog circuit simulator in Go with an energy ledger on every run.
Start with kronspice_simulate: give it a SPICE netlist (ground is node 0; analyses .op, .dc, .ac, .tran) and read the JSON document. Check "ok"; on failure branch on error.class (syntax, invalid, singular, no-convergence, ledger, timeout, error).
The ledger's residual must be at round-off. model_supplied power comes from idealized elements (negative resistance, controlled sources) and is never inflow from outside; hypothetical power is from hypothesis-mode models and is never real. An energy surplus is a modelling or numerical error, never a discovery.
kronspice_list_examples and kronspice_run_example explore the repository's examples; kronspice_evolve runs the genetic algorithm; kronspice_export_kicad writes a KiCad 8 schematic with an MNA versus Kron-torn results sheet.`
