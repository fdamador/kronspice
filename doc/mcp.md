# kronspice as an MCP server

`cmd/kronspice-mcp` serves kronspice over the
[Model Context Protocol](https://modelcontextprotocol.io) (stdio transport,
revision 2025-06-18, also 2025-03-26 and 2024-11-05), so Claude Code, Claude
Desktop and other MCP clients can drive the simulator as tools. It is a thin
layer over the library (`mcpserver/`, standard library only): the
simulation runs in process, and every tool returns structured JSON.

It does not make simulations faster. Speed comes from the solver (sparse LU,
diakoptics, parallel GA evaluation); the server only lets an assistant call
it.

## Tools

| Tool | What it does |
|---|---|
| `kronspice_simulate` | Run a netlist (`.op`, `.dc`, `.ac`, `.tran`; `.op` if none) and return the `output.Document` that `kronspice -json` writes: node voltages, branch currents, the energy ledger, and on failure `error.class` (`syntax`, `invalid`, `singular`, `no-convergence`, `ledger`, `timeout`, `error`). Long series are thinned to `max_points` samples (default 400, `0` = all); run totals are computed on the full run. Arguments: `netlist`, `solver`, `max_points`, `timeout_sec` (default 60, max 600). |
| `kronspice_check_netlist` | Parse and validate without simulating: nodes, elements (kind, nodes, value, model) and requested analyses, or the error and its class. |
| `kronspice_list_examples` | The examples in `examples/`: name, README summary, whether it is a Go program, and its evolve configs. Argument: `filter`. |
| `kronspice_run_example` | `go run ./examples/NAME [args]` from the repository root; returns exit code, run time and the last `max_output_bytes` of output (default 32 KiB). Examples may write their own result files inside their folder. `timeout_sec` default 300, max 3600. |
| `kronspice_evolve` | Run a GA experiment in memory and return the best design (fitness, gene values or evolved parts, objective errors, model-supplied power, the best netlist), per-generation statistics and, under NSGA-II, the Pareto front. Give `config` (an evolve config object, as in `examples/*/config.json`) with `netlist` (the template or embryo text), or `config_path` (a config inside the repository). `generations`, `population`, `seed`, `workers` override; `timeout_sec` (default 300, max 3600) returns the best so far with `stopped: "timeout"`. Writes nothing to disk. |
| `kronspice_export_kicad` | KiCad 8 schematic text (connectivity checked by reading it back) and, by default, the results sheet: MNA beside Kron's automatically torn solution, as Markdown and CSV. |

The example tools and `config_path` need the repository root: `-repo DIR`,
else `$KRONSPICE_REPO`, else the first directory above the working
directory whose `go.mod` is this module. `config_path`, and the netlist a
config names, must lie inside the repository. Netlists given as text resolve
`.include` against the repository root.

Results are read as the CLAUDE.md §3c rules say: the ledger residual must be
at round-off, `model_supplied` power comes from idealized elements and is
never inflow, `hypothetical` power is never real, and a surplus is a bug to
find. The server's `instructions` (sent on `initialize`) repeat this to the
assistant.

## Claude Code

Inside this repository nothing is needed: `.mcp.json` declares the server
(`go run ./cmd/kronspice-mcp`), and Claude Code asks once whether to enable
it. Check with `/mcp`.

Elsewhere, install the binary and register it (user scope makes it
available in every project):

```bash
go install ./cmd/kronspice-mcp     # from a clone of the repository
claude mcp add --scope user kronspice -- kronspice-mcp -repo /path/to/kronspice
```

## Claude Desktop

Edit `claude_desktop_config.json` (Settings → Developer → Edit Config;
macOS `~/Library/Application Support/Claude/`, Windows `%APPDATA%\Claude\`)
and restart Claude Desktop.

Windows, with the binary from `go install` (in `%USERPROFILE%\go\bin`):

```json
{
  "mcpServers": {
    "kronspice": {
      "command": "C:\\Users\\YOU\\go\\bin\\kronspice-mcp.exe",
      "args": ["-repo", "C:\\go\\github.com\\fdamador\\kronspice"]
    }
  }
}
```

macOS or Linux:

```json
{
  "mcpServers": {
    "kronspice": {
      "command": "/Users/you/go/bin/kronspice-mcp",
      "args": ["-repo", "/Users/you/src/kronspice"]
    }
  }
}
```

`kronspice_run_example` needs the `go` command; if Claude Desktop does not
find it on its `PATH`, pass `"-go", "C:\\Program Files\\Go\\bin\\go.exe"`
(or the full path on macOS) in `args`.

## Docker

The runtime image carries the server (no Go toolchain, so the example
runner is unavailable there; the other tools work):

```bash
docker build -t kronspice .
docker run --rm -i --entrypoint /usr/local/bin/kronspice-mcp kronspice
```

## Trying it by hand

One JSON-RPC message per line on standard input:

```bash
printf '%s\n' \
 '{"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-06-18","capabilities":{},"clientInfo":{"name":"sh","version":"1"}}}' \
 '{"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"kronspice_simulate","arguments":{"netlist":"div\nV1 in 0 10\nR1 in out 1k\nR2 out 0 1k\n.op\n.end\n"}}}' \
 | go run ./cmd/kronspice-mcp
```

The MCP Inspector (`npx @modelcontextprotocol/inspector go run ./cmd/kronspice-mcp`)
gives a browser view of the tools.

## Tests

`go test ./mcpserver ./simrun` drives the server over in-memory pipes:
version negotiation, tool listing, every tool with good and bad arguments,
error classes, thinning, cancellation, repository confinement and the
determinism of evolve (same seed, same best).
