# 0. How kronspice is built and how to use it

This chapter comes before the physics. It says how the code is organized
and developed, which rules every change has to pass, and the three ways to
use the engine: the command-line tool, the evolution runner and the Go
library. The later chapters assume what is set out here. They run
netlists without explaining the command line again, and they quote
tolerances, ledgers and twin tests without saying where those come from.

## 0.1 One design document, many checks

The project is developed from one design document,
[CLAUDE.md](../CLAUDE.md) at the repository root. It holds the goals,
the package layout and the direction of imports, the numerical design
(modified nodal analysis, Newton, integration, the linear solvers), Kron's
methods, the energy ledger, the rules for Maxwell compliance, the register
of hypotheses under test, the reference list and the milestones. The code
is written mostly with Claude Code, an AI coding assistant that reads
CLAUDE.md at the start of every session and has to follow it. The project
owner decides what to build, which hypotheses go into the register and
when a design choice changes. Those decisions are written into CLAUDE.md
with their dates, so the next session starts from them instead of from
memory.

So the document carries rules, and the tests make sure the rules are
followed. Nothing is accepted because it looks right. A change is done
when it passes checks of four kinds:

1. **Golden tests against ngspice.** 36 test circuits (DC, AC and
   transient; diodes, BJTs, MOSFET levels 1–3, coupled inductors) have
   reference outputs computed by ngspice-39 and committed under
   `testdata/golden/`. Node voltages must agree within
   `max(1e-6 V, 1e-3 relative)`, and every circuit runs on both linear
   solvers. A tolerance is never loosened unless the test says why.
2. **Twin tests.** Every alternative formulation is checked against the
   plain one. Kron's mesh, node and torn solutions are checked against MNA
   to 1e-9 relative (§3a rule 4). The quaternion, spacetime-algebra and
   vector-calculus forms of the field equations are checked against each
   other (§3c). Geometric-algebra power is checked against IEEE 1459. A
   difference between two forms that should be equivalent is a bug.
3. **The energy ledger.** Every analysis in every test books power per
   element and per channel, and its residual has to stay at round-off
   (chapter 1). A residual above that is a modelling or numerical error.
   It is never reported as a finding.
4. **Known values.** Every device, coupling model and example has tests
   against an analytic result, a published measurement or a cited
   calculation, with the source in a comment above the code.

Before work is called finished, `go test -race ./...` has to pass, because
the engine's promise of safe parallel evaluation (no shared mutable state)
is only as good as the race detector says it is.

## 0.2 How a feature is added

The work goes in milestones (CLAUDE.md §9). Each one is done when a
stated test passes, and it gets a report in `doc/` with the measured
results (`doc/M1.md` to `doc/M9n.md`). The order matters. Linear MNA came
before devices, devices before evolution, and Kron's frame came only once
it could be checked against MNA. `doc/STATUS.md` lists what each package
does today.

Within a milestone a change follows a fixed pattern:

- **Cite before coding.** Equations come from a published source (a book
  chapter, a paper's equation number, a patent's page and line), and the
  source goes in a comment. Code is never copied from GPL projects such
  as ngspice or Xyce. They are read for their equations and used as
  references for results (§6).
- **Typed errors, no panics.** A genetic algorithm produces floating
  nodes, shorted sources and circuits that never converge. Library code
  returns sentinel errors (`solver.ErrSingularMatrix`,
  `analysis.ErrNoConvergence`, `circuit.ErrFloatingNode`, …), every
  analysis takes a `context` deadline, and the GA turns each error class
  into a penalty.
- **Every device carries every channel.** A new element embeds
  `device.Base` and so gets an external port on every channel in the
  registry (light, thermal, magnetic, …, neutrino), even ones with no
  model yet (§3.1). `TestAllChannelsPresent` enforces it.
- **Licence header.** Every new file starts with the SPDX line
  `GPL-3.0-only OR LicenseRef-kronspice-Commercial` and the copyright
  line, and outside code is accepted only under MIT, BSD or Apache-2.0.

An **example** (the unit most chapters are built from) has a fixed shape
too: a `main.go` with a package comment, a `main_test.go` that checks
known values and a closed ledger, often an `export_test.go` that writes the
example's circuits to `export/` as a netlist, a KiCad schematic and a
results sheet, a README with the construction, results and sources, and a
row in the examples index (the README of [examples](../examples)). Finally it gets a
place in one of this book's chapters. `go test ./book` fails if any
example folder is cited by no chapter, or if a chapter cites one that does
not exist.

**Hypotheses** follow their own rule (CLAUDE.md §1, "Hypotheses under
test"). An idea beyond established physics goes into the register with a
number, is modelled off by default, is labelled in all output, books its
energy in its own ledger column, and always has the standard prediction
computed beside it. An entry leaves *untested* only when a test has been
run, whether it gives a deviation or a bound. Chapter 10 is the long form
of that rule.

## 0.3 Where things are

| Path | What it holds |
|---|---|
| `netlist/` | SPICE parser: elements, `.model`, `.param`, `.subckt`, `.include`, `{expr}` |
| `circuit/` | circuit model, validation, and the `Builder` API |
| `device/` | one file per device family, each stamping into MNA |
| `solver/` | dense and sparse LU, no dependencies |
| `analysis/` | `.op`, `.dc`, `.ac`, `.tran`, measurements, power theory |
| `exchange/` | external energy channels and the port on every element |
| `kron/` | Kron's tensor methods, orthogonal networks, diakoptics |
| `em/` | Maxwell in quaternion form, field solvers, the energy ledger |
| `hyper/` | quaternions and geometric algebra (standard library only) |
| `evo/` | the genetic algorithm: genomes, operators, NSGA-II, MAP-Elites |
| `spacetime/`, `fluid/`, `material/` | gravity and rotation, liquids, cited constants |
| `cmd/` | `kronspice`, `evolve`, `cir2kicad` |
| `examples/` | one folder per question, indexed in the folder's README |
| `testdata/` | small netlists and their ngspice golden outputs |
| `reference/`, `doc/` | sources in hand, milestone reports, notes |

Imports point one way only (`cmd → evo → analysis → solver → device →
circuit → netlist`, with `kron`, `em` and `hyper` beside them), so the
inner solve loop never depends on the field solvers or the hypercomplex
algebra. It stays in `float64` and `complex128`.

## 0.4 Using it from the command line

Install the tool once (or use `go run ./cmd/kronspice` from a clone):

```
go install github.com/fdamador/kronspice/cmd/kronspice@latest
```

A netlist is ordinary SPICE. This one uses a parameter and a subcircuit:

```
RC low-pass with a subcircuit
.param rval=1k cval=159n
.subckt rcsec a b params: r=1k c=1n
R1 a b {r}
C1 b 0 {c}
.ends
V1 in 0 DC 0 AC 1
X1 in out rcsec params: r={rval} c={cval}
.ac dec 1 10 100k
.end
```

```
kronspice rc.cir
```

```
RC low-pass with a subcircuit
Analysis: ac

Sweep  5 points, 10 Hz to 100 kHz

  node    at 10 Hz                  at 100 kHz
  v(in)   0 dB ∠ 0°                 0 dB ∠ 0°
  v(out)  -0.0004334 dB ∠ -0.5724°  -39.99 dB ∠ -89.43°

Average-power ledger: worst relative residual 0 over the sweep
```

The corner is at 1/(2π·1 kΩ·159 nF) ≈ 1 kHz, so two decades above it the
output is down 40 dB and lagging by almost 90°. Even an AC sweep ends with
the ledger.

The flags that matter most:

| Flag | Effect |
|---|---|
| `-json` | one JSON document with every analysis, the ledger and, on failure, the error class; `-` as the file reads standard input |
| `-o out.csv` | the last analysis as CSV |
| `-all-channels` | list every channel of every element, unmodeled ones included |
| `-solver dense\|sparse` | force a backend (default: dense below 30 unknowns) |
| `-smith a -z0 50 -smith-svg chart.svg` | measure port `a` on the extended Smith chart, negative resistance included |

The JSON form is the one to use from a script or an AI assistant. When it
fails it still returns a document, with `ok: false` and one of the classes
`syntax`, `invalid`, `singular`, `no-convergence`, `ledger`, `timeout`.
Each class has a usual cause (a floating node, a voltage-source loop, a
too-sharp source edge), listed in [llms.txt](../llms.txt). The same file is
the one-page summary of the project for language-model tools, and Claude
Code sessions in the repository also load the `kronspice` skill in
`.claude/skills/`.

`cir2kicad` turns any netlist into a wired KiCad 8 schematic and a
results sheet that sets the MNA solution beside Kron's torn one:

```
go run ./cmd/cir2kicad examples/water_vibration/netlists/h2o.cir
```

## 0.5 Evolving a circuit

The `evolve` tool runs the genetic algorithm from a JSON config. The first
example, [rc_lowpass_values](../examples/rc_lowpass_values), takes a fixed
RC low-pass and evolves its two values for a 1 kHz cutoff:

```json
{
  "name": "rc_lowpass_values",
  "netlist": "circuit.cir",
  "genes": [
    {"element": "R1", "min": 100, "max": 1e6, "series": "E24"},
    {"element": "C1", "min": 1e-10, "max": 1e-5, "series": "E12"}
  ],
  "objectives": [
    {"kind": "cutoff", "node": "out", "target_hz": 1000}
  ],
  "ga": {"population": 40, "generations": 40, "seed": 1,
         "timeout_ms": 2000, "target_fitness": 0.006}
}
```

```
go run ./cmd/evolve -config examples/rc_lowpass_values/config.json
```

```
gen    0  best 0.00522744   mean 75004.5      failed   3  diversity 1.29 dec

best fitness 0.0052274378549591344 after generation 0 (40 evaluations)
  R1           160
  C1           1e-06
  objective cutoff out                   error 0.0052274378549591344 (weight 1)
```

Here 160 Ω (E24) and 1 µF (E12) give a cutoff 0.5 % from target, inside
the 0.6 % the config asks for, so the run stops in the first generation.
Three candidates failed and were given a penalty, not a crash. Every run
writes a folder under `runs/<timestamp>-<name>/` with a copy of the
config, `stats.csv` (best, mean and worst per generation), the best
netlist as plain SPICE, and `checkpoint.json`. `-resume <dir>` continues
from that checkpoint bit for bit, `-workers` sets the number of
goroutines, and the same seed gives the same run on any machine.
Chapter 2 covers the genomes (values, topologies, Koza's developmental
programs, Kron's connection tensor) and the multi-objective searches.

## 0.6 Using it as a Go library

Inside a program there is no text to parse. The GA's own interface is the
`Builder`:

```go
c, err := circuit.NewBuilder("divider").
    VoltageSource("V1", "in", "0", 10).
    Resistor("R1", "in", "out", 1e3).
    Resistor("R2", "out", "0", 1e3).
    Build()
if err != nil {
    return err // invalid circuit: no ground, floating node, bad value
}
r, err := analysis.OP(c, analysis.Options{Context: ctx})
if err != nil {
    return err // singular, no convergence or deadline
}
v, _ := r.Voltage("out")   // 5 V
_ = r.Ledger.Inflow        // 0.05 W from V1
```

`analysis.DC`, `analysis.AC` and `analysis.Tran` follow the same pattern.
Three habits keep a program safe when it evaluates generated circuits:

- give every analysis a context with a deadline;
- build one circuit per goroutine and never share it;
- map errors with `errors.Is`, or let `evo.Penalty(err)` turn any of them
  into a penalty fitness and a class name.

Most examples are written this way. They build their circuits in Go
because they need what a netlist cannot say: a field solve feeding element
values, a Kron frame, a standard prediction computed beside a
hypothesis. They run with `go run ./examples/<name>` and are tested with
`go test ./examples/<name>`.

## 0.7 Checking your own work

The same commands the project uses are available to anyone:

```
go build ./...
go test ./...                          # unit, golden, ledger and book tests
go test -race ./...                    # before anything is called finished
go test -bench=. ./solver ./analysis   # benchmarks
```

ngspice is not needed for ordinary testing, because the golden outputs
are committed. To regenerate them or the ngspice twins of the examples,
use the tools container in `internal/golden/docker/` (Go, gcc for `-race`,
ngspice). In VS Code on Windows it runs from *Terminal → Run Task →
"kronspice: …"*. Elsewhere the `docker run` lines in CLAUDE.md §7 do the
same.

## What to keep

- CLAUDE.md is the rulebook and the tests enforce it. A change that
  passes review but not the tests is not done.
- Every claim has a check: ngspice, a twin formulation, the ledger, or a
  cited known value.
- Use `-json` from scripts, the `Builder` from Go, and `evolve` with a
  seed when the question is "which values (or which circuit) do this?".
- A ledger residual, a panic or a hang is a bug to report, never a
  result.

## Sources

- CLAUDE.md (design and rules), doc/STATUS.md (package status),
  doc/M1.md–doc/M9n.md (milestone reports), llms.txt (interface summary),
  CONTRIBUTING.md and LICENSING.md (contribution and licence terms).
- C.-W. Ho, A. E. Ruehli, P. A. Brennan, "The modified nodal approach to
  network analysis," *IEEE Trans. Circuits and Systems* 22, 504–509,
  1975.
