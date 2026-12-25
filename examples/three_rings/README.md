# One ring, three examples

[ring_towers](../ring_towers), [double_hull](../double_hull) and
[pais_cavity](../pais_cavity) are the same circuit at three scales: a wave
running round a closed ring, kept going by launchers spaced evenly along it.
This example solves the three with one program and drives them the same way, so
what is learned on one ring can be read on the others.

![The three rings, animated](viz/three_rings.gif)

(Still: `viz/three_rings.png`.)

```
go run ./examples/three_rings
go test ./examples/three_rings
python examples/three_rings/viz/three_rings.py
python examples/three_rings/viz/make_report.py
```

## What each one is, and adds

| | [ring_towers](../ring_towers) | [double_hull](../double_hull) | [pais_cavity](../pais_cavity) |
|---|---|---|---|
| The ring | Earth and ionosphere, scaled to MHz | gap between a craft's inner and outer hull | cavity between the two walls of the Pais ship's edge |
| Launchers | towers | radiators in the gap | microwave resonators |
| Waves round the ring | 4 | 4 | 16 |
| Frequency | 1.314 MHz (scaled) | 37.7 MHz | 381 MHz |
| Drive | 0.031 W | 1 kW | 1 MW |
| Loss per lap | 0.20 Np | 0.0013 Np | 0.0034 Np |
| What it adds | the timing: standing, travelling or cancelling waves; pairs that add; a separate DC level per sector | real size and copper walls; the electron avalanche (multipactor) in vacuum, and the steady bias that stops it | the resonators round the edge; the patent's figures against physical limits |

## What carries over

**The timing.** With n waves round the ring and M launchers, each launcher lags
the one before by n·360°/M, so it fires as the wave arrives.

| Launchers | 4 waves (towers, double hull) | 16 waves (Pais cavity) | Wave |
|---|---|---|---|
| 4, 90° apart | in phase | in phase | standing |
| 6, 60° apart | 240° each | 240° each | travelling |
| 8, 45° apart | 180° each (alternate) | in phase | standing |

A lag of 0° or 180° sends the wave both ways and it stands; any other lag
sends it one way. The eight ring towers and the eight Pais resonators differ
only in this lag.

**The voltage.** Fed with P watts at quality Q, the travelling wave is
√(Z0·P·Q/(π·n)) and the standing peak √2 of it:

| Peak voltage | Ring towers | Double hull | Pais cavity |
|---|---|---|---|
| standing (4 or 8), solved | 3.15 V | 2,379 V | 148.9 kV |
| formula | 3.145 V | 2,375 V | 148.8 kV |
| travelling (6), solved | 2.17 to 2.28 V | 1,682 V | 105.2 to 105.3 kV |
| formula | 2.224 V | 1,680 V | 105.2 kV |

These are the values the three examples print themselves (double hull 2,379 V
and Pais 148.9 kV exactly; ring towers 3.01 to 3.33 V at its quarter points,
because its towers are one-way pairs a quarter wave apart). More launchers
share the power; they do not raise the voltage for the same total power.

**The steady charge on the hull.** The DC bias of `ring_towers` and
`double_hull` is the same connection as the patent's charged outer wall. Here
it has a use. `double_hull`'s vacuum check, carried to the Pais cavity for the
first time:

| Vacuum gap, as-received copper | Worst growth without bias | Bias that stops it |
|---|---|---|
| Double hull | 2.0 per impact, near 770 V | 500 V |
| Pais cavity | 1.9 per impact, near 6.1 kV | 5 kV |

So in vacuum the Pais cavity would meet an electron avalanche on its way to
149 kV, and about 5 kV between its walls would prevent it (3 kV does not). That
is 8.9×10⁻⁷ C/m² on the wall, about a million times less than the patent's
1 C/m². The patent fills the cavity with xenon; a gas-filled gap breaks down in
another way, which this check does not cover.

## What does not

- **The rings are not joined.** Each is solved alone. Nothing here couples a
  ship's hull to the Earth's ring, and their frequencies are far apart: four
  waves round the real Earth is about 30 Hz (c·4/circumference), against 37.7
  and 381 MHz in the ships.
- **`ring_towers` is a scaled model.** Its volts and watts are not those of
  real towers, and its loss was chosen, not calculated from walls.
- **Separate levels per sector** need a ring cut by capacitors, as in
  `ring_towers`. A continuous metal hull has one DC level.
- **Feeding one sector does not steer the ship.** The hulls lose so little per
  lap that the energy spreads evenly round the ring (`pais_cavity`, cases B–D).
- **No push.** A wave in a closed ring, standing or travelling, puts no net
  force on the ship. The Pais mass-reduction claim stays register entry H18,
  untested.

## Model

One ladder of N sections, series L and R, shunt C, closed on itself, solved by
kronspice's AC analysis at the mode's resonance with M equal current sources
scaled to the stated power. Values are the examples' own. The Pais ring has
768 sections (640 in its example) so that six launchers fit. Input power equals
wall loss to 1e-9. The bias figures are the smallest on a grid of trial
voltages (Hatch & Williams resonance with Baglin et al. copper yield,
`em/multipactor.go`; space charge left out).

## Files

| File | What it holds |
|---|---|
| `main.go` | the three rings, the timing rule, the solve and the bias check |
| `main_test.go` | agreement with the three examples, one rule and one formula for all, the Pais bias |
| `viz/three_rings.py`, `.gif`, `.png` | the pictures |
| `run_output.txt` | the run above |
| `three_rings_report.pdf` | the report, with stills of the animation (`viz/make_report.py`) |

Circuit comparison with the patent's text:
`doc/pais-us10144532-comparison.md`.
