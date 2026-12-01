# Bifilar coil as a per-turn ladder

A Tesla bifilar coil (US 512,340) in which every turn is its own series
inductor, with a capacitor to ground at every node between turns and a
capacitor between neighbouring turns of the two strands. It is Kron's
Schrödinger network (*Phys. Rev.* 67, 39, 1945, Fig. 3) with the shunt
inductor removed, carried on two strands joined at J.

![schematic](viz/bifilar_ladder_10turn.png)

Not drawn, but in the circuit: a K element between **every** pair of the
2N turn inductors (190 for 10 + 10 turns), strongest for neighbours and
falling with distance, and each turn's wire resistance with skin effect.

## Element values from geometry

Positions are laid a pitch apart along a cone's surface at angle α from the
axis: α = 0° is a tube, 90° a flat spiral, anything between a cone
(`NewGeometry`). Strand A takes the even positions, strand B the odd ones;
the ordinary winding takes them in order.

| Element | Formula | Source |
|---|---|---|
| Turn self-inductance | μ0R(ln(8R/r_w) − 2) | Grover 1946 (high-frequency) |
| Mutual, every pair | coaxial circles, elliptic integrals | Maxwell, *Treatise* art. 701 (`em.MutualCircles`) |
| Neighbouring wires | π·ε0εr·π(R1 + R2)/acosh(p/2r_w), half to each end-node pair | two-wire formula, as `pulsed_bifilar` |
| To ground | tube: grounded can at 2R; cone, spiral: plane 5 cm below | as `pulsed_bifilar` |
| Wire | R_dc·max(1, d/4δ) | Terman 1943 |

Declared: 1 mm copper, 1.4 mm pitch, ε_r 3 enamel, first turn r = 2.5 cm.

## Frequency response

```
go run ./examples/bifilar_ladder -out examples/bifilar_ladder/viz
python3 examples/bifilar_ladder/viz/plot_response.py
```

![response](viz/frequency_response.png)

Two connections: across the coil terminals (base grounded, top driven) and
base driven against ground with the top open (a Tesla secondary). Output in
`run_output.txt`, curves in `viz/*.csv`, SPICE netlists in `viz/*.cir`.

| Shape | L (µH) | f1 bifilar | f1 ordinary |
|---|---|---|---|
| tube | 19.0 | 4.42 MHz | 29.2 MHz |
| cone 45° | 31.0 | 2.95 MHz | 25.1 MHz |
| flat spiral | 36.3 | 2.60 MHz | 20.4 MHz |

(f1 = first |Z| maximum across the terminals.)

Report: [bifilar_ladder_report.pdf](bifilar_ladder_report.pdf) (`viz/make_report.py`), including the mutual inductance from tube to flat spiral (`viz/plot_mutual.py`, `viz/angle_sweep.csv`).

## Checks against published values

- **Inductance:** the ladder's ΣL_ij for the tube is 19.01 µH against
  Nagaoka's current sheet 19.49 µH (−2.5 %, the round-wire correction), and
  |Z| at 10 kHz equals |R + jωΣL| (test).
- **Ordinary winding self-resonance:** Medhurst's measured self-capacitance
  (*Wireless Engineer* 24, 1947; fit in Knight 2016 §5) gives 2.52 pF and
  23.0 MHz for this tube; the ladder gives 29.2 MHz. The ladder has only
  neighbour-to-neighbour and ground capacitance, and Knight (2016 §6, §13)
  shows that the coil's self-capacitance is set mainly by the field between
  distant turns and outside the coil, so the ladder resonates high. Filling
  the full turn-to-turn capacitance matrix is the next step.
- **Bifilar:** no published measurement of this coil is known to us. The
  drop of f1 by 6–8× is the inter-strand capacitance at V/2 (Tesla's
  claim), the same effect `pulsed_bifilar` finds on 400 turns. A bench
  impedance sweep (VNA or signal generator and scope) of a wound coil is the
  check.

## The coil's own ¼, ½ and ¾-wave modes and their fields

```
python3 examples/bifilar_ladder/viz/modes.py          # natural modes, base grounded, top open
python3 examples/bifilar_ladder/viz/animate_field.py  # viz/field_<shape>_bifilar.gif
```

The natural modes solve ω²·L·i = Dᵀ·C⁻¹·D·i on the ladder (D the node–turn
incidence). In the Tesla bifilar the strands are a folded two-wire line, so
in its first three modes each strand holds ¼, ½ and ¾ of its own wavelength:

| Coil | ¼ λ per strand | ½ λ | ¾ λ | wave speed v/c (¼, ½, ¾) |
|---|---|---|---|---|
| Tube | 4.41 MHz | 49.7 MHz | 95.7 MHz | 0.092, 0.521, 0.669 |
| Cone 45° | 2.96 MHz | 36.2 MHz | 70.2 MHz | 0.085, 0.522, 0.675 |
| Flat spiral | 2.59 MHz | 32.5 MHz | 62.8 MHz | 0.083, 0.521, 0.672 |

The animations show each mode's near field over one cycle (1 mA peak turn
current): B lines as contours of r·A_φ of the turn loops, colour the
potential of the node ring charges and the grounded can or plane.
Quasi-static: the coil is far smaller than the wavelength.
