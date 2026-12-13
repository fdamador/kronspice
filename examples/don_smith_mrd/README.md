# Don Smith's Magnetic Resonance Power System on a magnetostrictive rod

Donald L. Smith's "Magnetic Resonance Power System for Water Systems" is
a one-transistor oscillator. Two coils (items 2 and 9) are wound on one
rod (item 8). Smith writes that the rod resonates and acts as the feedback
transformer, that "negative magnetic permeability" pumps energy from the
Earth's ambient field, and that the rod should be a *negative*
magnetostrictive material. Register entry **H54** (CLAUDE.md §1).

Hypothesis: the system delivers more output than it takes in. Standard
prediction: output is below input, and every joule comes from a declared
source, the DC supply. Surplus is never credited to the Earth, to magnets
or to neutrinos.

This example studies the circuit with these rods, compared head to head:

- **Terfenol-D**, positive magnetostriction (+1500 ppm).
- **Samfenol (SmFe₂)**, the negative counterpart (−1560 ppm), as Smith
  asks.
- **Nickel and cobalt ferrite** (both negative), as variant B only.

Every component, the rod and the coils are evolved. The energy ledger is
kept in full, including two Earth inputs: its static magnetic field and
the fair-weather electric link.

Five circuit variants are compared:

- **A**: the circuit as drawn. The emitter has no DC return.
- **B**: A plus one resistor RE, the emitter's DC return.
- **M**: B plus two NdFeB N42 end magnets (Br 1.30 T, thickness evolved
  0.5–20 mm). Each design is also run with the magnets removed.
- **S**: a two-half rod. Coil 2 is on the upper half, coil 9 on the lower
  half, flux free to leave at the middle, with bucking end magnets. Each
  design is also run with the magnets aiding and removed.
- **C**: a blocking oscillator. Coil 9 is the base winding L1 (through R4
  as R1), coil 2 is the collector winding L2, the emitter is grounded, and
  the flyback is rectified by a Schottky diode into item 10 and RL.
  Magnets are optional, and each design is also run without them.

```
.\examples\don_smith_mrdun_docker.ps1                                          # full run in the tools image
go run ./examples/don_smith_mrd -data examples/don_smith_mrd/viz/data -ckpt examples/don_smith_mrd/ckpt   # about 1 h 55 min
go run ./examples/don_smith_mrd -quick                                            # smoke test
go run ./examples/don_smith_mrd -cross examples/don_smith_mrd/viz/data/summary.json  # comparison tables only
python examples/don_smith_mrd/viz/plots.py          # figures from viz/data
python examples/don_smith_mrd/viz/make_report.py examples/don_smith_mrd/don_smith_mrd_report.pdf
go test ./examples/don_smith_mrd
KRONSPICE_EXPORT=1 go test -run Export ./examples/don_smith_mrd     # netlists, KiCad, results sheets → export/
```

The full output is in [run_output.txt](run_output.txt) (run time
1 h 55 min), and the report is
[don_smith_mrd_report.pdf](don_smith_mrd_report.pdf).

![schematic](viz/schematic.png)

## The circuit as drawn, and the emitter's return path

The connections, read from Smith's drawing:

- **Item 1 (positive DC)** goes to the top of coil 2 and to R4.
- **Coil 2's bottom** goes to the collector (item 3) and to the + side of
  output capacitor 10. Capacitor 10's − side is the "negative pulsating
  DC" output; a load RL is added there to ground.
- **The emitter** goes to the top of coil 9.
- **Coil 9's bottom** goes to the − lead of electrolytic C5 (item 5).
- **C5's + lead** is the base.
- **The base** goes to R4 (to VCC) and R6 (item 7, to ground).

**The emitter has no DC return.** Its only path is emitter → coil 9 → C5
→ base, and C5 blocks DC. So the emitter current must average to zero,
the transistor has no quiescent current (gm = 0), and the circuit cannot
start by itself.

R6 does not help, because it runs from the base to ground on the far side
of C5. R4 and R6 only set the base voltage. A resistor across C5 would not
help either: it would only join the emitter to the base through coil 9.

With every component evolved, the circuit as drawn (**variant A**)
settles, for both rods, into a state with no oscillation:

- collector AC ≤ 3.6×10⁻⁵ V rms;
- collector current ≤ 4.9×10⁻¹¹ A rms;
- the GA's best fitness stays at its floor, 31.50 (10 × (oscillation 2 +
  saturation 1) + 0.5 + 1).

`TestVariantA` checks the zero mean emitter current.

**Variant B** adds one resistor, RE, from the junction of coil 9 and C5
to ground. RE is an addition to Smith's circuit and is drawn dashed in the
schematic. It gives the emitter a DC path (emitter → coil 9 → RE →
ground), and the circuit then oscillates steadily. Variants M and S build
on B; variant C is a different circuit (see the variant list above).

## The model (`model.go`)

**Rod material: one energy function.** The rod's flux density B and
stress σ both come from a single function of the internal field Hm and
the strain ε (the same model as
[magnetostrictive_transformer](../magnetostrictive_transformer)):

    Φ(Hm, ε) = ½E(ε − λ)² − μ0(Hm²/2 + Ms·a·ln cosh(Hm/a))
    M = Ms·tanh(Hm/a),   λ = λm·tanh²(Hm/a)
    σ = ∂Φ/∂ε,   B = −∂Φ/∂Hm,   stored energy U = Φ + Hm·B,   dU = Hm·dB + σ·dε

λm is signed: a negative value is a negative-magnetostriction rod.

**Losses in the rod:**

- **Hysteresis** is a play operator on the applied field H:
  Hm = (1−c)·play_Hc(H) + c·H. Its work is ∫(H−Hm)dB, and over a cycle
  this equals the loop area.
- **Eddy currents** add a field κ·dB/dt, with κ = t²/12ρ for laminations
  of thickness t.

**The open rod.** There is no yoke, so the flux returns through air:

- The return path is an equivalent gap g = Nd·ℓ, where Nd is the
  prolate-ellipsoid demagnetizing factor.
- The Earth's field enters as a magnetomotive-force source ℓ·H_E, with
  H_E = 50 µT/μ0 = 39.8 A/m. Its power is A·ℓ·H_E·dB/dt, booked in its
  own ledger column.
- Each run starts from the rest state the Earth's field magnetizes.

**Rod mechanics.** One free–free mode, f = c/2ℓ, with modal mass ρAℓ/π²
and damping set by the material's Q. The ΔE effect is reported as
f_B = f_H/√(1−k²) at the window's mean field.

**Coils.** Each covers 40 % of the rod. Copper resistance comes from the
wire diameter and turns, and leakage from the coil annulus plus 2 % of
the magnetizing inductance.

**Transistor.** A Gummel–Poon subset: the 2N3904, or a declared
TIP41C-class power NPN. The emitter–base breakdown at VEBO is a b–e
diode.

**Electrolytics.** Leakage R = 100 s/C. A reverse voltage over 1.5 V is a
constraint.

**Integration.** Fixed-step BDF2 with a Newton solve over 10 unknowns.
Steps that fail are retried as backward-Euler substeps. The ledger uses
trapezoid quadrature.

**Twin.** With the core linear and the rod clamped, the same netlist
(`twin.go`, written by `Netlist`) runs in kronspice. Over 2 ms from rest,
the collector voltages agree to:

- 0.21 % of the swing for variant A;
- 0.46 % for variant B.

The source energies agree to 2×10⁻⁶ (A) and 2×10⁻⁵ (B).

| Material (declared) | λm | Ms | a | E | Q | Hc (eff.) | ρe | k at 0.66a | Sources |
|---|---|---|---|---|---|---|---|---|---|
| Terfenol-D | +1500 ppm | 800 kA/m | 87 kA/m | 30 GPa | 10 | 1.8 kA/m | 0.6 µΩ·m | 0.77 | Etrema: λ 800–1200 (free) to 1600–2000 ppm (prestressed), μr 3–10, k33 0.7–0.75 |
| Samfenol (SmFe₂) | −1560 ppm | 600 kA/m | 250 kA/m | 50 GPa | 10 | 1.8 kA/m | 0.6 µΩ·m | 0.59 | λs ≈ −1560 ppm polycrystalline (A. E. Clark, *Ferromagnetic Materials* 1, 1980); a is set larger than Terfenol-D's (no Dy to cancel the anisotropy) |
| Nickel | −33 ppm | 485 kA/m | 1.5 kA/m | 200 GPa | 100 | 90 A/m | 0.069 µΩ·m | 0.46 | handbook values |
| Cobalt ferrite (sintered) | −200 ppm | 400 kA/m | 150 kA/m | 150 GPa | 200 | 9 kA/m | 10⁵ Ω·m (insulator) | 0.21 | sintered CoFe₂O₄, −150 to −230 ppm |

The first Samfenol values used Terfenol-D's a. With those, the energy
function gave a coupling k = 1.22, which no stable material can have: its
stiffness at constant B would be negative. The study was rerun with
a = 250 kA/m (k ≈ 0.6). `TestCoupling` now holds every material to k < 1.

## Fitness (`ga.go`)

The GA uses a weighted sum:

    fitness = 10·(Osc + Sat) + Mech + Out + 10·Σ violations

0 for Osc, Sat, Mech means the target is met.

- **Osc (0–2).** Self-oscillation: collector AC of at least 0.1·VCC rms in
  the last third of a 40 ms run, transistor conducting, and both halves of
  that window within 5 %. The circuit has no AC source, so any AC is
  self-oscillation.
- **Sat (0–1).** Driven saturation (user decision, 2026-12-01): peak
  |M| ≥ 0.9 Ms **and** an oscillation swing of M of at least 0.2 Ms. It is
  counted only while the circuit oscillates. A rod held saturated by DC or
  by a static magnet bias earns nothing.
- **Mech.** Strain amplitude ≥ 0.1·|λm|, and at least Q/2 times the
  magnetostrictive strain driving it. The first part stops a vanishing
  drive from scoring on the ratio alone.
- **Out = 10/(10 + P_out).** Rewards load power, so a design that merely
  oscillates is pushed to deliver.
- **Constraints (violations, weight 10).** Vce ≤ VCEO, Ic and transistor
  power within ratings, electrolytic reverse ≤ 1.5 V, winding build ≤ 20 mm,
  P_in ≤ 1000 W (raised from 100 W), ledger residual ≤ 10⁻³.

**Genes (variant B):**

- VCC 3–100 V
- R4, R6, RL (E24); C5, C10 (E12); RE (E24)
- turns N2 and N9
- both wire diameters
- rod length and diameter 5–25 mm
- lamination thickness 0.3–25 mm
- coil 9's sense (aiding or opposing)
- the transistor
- the Earth electric collector's height and area, and its node

Variant M and S add the magnet thickness (0.5–20 mm). Variant C has no RE.

**Search size.** Population 32, 20 generations for every variant B, M, S and
C search. The side rods (nickel, cobalt ferrite) use 21 and 13; variant A
uses 16 and 6. The searches are seeded with the first run's oscillating
designs, scaled ×1, ×2 and ×4 in VCC.

## Earth inputs

Every study is run three ways: Earth off, magnetic only, and magnetic plus
electric.

- **Magnetic.** The static 50 µT field enters as an MMF source ℓ·H_E,
  H_E = 39.8 A/m, as in the model above.
- **Electric.** An elevated collector (height and area evolved) is a Norton
  source: open-circuit voltage E·h, short-circuit current J·A, with the
  fair-weather field E = 130 V/m and air–earth current density
  J = 2 pA/m² (Rycroft et al. 2000). The power it can deliver is at most
  E·h·J·A/4, about 10⁻⁹ W.

## Results

### Twin and variant A

- **Twin** (linear core, rod clamped, 2 ms from rest): collector voltage
  within 0.21 % (A) and 0.46 % (B) of the swing.
- **Variant A never oscillates**, on either rod. Terfenol-D: collector AC
  3.9×10⁻⁶ V rms, P_out 1.4×10⁻¹⁷ W. Samfenol: 3.6×10⁻⁵ V rms, P_out
  1.6×10⁻¹¹ W. Both searches stay at fitness 31.50.

### Evolved designs

| Study | VCC | RE | Rod (L × Ø) | N2 / N9 | Magnets (each) |
|---|---|---|---|---|---|
| Terfenol-D B | 99.96 V | 6.8 Ω | 61.0 × 5.0 mm | 862 / 10 | none |
| Samfenol B | 99.30 V | 2.4 Ω | 53.4 × 5.0 mm | 281 / 31 | none |
| Nickel B | 50.51 V | 200 Ω | 150.0 × 5.7 mm | 1248 / 23 | none |
| Cobalt ferrite B | 100.00 V | 7.5 Ω | 61.0 × 5.0 mm | 1055 / 10 | none |
| Terfenol-D M | 71.64 V | 18 Ω | 48.6 × 5.8 mm | 751 / 10 | Ø5.8 × 19.68 mm, aiding |
| Samfenol M | 24.82 V | 75 Ω | 47.8 × 5.0 mm | 618 / 21 | Ø5.0 × 20.00 mm, aiding |
| Terfenol-D S | 100.00 V | 4.7 Ω | 86.4 × 7.7 mm | 683 / 34 | Ø7.7 × 6.89 mm, bucking |
| Samfenol S | 100.00 V | 3.9 Ω | 80.3 × 7.5 mm | 961 / 17 | Ø7.5 × 6.96 mm, bucking |
| Terfenol-D C | 22.32 V | none | 42.8 × 5.0 mm | 513 / 1368 | Ø5.0 × 1.20 mm, aiding |
| Samfenol C | 4.23 V | none | 40.0 × 10.0 mm | 195 / 97 | Ø10.0 × 13.91 mm, aiding |

Fitness of the best design per study:

| Study | Fitness | Terms |
|---|---|---|
| Terfenol-D B | 4.773 | 10 × (0 + 0.435) + 0.296 + 0.129 |
| Samfenol B | 6.485 | 10 × (0 + 0.503) + 0.757 + 0.582; Vce over VCEO by 0.0118 |
| Nickel B | 7.890 | 10 × (0 + 0.280) + 0.485 + 0.925; Vce over VCEO by 0.368 |
| Cobalt ferrite B | 7.878 | 10 × (0 + 0.774) + 0.016 + 0.124 |
| Terfenol-D M | 5.788 | 10 × (0 + 0.491) + 0.413 + 0.463 |
| Samfenol M | 7.208 | 10 × (0 + 0.577) + 0.484 + 0.956 |
| **Terfenol-D S** | **1.646** | 10 × (0 + 0.083) + 0.601 + 0.215 |
| Samfenol S | 5.901 | 10 × (0 + 0.489) + 0.786 + 0.221 |
| Terfenol-D C | 2.029 | 10 × (0 + 0.132) + 0.399 + 0.311 |
| Samfenol C | 7.565 | 10 × (0 + 0.610) + 0.490 + 0.977 |

All designs oscillate (Osc 0). Two violate a constraint: Samfenol B (Vce
over VCEO, 0.0118) and nickel B (136.8 V across a TIP41C, Vce over VCEO
0.368). All others meet every constraint.

### Driven saturation: not fully met

No design reaches peak |M| ≥ 0.9 Ms together with a swing of at least 0.2 Ms.

- **Closest: Terfenol-D S.** Peak 0.751 Ms, swing 0.209 Ms. Its Sat term is
  0.083, and its fitness 1.646 is the best of the run.
- **Terfenol-D C.** Peak 0.663 Ms, swing 0.311 Ms (Sat 0.132, fitness 2.029).
- **Terfenol-D M** reaches peak 0.902 Ms, but only by the magnets' bias:
  its swing is 0.003 Ms. The criterion refuses this, as it should. Samfenol
  M and C are similar (swing ≤ 0.001 Ms).
- The variant B designs have peak |M| of 0.17–0.49 Ms, with swings of
  0.125 Ms (Terfenol-D), 0.161 (Samfenol), 0.179 (nickel) and 0.003
  (cobalt ferrite).

### Comparison (section 8 of the output)

ΔP_out⊕ is P_out with the Earth inputs on minus P_out with them off. Earth J
is the whole-run Earth-magnetic work. Gain is the mechanical gain. f_rod is
the rod mode at constant H.

| Study | f [Hz] | f_rod [Hz] | \|M\|/Ms | ε [ppm] | Gain | P_in [W] | P_out [W] | η | Earth J | Residual | Earth E [W] | ΔP_out⊕ [W] |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Terfenol-D B | 23825 | 14768 | 0.457 | 150.5 | 2.04 | 313 | 67.7 | 0.217 | 2.2e-05 | 4.5e-04 | 1.23e-10 | +2.57e-01 |
| Samfenol B | 4794 | 22698 | 0.171 | 31.9 | 1.40 | 394 | 7.2 | 0.018 | 1.0e-06 | −4.1e-07 | 1.66e-10 | −1.76e-04 |
| Nickel B | 4278 | 15802 | 0.492 | 3.5 | 1.48 | 10.7 | 0.816 | 0.077 | 3.2e-05 | 9.5e-05 | 9.68e-11 | +3.13e-02 |
| Cobalt ferrite B | 43455 | 43635 | 0.392 | 26.2 | 96.73 | 352 | 70.4 | 0.200 | 1.3e-05 | 1.0e-06 | 1.35e-10 | +2.38e-02 |
| Terfenol-D M | 19510 | 18545 | 0.902 | 26.2 | 5.56 | 37.5 | 11.6 | 0.310 | 4.7e-07 | 5.4e-06 | 2.73e-10 | +2.22e-04 |
| Samfenol M | 25706 | 25386 | 0.759 | 4.9 | 7.54 | 1.48 | 0.455 | 0.308 | −8.9e-10 | 1.9e-05 | 2.37e-11 | +1.70e-04 |
| Terfenol-D S | 1981 | 10427 | 0.751 | 86.5 | 1.10 | 115 | 36.6 | 0.318 | 9.7e-06 | 3.4e-07 | 1.55e-11 | +1.04e-01 |
| Samfenol S | 4328 | 15095 | 0.593 | 33.4 | 1.07 | 393 | 35.2 | 0.090 | 1.2e-05 | 4.2e-07 | 1.03e-10 | +3.66e-02 |
| Terfenol-D C | 6861 | 21018 | 0.663 | 238.3 | 1.01 | 74.7 | 22.1 | 0.296 | 5.5e-06 | −2.0e-06 | −2.56e-12 | −1.82e-03 |
| Samfenol C | 31359 | 30286 | 0.701 | 3.2 | 7.36 | 2.15 | 0.232 | 0.108 | 2.7e-07 | 9.4e-06 | 8.26e-12 | −1.58e-05 |

- **Efficiency** η = P_out/P_in runs from 0.018 (Samfenol B) to 0.318
  (Terfenol-D S). It is never above 1.
- **Rod-mode locking.** Only cobalt ferrite B (f/f_rod 0.996, mechanical
  gain 96.7) and the designs with f/f_rod of 1.01–1.05 (Terfenol-D M
  1.052, Samfenol M 1.013, Samfenol C 1.035) sit on the rod resonance.
  Most others run far off it: Terfenol-D B at 1.61, Terfenol-D C 0.326,
  Samfenol S 0.287, nickel B 0.271, Samfenol B 0.211, Terfenol-D S 0.190.
  Their mechanical gain is 1.0–2.0.
- **Terfenol-D B** has a strain of ±151 ppm and a ΔE effect of k² = 0.346
  (rod 14.8 kHz at constant H, 18.3 kHz at constant B).

![power](viz/power.png)
![waveforms](viz/waveforms.png)
![loops](viz/loops.png)

### Rods swapped (section 9)

Each variant B design with the other material, all else unchanged:

| Design of | Rod | f [Hz] | f_rod [Hz] | Vc rms | \|M\|/Ms | ε [ppm] | P_in [W] | P_out [W] | η | Fitness |
|---|---|---|---|---|---|---|---|---|---|---|
| Terfenol-D | Terfenol-D | 23825 | 14768 | 36.73 V | 0.457 | 151 | 313 | 67.7 | 0.217 | 4.773 |
| Terfenol-D | Samfenol | 0 | 19889 | 20.15 V | 0.208 | 0.15 | 410 | 20.4 | 0.050 | 10.070 |
| Samfenol | Terfenol-D | 8982 | 16854 | 51.90 V | 0.387 | 302 | 451 | 35.9 | 0.080 | 62.900 |
| Samfenol | Samfenol | 4794 | 22698 | 23.25 V | 0.171 | 31.9 | 394 | 7.2 | 0.018 | 6.485 |

The Terfenol-D design with a Samfenol rod shows no periodic oscillation
(f = 0 in the table) and a strain of 0.15 ppm. The Samfenol design with a
Terfenol-D rod oscillates at 8,982 Hz with 302 ppm strain, and its fitness
is 62.9. In neither case does the swapped rod give more than 0.08 of
efficiency or 36 W of output.

The sign of λ makes no difference to the circuit. The coils see B, not
λ, and a negative-λ rod only contracts where a positive one stretches.
Smith's "negative rod" is a material choice. It is not a source of energy.

### The end magnets (variants M, S and C)

Each M, S and C design is also run with the magnets removed, and S with
the magnets turned to aiding. The DC input changes with the magnets in
every case, so output is compared with input.

| Study | As evolved: P_in → P_out | Magnets removed: P_in → P_out | Magnets aiding: P_in → P_out |
|---|---|---|---|
| Terfenol-D M | 37.2 → 11.6 W | 25.5 → 8.14 W | not run |
| Samfenol M | 1.45 → 0.455 W | 1.02 → 0.218 W | not run |
| Terfenol-D S (bucking) | 110 → 36.5 W | 375 → 1.6×10⁻¹⁰ W | 201 → 74.5 W |
| Samfenol S (bucking) | 394 → 35.2 W | 519 → 4.5×10⁻¹¹ W | 473 → 16.4 W |
| Terfenol-D C | 74.2 → 22.1 W | 78.6 → 23.6 W | not run |
| Samfenol C | 2.21 → 0.232 W | 2.13 → 0.324 W | not run |

- **M designs lose output without magnets**, and draw less DC input.
- **S designs stop oscillating** without the magnets (P_out about 10⁻¹⁰ W).
- **C designs work without magnets.** Terfenol-D C gives 22.1 W with them
  and 23.6 W without; Samfenol C 0.232 W and 0.324 W.
- **Aiding magnets on S:** Terfenol-D 36.5 → 74.5 W out, at 201 W in
  (against 110 W). Samfenol 35.2 → 16.4 W out. In every case the DC input
  changes with it.

**The magnets' work is energy exchanged with storage, not a source.** The
window ledger's "end magnets (static MMF)" term can be compared with the
change in stored energy over the same window:

| Study | Magnets' work in window | Stored energy change |
|---|---|---|
| Terfenol-D S | +4.91 W | −4.67 W |
| Samfenol M | +0.02505 W | −0.02504 W |
| Terfenol-D M | +0.302 W | −0.279 W |
| Samfenol C | −0.0576 W | +0.0578 W |
| Terfenol-D C | +0.519 W | −1.768 W |
| Samfenol S | −0.396 W | +0.702 W |

The first four agree to within about 10 %, with opposite sign: the
magnets' work is the circuit still settling. The last two do not match one
for one. Other stores (the capacitors and coil fields) also change over the
window, and the book-keeping of those two designs has not been separated
further here. Over whole cycles the magnets supply no net power. The
bench test below measures that.

![magnets](viz/magnets.png)

### The energy ledger

![ledger](viz/ledger.png)

The ledger is kept per element, over the whole run and over the steady
window. Window shares of the DC input for Terfenol-D, variant B (312.6 W):

| Destination | Share |
|---|---|
| RE (the added return) | 30.9 % |
| Coil 2 copper | 30.1 % |
| Load | 21.6 % |
| Transistor | 8.5 % |
| R4 | 6.1 % |
| Eddy currents | 1.4 % |
| Rod mechanical (Q) | 1.2 % |
| Coil 9 copper | 0.18 % |
| Hysteresis | 0.04 % |
| Earth's field (magnetic) | 4×10⁻⁷ |
| Residual | 4.5×10⁻⁴ |

The largest losses are RE, coil 2 copper and the transistor. For Samfenol
B they are the transistor (177 W), coil 2 (105 W) and RE (77 W).

**Every run closes on its DC input.** Residuals are all ≤ 4.5×10⁻⁴ of the
inflow (Terfenol-D B has the largest, about 0.14 W).

### The Earth inputs

- **Inflow.** The magnetic inflow is at most about 10⁻³ W (window means
  from −6.6×10⁻⁴ to +7.7×10⁻⁴ W). The electric inflow is at most about
  3×10⁻¹⁰ W.
- **P_out with Earth on.** ΔP_out⊕ runs from −1.8 mW (Terfenol-D C) to
  +0.26 W (Terfenol-D B). These are changes of the operating point of a
  nonlinear oscillator. Measured from the DC side, the supply draw changes
  by comparable amounts, and the ledgers close. The ratio ΔP_out/Earth
  inflow (2000 for Terfenol-D B, 135 for Terfenol-D S, 141 for Samfenol M,
  −483 for Samfenol S) shows that the Earth's inflow cannot pay for the
  change.
- **Terfenol-D B.** Its change (+0.26 W) is comparable to its ledger
  residual (0.14 W) and smaller than its change at half step (+1.0 W,
  +1.49 %).
- **The Earth's field supplies nothing over a cycle.** The magnetic work is
  A·ℓ·H_E·ΔB, a function of state (checked in `TestLedger`), so it is zero
  over a cycle. Nothing is credited to the Earth.

**The core absorbs energy; it does not give any.** Smith's "negative
permeability" pumping would need ∮H dB < 0, a core that returns energy
every cycle. Every oscillating run gives ∮H dB > 0 (139 J/m³ for
Terfenol-D B, 624 J/m³ for Samfenol B), the loop area of the hysteresis and
eddy losses. No energy appears beyond the DC input.

### Convergence at half step

At dt/2 most designs change by 0.3 % or less in P_out. Two do not:

- **Terfenol-D B:** f 23,825 → 25,816 Hz, P_out +1.49 %.
- **Nickel B:** f 4,278 → 3,408 Hz, P_out −10.3 %. This design is **not
  converged**.

Read the numbers of these two designs with that in mind.

![ga](viz/ga.png)

## Standard prediction and bench test

**Standard prediction.** A DC-powered, transformer-coupled oscillator.
Output is below the DC input in every run (η from 0.018 to 0.318). Every
joule is traced to the DC supply. The magnets and the Earth contribute only
storage exchange or shifts of the operating point. No surplus is credited
to the Earth, the magnets or neutrinos.

**Bench test.**

- Build variant B or C on a Terfenol-D rod.
- Measure the DC input power (V·I averaged over whole cycles) and the load
  power with a power analyser, after the circuit has settled.
- Repeat with the magnets removed (variants C and M), and for variant B
  with the rod in a mu-metal shield and turned end for end.
- The model predicts output below input in every case. The magnets change
  the operating point, and with it the DC input, as the table above shows.

## Files

- **`model.go`**: materials, transistor, rod and coils, magnets, simulator,
  ledger.
- **`twin.go`**: the linear netlist and the kronspice twin.
- **`ga.go`**: genes, fitness, evolution.
- **`seeds.go`**: seed designs from the first run (×1, ×2, ×4 in VCC).
- **`main.go`**: the study (sections 1–9).
- **`main_test.go`**: tests of the energy function (coupling k < 1), ledger
  closure and the Earth-field identity, the twin, variant A against B, and
  export.
- **`run_docker.ps1`**: runs the full study in Docker, resumable from
  `ckpt/`.
- **`run_output.txt`**: the full output of the run.
- **`viz/plots.py`**, **`viz/schematic.py`**: figures.
- **`viz/make_report.py`**: the PDF report.
- **`viz/data/`**: per-study CSVs and `summary.json`.
- **`export/`**: netlists, KiCad schematics and results sheets of the
  linear twins.
- **`ckpt/`**: search checkpoints.
