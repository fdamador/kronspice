# Expansion analysis: catalysts, varactors, sonoluminescence

The patent folders keep to what each Meyer patent states. This folder holds
the user's further ideas, merged after that evaluation (user, 2026-11-29:
"Use the varactor example as much as possible and the sonoluminescence work
we have done to merge these ideas together after the original analysis").
Each idea is computed beside the standard prediction. Every case is scored
in volts per electron against 1.229 V (the Gibbs floor) and 1.481 V (no
heat from outside; 0.1176 L/kJ).

```
go run ./examples/stanley_meyer/expansion [-quick]   # ~25 s
go test ./examples/stanley_meyer/expansion           # ~20 s
```

Output: [run_output.txt](run_output.txt), CSVs in `data/`, netlists and
KiCad schematics of three drives in `export/`.

## E1. A circuit as a catalyst

*"Catalysts present in nature produce results with less energy …
we need to find electrical engineering circuits equivalent to a catalyst."*

A chemical catalyst raises the exchange current density j0 of the two
electrode reactions. Less overpotential η then drives the same current
(Butler–Volmer). Nothing lowers the 1.229 V floor:

    V/e = 1.229 + η_HER(j) + η_OER(j) + j·A·R_water + drive losses

**E1a. Electrode catalysts (analytic).** η at 10 mA/cm² and the Tafel
slopes are declared from the benchmark ranges of McCrory et al. (JACS 2013,
2015). They are not measured on Meyer's plates. Meyer cell geometry,
DC current:

| electrodes | KOH 30 %, 10 mA/cm² | tap water, 1 mA/cm² |
|---|---|---|
| stainless 304 (Meyer) | 2.18 V (0.68 of the ceiling) | 2.27 V (0.65) |
| nickel | 1.93 V (0.77) | 2.03 V (0.73) |
| NiMo / NiFe | 1.60 V (0.93) | 1.79 V (0.83) |
| Pt / IrO2 | 1.59 V (0.93) | 1.79 V (0.83) |
| ideal (η = 0) | 1.231 V (1.20: heat from outside) | 1.51 V (0.98) |

In tap water the water's own resistance (0.28 V here) caps what any
catalyst can do.

**E1b. Drive circuits in kronspice.** Each drive is tuned by bisection on
its amplitude to the same mean electrolysis current. The cell is the bare
Example I cell with the electrode pair fitted as one Tafel law.

| drive | KOH, stainless | KOH, Pt/IrO2 | tap, stainless | tap, Pt/IrO2 |
|---|---|---|---|---|
| A. DC source | 2.185 V | 1.596 V | 2.273 V | 1.794 V |
| B. square pulses 50 %, 10 kHz | 58.6 V | 30.6 V | 20.2 V | 13.0 V |
| C. square pulses 10 % | 95.6 V | 46.6 V | 160 V | 100 V |
| D. shaped pulses (20 % edges) | 30.9 V | 16.3 V | 15.6 V | 10.1 V |
| E. pulses + Meyer's blocking diode | 3.02 V | 2.44 V | 3.42 V | 2.93 V |
| F. inductor (synchronous buck, 100 kHz) | 2.192 V | 1.602 V | 2.276 V | 1.798 V |

Why:

- **Pulses pass their charge at a higher peak current.** Overpotential is
  convex in current and I²R goes with the rms, so both cost more than at
  DC.
- **A pulse source shorts the cell in its off-time.** The double layer then
  drains back through the water every period. In KOH that is the CV² of a
  0.4 mF double layer at 10 kHz.
- **Meyer's diode** blocks the drain (4–20× better than B) but costs its
  forward drop.
- **The inductor** turns pulses into near-DC current and returns the
  charging energy each cycle. It lands within 0.5 % of DC.

No drive beats DC at the same current (a test). The best circuit catalyst
is the one that makes the current as steady as DC. The chemical catalyst
then sets how close DC comes to 1.229 V.

**E1c. Bubbles.** The coverage model is declared and is not Vogt &
Balzer's correlation: θ = 0.6·j/(j + 3000 A/m²). Bubbles shrink the active
area by (1 − θ), and the void in the gap raises the water's resistance by
Bruggeman's (1 − ε)^−1.5. Pulsing at the same mean current loses to DC in
both limits:

- bubbles following the mean current;
- bubbles leaving completely in every off-time.

At 50 % duty or less, even a bubble-free electrode during the pulse loses.
The pulse's higher current costs more than the cleared bubbles save.
Clearing bubbles with ultrasound at 0.1 W/cm² costs 4.05 W to save
0.034 W (1000 A/m², KOH, catalysed).

## E2. The cell as the repo's varactor

The repo's varactor examples:

- `sparkgap_diodebridge` part E: the aluminium anodic oxide formed at
  V_form as a capacitor with memory, C ∝ 1/V_form.
- `al_cell_pump`: the same film in a resonant pump, where 2f parametric
  pumping needs m = ΔC/C > 2/Q.

Here that film is the inner electrode of Meyer's cell, and Meyer's own
chokes L1 + L2 are the tank.

- **Tuning (kronspice AC).** In KOH the resonance follows
  1/2π√((L1+L2)·C_film) to 3 %, from 3.0 kHz (formed at 20 V) to
  19.6 kHz (700 V), with Q 1.3–9.8. In tap water the same holds above about
  140 V. In distilled water the water's kΩ in series hides the film: the
  tank is overdamped, and its only peak is the water's own ~2 nF with the
  chokes. The tuning is set when the film is formed, not by the drive.
- **Parametric threshold.** No capacitance of the cell reaches m > 2/Q:

| varactor | m | 2/Q |
|---|---|---|
| GCS double layer, 0.6 ± 0.5 V, distilled / tap / KOH | 0.90 / 0.32 / 0.0013 | 10⁴ / 26 / 4.2 |
| Al oxide (κ = 2 %), tap / KOH | 0.02 | 1.85 / 0.47 |
| water (Booth) at Meyer's 10⁶ V/m | 2×10⁻⁷ | 1.85 |
| water (Booth) at 2×10⁹ V/m, where ε halves | 0.34 | 1.85 |

  Where the double layer swings strongly, the water's resistance kills
  the Q, and where the Q is good the swing is small. Above threshold the
  Manley–Rowe relations would put the pump's power into the signal. A
  varactor converts frequency; it never supplies energy (H16).

### E2c. The varactor at its strongest bias, pumped at 2f0

The user asked whether the varactor, biased where it is most nonlinear,
gives anything favorable. `bias.go` sweeps the bias and then pumps the
film at 2f0 through Meyer's chokes in kronspice transients, with a signal
at f0 at eight phases and the full ledger
([data/bias_sweep.csv](data/bias_sweep.csv),
[data/pumping.csv](data/pumping.csv)).

- **Bias sweep.** The oxide's law (al_cell_pump, κ = 2 %) makes C linear
  in V: dC/dV = 2.5×10⁻¹⁰ F/V at every bias from 0 to 140 V, so no bias is
  steeper than another. The largest swing is the whole film, about a bias
  of V_form/2, m = κ/(2 + κ) ≈ 0.01. The bare cell's double layer is the
  strong varactor, (1/C)dC/dV up to 7.3 per volt at 0.2 V in distilled
  water and m up to 0.93 over 0–1.229 V. But its ~0.4 mF sits in series
  with the water, so its tank has Q ≤ 0.28: overdamped, with no resonance
  to pump.
- **Pumped, Meyer's chokes.** Bias 70 V, film swung ±56 V at 2f0
  (8.75 kHz × 2), m = 0.0079.

| case | Q | mQ/2 | gain best / worst | theory 1/(1 ∓ mQ/2) |
|---|---|---|---|---|
| Meyer's chokes, KOH | 4.41 | 0.017 | 1.0175 / 0.9831 | 1.0178 / 0.9828 |
| Meyer's chokes, distilled | 0.003 | 1.5×10⁻⁶ | 1.001 / 1.000 | 1.000 / 1.000 |
| control, low-loss chokes, KOH | 99.7 | 0.39 | 1.636 / 0.718 | 1.651 / 0.717 |
| control, Q 395, KOH | 395 | 1.56 | grows 0.00419 per period | Mathieu 0.00448 |

  (Runs with the smooth charge law, below. The first E2c runs, on a
  2000-point piecewise-linear curve, gave 1.019 / 0.985, 1.674 / 0.737
  and 0.00439.)

  In KOH the pump spends 137 W, nearly all of it as heat, to raise a
  0.42 W signal by 1.8 %. Distilled water needs a 3.7 kV pump to swing the
  film by 7 V, because the water's resistance takes the rest (2 kW of heat).
  Meyer's tank would need m > 2/Q = 0.45, which means κ = 1.66: a 166 %
  change in film capacitance, against the 2 % declared.
- **The favorable case, and its price.** With the same film, chokes whose
  whole series resistance is under 0.041 Ω (Q > 253) cross the threshold.
  The tank then oscillates at f0 on its own (the Q 395 control grows to
  3.2 A). That is a real parametric oscillator, but every joule comes from
  the pump. In every run the varactor gives at f0 what it takes at 2f0
  (Manley–Rowe; for example 8.94 mW against 8.93 mW, sum 5×10⁻⁶ W of
  302 VA). The ledger closes to 10⁻⁴ or better (it was 0.2–0.4 % on the
  piecewise-linear curve).
- **Simulator checks** ([data/pumping_checks.csv](data/pumping_checks.csv)).
  The control tanks match the formulas: gain within 0.9 % at the best
  phase and 0.1 % at the worst, and growth within 7 % of Mathieu's first-
  order rate (the growth is the small difference m/4 − 1/2Q, so 7 % of it
  is 0.3 % of 1/2Q). So the null in Meyer's tank is the physics, not the
  engine. Four limits of the engine turned up, and none of them makes a
  gain. The first two and the fourth are now fixed:
  1. *Fixed: the nonlinear capacitor took only a piecewise-linear charge
     curve.* Every joint the film crossed cost the step control short
     steps: 8,700 steps per period against a cap of 200 with a 2000-point
     curve, and 1,640 with 200 points. The capacitor (and inductor) now
     also takes a **smooth law** (`circuit.Builder.SmoothCapacitor`,
     netlist `Q=pchip(v1 q1 …)`): the monotone cubic Hermite curve through
     the same points (Fritsch–Butland slopes), so the incremental
     capacitance dq/dv is continuous and there is no joint to land on.
     Its energy and co-energy are exact integrals of the cubic. It works on
     any rising law, however nonlinear: the device tests run it on
     q = Q0·sinh(v/V0) over ±10 V0 (a capacitance range of 22,000) and on a
     saturating core λ = tanh(i), where it follows the slope 17–44× closer
     than straight segments on the same 201 points, and a constant current
     into the sinh law takes 55 time points against 178 for straight
     segments, with v = V0·asinh(It/Q0) and ∫v dq to 2×10⁻⁴. On Meyer's
     tank it needs 250 steps per period, and 40, 200 or 2000 points give
     the same answer to four figures.
  2. *Fixed: spurious loss in a lossless element.* On straight segments
     the film absorbed 0.09–0.27 W of its 303 VA (3–9×10⁻⁴) on average.
     With the smooth law it is 0.42 mW (1.4×10⁻⁶), and 0.10 mW at half the
     step: second order in the step, as trapezoidal integration should
     be. (Measured now over exactly the window, less the change of stored
     energy; the first E2c runs' window edge alone added up to ~0.15 W.)
  3. Backward Euler is unusable here. Its numerical damping gives
     1.112 / 1.046, both phases "amplifying". Trapezoidal integration is
     required.
  4. *Fixed: a UIC start failed ("singular matrix") on the cell.* Both
     chokes are open at the UIC point (they carry their initial current),
     so the film and the double layer in series have no DC path to
     ground and their common-mode voltage is undefined there. With a weak
     return instead of none, the 1e9 S capacitor pins left a 1e-5 S pivot
     in a 2e9 S column. `analysis.Tran` now retries such a start with the
     capacitor voltages imposed exactly (supernodes) and, if the point is
     still undetermined, a 1e-9 gauge shunt; nothing after t = 0 depends
     on the gauge (`analysis/uic.go`, `TestUIC*`, 2026-12-01). The runs
     keep the 20-period raised-cosine switch-on, which is how a real pump
     starts.

## E3. Sonoluminescence and cavitation

### E3a. The ultrasonic device (`ultrasonic.go`)

*"Sonoluminescence is created by ultrasonic devices not electric pulses.
Can we add the ultrasonic device for this?"* (user, 2026-11-30)

The rig, as one kronspice netlist across three energy domains joined by
gyrators (the chain of `examples/acoustic_drive`, values declared there):

| Stage | Elements | Value |
|---|---|---|
| Generator | `VGEN`, `RGEN` | sine at the flask's peak, 50 Ω |
| Tuning | `LMATCH` + `RWIRE` | 1/(ω0²·C0), 0.5 Ω |
| Piezo ring | `C0`, gyrator `YPZT`, `CMASS`, `LSPRING`, `RLOSS` | 4 nF, φ 0.6 N/V, 4 g, resonance at the mode, 3 N·s/m |
| Coupling | gyrator `YCOUPLE` | 2 cm² |
| Water flask | `CMODE`, `LMODE`, `RMODE` | 3 cm sphere breathing mode, Q 1500 |
| Bubble | `RBUBBLE`, `CBUBBLE` | argon R0 4.5 µm, its fundamental admittance from `bubble_collapse` |

Results for 1.3 atm at the centre (the single-bubble SL window):

| | |
|---|---|
| flask mode / loaded peak | 25.03 kHz / 25.024 kHz |
| pressure per generator volt | 68.46 kPa/V |
| generator setting | 1.924 V amplitude, 26.54 mW |
| into the bubble | 0.358 mW (1.35 %) |
| flask mode (sound absorbed in water and walls) | 6.96 mW (26.2 %) |
| generator's own 50 Ω | 19.0 mW (71.7 %) |
| tuning-inductor wire, piezo loss | 0.19 mW, 0.5 µW |

Switched on from rest at the peak in a transient run (1000 cycles, 256
steps per cycle), the flask rings up with τ ≈ 5 ms and reaches 1.298 atm,
26.55 mW from the generator and 356.7 µW into the bubble, the AC values to
0.3 %; the ledger closes to 1e-5 of the energy put in. The bubble's own
cycle (collapse to 15,000 K, the flash) is in `bubble_collapse`.

Bench: hydrophone at the centre for the 1.3 atm, photomultiplier for the
flash, a power meter on the generator; the same rig runs in D₂O (23.4 kHz,
`acoustic_drive`). Sonochemistry through this device: about 10⁻¹⁰ mol per
acoustic joule (Koda et al. 2003, declared order) times the 0.28 acoustic
share, 2.8×10⁻¹¹ mol per generator joule.

The Meyer cell's own water as a resonator: with rigid walls, Example I's
annulus rings at 472.9 kHz across the 1/16 in gap and 7.389 kHz along its
4 in length. Those are the frequencies a transducer clamped to the cell
would drive; the gap mode lies in the range used for multibubble
sonochemistry (a few hundred kHz). Modelling that cell as a transducer load
is the next step.

Test setups (`../viz/tube_setup.py`): one tube pair with a Langevin stack
under it ([tube_setup.png](../viz/tube_setup.png)), and seven pairs in one
vessel on three stacks in parallel ([tube_array.png](../viz/tube_array.png)).

### E3b. The same bubble from the cell's own field

Electrostriction (∝ E², at twice the electrical frequency) makes 1.3 atm at
E = 2.25×10⁷ V/m in the water, 36 kV across the 1/16 in gap. Water's pulsed
breakdown over that half period is 4.97×10⁶ V/m (Stygar et al. 2006), so
the gap sparks before the bubble is driven, and below that field the water
conducts (`data/sono.csv` has the conduction power per water grade). A
coated cell keeps the current out, but the coat takes the voltage and the
water sees about 10² V/m. The us4936961 folder (Part 7) finds no inertial
cavitation at any electrical drive frequency (Rmax/R0 ≤ 1.0002; its
genetic search, with cavitation as an objective, 1.006). E3a is the drive
that reaches the SL window.

This example's reduced Rayleigh–Plesset model (polytropic γ = 1.4, no hard
core, no radiation damping) overshoots `bubble_collapse`'s R_max/R0
(18.7 against 7.24). It is used only to confirm that 1.3 atm is inertial.

## E4. The ladder

Every route, as volts per electron and as a fraction of the 1.481 V
ceiling, is listed at the end of [run_output.txt](run_output.txt). Best
case: 1.596 V (0.93) for DC or the buck with precious-metal catalysts in
KOH. The Meyer patent drive gets 0.03–0.05, and the genetic search's best
design 0.85.

Standard prediction: every route is bounded by 1.229 V per electron. A
catalyst, chemical or electrical, can only remove loss. Everything above
the floor is heat in a named element of the ledger.

## E5. Meyer's coils wound bifilar (`bifilar.go`)

Meyer later wound his output coil bifilar with its ends connected (user,
2026-12-01). Fig. 1 runs at Example I (26 V, 10 kHz) with every
combination of:

- **output coil**: plain (the patent); bifilar with the strands in series,
  the end of one joined to the start of the other (Tesla, US 512,340: V/2
  between neighbouring turns, so a self-capacitance of a quarter of the
  strand-to-strand capacitance, 0.43 nF, across the terminals); bifilar
  with both ends joined (two 600-turn strands in parallel: the same
  inductance, half the resistance, 25.9 → 13.0 Ω);
- **chokes**: two separate coils (the patent), or L1 and L2 as one bifilar
  pair on one 1 in former, aiding (loop inductance 204 µH) or bucking
  (2.1 µH), with the strand-to-strand capacitance (2.04 nF) as halves at
  the two ends (`common.FuelCell.Bifilar`, `KBif`, `CBif`, `CSec`).

Declared: strand coupling 0.98, enamel εr 2.0. Bare cell, tap water:

| Output coil | Chokes | Cell peak | Electrolysis | Input | Gas | Of ceiling |
|---|---|---|---|---|---|---|
| plain | separate | 7.66 V | 0.347 A | 10.81 W | 0.00560 L/kJ | 4.8 % |
| plain | bucking | 7.97 V | 0.371 A | 12.54 W | 0.00515 L/kJ | 4.4 % |
| series (Tesla) | separate | 7.81 V | 0.350 A | 10.96 W | 0.00557 L/kJ | 4.7 % |
| ends joined | separate | 9.62 V | 0.466 A | 12.98 W | 0.00625 L/kJ | 5.3 % |
| ends joined | aiding | 9.61 V | 0.463 A | 12.86 W | 0.00627 L/kJ | 5.3 % |
| ends joined | bucking | 10.27 V | 0.519 A | 16.15 W | 0.00560 L/kJ | 4.8 % |

The output coil with its ends joined carries the most current (+34 %
electrolysis, +12 % gas per kilojoule); bucking chokes add current at
lower gas per joule; Tesla's series winding resonates at 43 kHz, above the
drive, and stays within 1 % of plain. The painted cell in distilled water
makes no gas in any winding; aiding chokes raise its peak from 88 V to
128–130 V. All 18 runs are in `run_output.txt` and `data/bifilar.csv`;
the drawings are `../viz/circuit_bifilar.png`.

Engine limits met: with the strand capacitance the UIC start (double
layers pre-charged) fails to converge for the aiding pair, so those runs
start from the operating point (the two starts agree within 0.1 % at 200
cycles on the separate chokes). One run used to stall at the first pulse
with 100 steps per period and ran at 128; since the step-controller fix
(parent README, "Engine issue found and fixed") it runs at 100 like the
rest.
