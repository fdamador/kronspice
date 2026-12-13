# Stanley A. Meyer's water fuel cell, evaluated in kronspice

Stanley A. Meyer (Grove City, Ohio) patented a "water fuel cell": a pair of
concentric stainless tubes in water, driven by unipolar pulses through a
step-up toroid, chokes and a diode, which he said split water with "high
voltage and low current" at a fraction of the energy electrolysis needs.
This folder evaluates his patents one family at a time with kronspice, each
beside the standard prediction (Faraday's law of electrolysis), and then, in
a separate expansion analysis, merges the user's further ideas. Register
entry H53 (CLAUDE.md §1).

```
go run ./examples/stanley_meyer/us4936961_fuel_gas [-quick] [-evolve]
go run ./examples/stanley_meyer/us4798661_voltage_control [-quick]
go run ./examples/stanley_meyer/us5149407_enhanced_release [-quick]
go run ./examples/stanley_meyer/wo9207861_driver_circuits [-quick]
go run ./examples/stanley_meyer/expansion [-quick]
go test ./examples/stanley_meyer/...
python3 examples/stanley_meyer/viz/make_report.py examples/stanley_meyer/stanley_meyer_report.pdf
```

Report: [stanley_meyer_report.pdf](stanley_meyer_report.pdf). Patent
copies: [reference/Meyer](../../reference/Meyer) (the four of Phase 1 in
the repository; the full list of 26 documents in its README).

## The patents and the schedule

All 26 documents with Meyer as inventor (Google Patents; US 4,394,230 is
Puharich's, not Meyer's) group into families. Phase 1 is done here; the
rest are scheduled.

| Phase | Family | Documents | Folder | Status |
|---|---|---|---|---|
| 0 | shared base | — | `common/` | done: water capacitor, Faraday, varactors, cavitation, the Fig. 1 circuit |
| 1 | fuel-gas cell and its drive | US 4,936,961; US 4,798,661; US 5,149,407; WO 92/07861 | `us4936961_fuel_gas`, `us4798661_voltage_control`, `us5149407_enhanced_release`, `wo9207861_driver_circuits` | done |
| 1x | expansion analysis (user ideas) | — | `expansion` | done: circuit catalysts, varactor, sonoluminescence, cavitation |
| 2 | gas generators and resonant cavity | US 4,613,304 / EP 0106917; EP 0103656; EP 0111573 | — | scheduled |
| 3 | burners and thermal release | US 4,421,474; US 4,465,455; US 4,826,581; EP 0101761 | — | scheduled |
| 4 | engine injection and management | US 4,389,981 / EP 0086439; US 5,293,857; WO 92/22679; EP 0111574; EP 0122472 | — | scheduled |
| 5 | pulse and particle generators | US 4,613,779; EP 0098897 | — | scheduled |
| 6 | solar and optics | US 3,970,070; US 4,265,224; US 4,275,950 | — | scheduled (not water) |

## The model (`common/`)

Following the user's direction, the cell is a capacitor whose dielectric
includes the water, in two forms:

- **bare electrodes:** water (C ∥ R) in series with the two double layers,
  each a capacitance in parallel with the electrolysis path (reversible
  voltage 1.229 V, booked on the chemical channel, plus Tafel kinetics);
- **insulating paint:** the coat (C ∥ R) in series with the water; no
  electrolysis unless the paint has pinholes. The aluminium anodic oxide of
  the repo's water-cell varactor is a third case ("same cell, different
  plates").

Varactors (the user's choice of first nonlinear part): the double layer as
a Gouy–Chapman–Stern capacitance, and the water's permittivity with Booth
dielectric saturation. Gas is counted by Faraday's law from the
electrolysis current alone, and every run reports gas per kilojoule against
the ceiling 0.1176 L/kJ (1.481 V per electron, no heat from outside; the
absolute 0.1418 L/kJ at 1.229 V needs heat from the surroundings).

## Results in one table

| Question | Result |
|---|---|
| Patent drive (26 V, 10 kHz, Example I) | 0.004–0.006 L/kJ, 3–5 % of the ceiling (bare cells); painted cells make no gas |
| High voltage, low current (V × Rlim sweep) | gas per joule falls as the voltage rises; best 9 % of the ceiling, at 13 V and no limiter |
| Frequency, 1–100 kHz | flat 5–50 kHz; no frequency raises gas per joule |
| Kron's water-molecule resonance (1595 cm⁻¹) | the cell's field stretches the bond by 1.7×10⁻¹² Å per V/m: 3×10⁻¹⁴ of the bond energy |
| Cavitation | electrostriction ≤ 0.76 Pa, 2.5×10⁻⁸ of the −30 MPa threshold; no bubble reaches R_max = 2R0 |
| NSGA-II over drive, varactor, water, coat, frequency | best 0.85 of the ceiling, at 5.8 V; evolution leaves high voltage |
| Voltage control (US 4,798,661) | every knob acts only through the Faradaic current; the limiter takes 72–94 % of the input in tap water |
| Step charging, gating, thermal release (US 5,149,407) | first pulse ≈ 2× the step then settles; gating throttles; the thermal loop's COP ≤ 1, = 1 for an ideal cell |
| VIC, resonance scan, PLL (WO 92/07861) | voltage bounded by Q and the diode; the generator current is not least at the voltage peak |
| Expansion: circuit catalysts | best circuit (inductor, near-DC current) within 0.5 % of DC; no drive beats DC; chemical catalysts take DC to 0.93 of the ceiling |

Standard prediction: gas follows Faraday's law, ≥ 1.229 V per electron,
whatever the waveform. Every run is below the ceiling and every joule is in
a named element of the ledger.

## Engine issue found and fixed

Runs could stall with "timestep too small" that 0.97 or 1.03 of the step
got through. They were first put down to `MaxStep` equal to the pulse's
rise time, but the stall was at a knot of the water cell's
piecewise-linear charge law, not at a pulse corner. The law cuts a step to
land on its knot and registers the landing time as a breakpoint. When
another element's error estimate proposed a slightly shorter step, the step
ended about 5×10⁻¹³ s short of the knot. The sliver step onto the knot then
made C/h dominate, and Newton cycled across the kink until the step fell
below `MinStep`. `analysis.Tran` now splits a remaining distance shorter
than a tenth of a step into two equal steps (2026-12-01; regression test
`TestTranNoSliverBeforeBreakpoint`). Every stall of the full-size
US 4,936,961 runs that came from this is gone. The previously failing
bare-cell distilled-water run with the varactor now completes, and the
ledger mismatch of the Al-oxide tap-water varactor run fell from 1.4×10⁻² to
4.6×10⁻⁴. Steps change wherever such slivers occurred, so tabulated values
moved by about 0.1 % (`run_output.txt` and `data/` regenerated). The
genetic search ends on another point of its flat low-voltage corner, 0.85
of the ceiling at 5.8 V (0.84 at 5.9 V before).

What remains is ordinary stiffness, not a step-controller fault. The
diode's hard turn-off with current in the toroid and chokes can need more
than SPICE's 10 Newton iterations per step. The trapezoidal rule can also
ring on L1 and L2 there until the step collapses, and whether a run gets
through then depends on its step sequence. Gear integration, which SPICE
uses for such circuits, is not in kronspice yet. `common.Run.Measure`
retries with 50 iterations per step at the same step, then with 0.97 and
1.03 of the step, then with backward Euler, and marks the result
(`Retried`, `BackwardEuler`).
