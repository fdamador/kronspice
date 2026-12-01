# US 5,149,407 — fuel gas and the enhanced release of thermal energy

S. A. Meyer, filed 1989-06-15, granted 1992-09-22
([copy](../../../reference/Meyer/US5149407_fuel_gas_enhanced_thermal_energy.pdf)).
The patent keeps the circuit and Example I of US 4,936,961 and adds three
claims. Each one is computed here beside the standard prediction.

```
go run ./examples/stanley_meyer/us5149407_enhanced_release [-quick]   # seconds
go test ./examples/stanley_meyer/us5149407_enhanced_release
```

Output: [run_output.txt](run_output.txt), `data/step_charging.csv`,
`data/gated.csv`, `data/thermal.csv`.

## 1. Step charging (col. 5–6)

The patent claims "an increasing voltage … step-like charging effect" on the
water capacitor, pulse by pulse. From rest, the epoxy-coated cell in
ultrapure water peaks at 143 V on the first pulse. It then settles to about
78 V in 6 pulses. Standard prediction: the chokes and the cell form a
resonant charging circuit, so the first pulse rings the cell up to about
twice the secondary's step. The diode's recovery charge and junction
capacitance then let the cell settle to the level that each pulse restores.
The stored ½CV² after 30 pulses is 2.6 µJ, out of 2.6 mJ from the
generator. The bare cell does not hold its charge: the water's ε/σ and the
double layers' electrolysis drain it.

## 2. Gated pulse train (Fig. 7)

Bursts of pulses with gaps throttle the gas: from 5.7 mA continuous to
1.2 mA at 1 pulse in 20 (bare cell, distilled water). Gas per joule does
not rise. It stays at 0.0013–0.0043 L/kJ, 1–4 % of the ceiling.

## 3. Enhanced thermal release (col. 3)

The patent says the gas, primed by a laser and ionized in a resonant
cavity, releases "thermal explosive energy". The books of the whole loop
per mole of H2 are: the cell's electrical input, plus the laser's input to
dissociate and ionize a fraction x of the atoms at wall-plug efficiency η;
out comes the flame's heat, which is ΔH plus the dissociation and
ionization energy returned on recombination. COP ≤ 1 for every x and η.
An ideal cell (1.481 V per electron) with a lossless laser gives exactly 1
(a test). The heat out is at most the energy put in.
