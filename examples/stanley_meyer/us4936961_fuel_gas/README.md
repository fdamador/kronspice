# US 4,936,961 — method for the production of a fuel gas

S. A. Meyer, granted 1990-06-26
([copy](../../../reference/Meyer/US4936961_method_production_fuel_gas.pdf)).
This is the main patent. Its Fig. 1 circuit is a pulse source, a step-up
toroid, two "resonant charging chokes", a blocking diode, and the cell: a
stainless rod inside a stainless tube, in water. Example I gives the
dimensions (0.5 in rod in a 0.625 in tube, 4 in long) and the drive
(26 V, 10 kHz). The patent says the water is split by voltage, at low
current, and that the cell works as a capacitor.

```
go run ./examples/stanley_meyer/us4936961_fuel_gas [-quick] [-evolve]   # ~1 min; -evolve adds Part 8 (~1 h)
go test ./examples/stanley_meyer/us4936961_fuel_gas
```

The circuit is `common.MeyerFig1` with the cells of `common/`. The water is
part of the capacitor's dielectric (C ∥ R). A bare cell has a double layer
with an electrolysis path at each electrode. A painted cell (epoxy, 50 µm)
puts the coat in series with the water. A third cell has the aluminium
anodic oxide of the repo's varactor example. Every run gives gas per joule
beside the ceiling 0.1176 L/kJ (1.481 V per electron). Output:
[run_output.txt](run_output.txt) and `data/*.csv`.

## Results

1. **The cell as a capacitor.** The water's capacitance is about 2 nF for
   Example I's cell. Its time constant ε/σ runs from 126 µs (ultrapure
   water) down to 14 ns (tap water). So at 10 kHz a bare cell in tap water
   is a resistor, not a capacitor. Epoxy paint in series brings the cell
   to 0.86 nF.
2. **Patent drive (26 V, 10 kHz).** Bare cells make 0.004–0.006 L/kJ, which
   is 3–5 % of the ceiling, at 31–47 V per electron. Painted and oxide
   cells make no gas: no Faradaic current passes the coat. The cell then
   holds 78–127 V while the drive pays only the coat's and water's losses.
   The varactor (Gouy–Chapman–Stern double layer, Booth water) changes
   these numbers by less than 1 %.
3. **High voltage, low current.** The sweep is 13–104 V against a 0–100 kΩ
   series limiter. Gas per joule falls as the voltage rises, and the
   limiter lowers it further. The best point is 9.3 % of the ceiling, at
   13 V with no limiter, in tap water. The patent's key condition is the
   worst case for gas per joule.
4. **Frequency, 1–100 kHz.** Gas per joule is flat from 5 to 50 kHz
   (0.0040–0.0044 L/kJ). Below 2 kHz the toroid saturates the drive into
   loss. No frequency raises the yield. The circuit's tanks are at
   20 kHz, 125 kHz and 260 kHz (bare) and give no gas gain.
5. **Hold after the pulses stop.** The diode stops the cell discharging
   back into the drive. The water's own conduction still empties the
   field in ε/σ (14 ns to 126 µs). A coat holds its own charge for 319 s
   (epoxy) or 0.6 s (oxide), but that charge does no electrolysis.
6. **Kron's water molecule** (`examples/water_vibration` network). Its
   lowest mode, the bend at 1595 cm⁻¹, is 4.8×10¹³ Hz. The 10 kHz drive is
   2×10⁻¹⁰ of it, so the molecule follows the field quasi-statically.
   The O–H bond stretches 1.7×10⁻¹² Å per V/m. At the cell's 4.9×10⁴ V/m
   that is 3×10⁻¹⁴ of the 5.1 eV bond energy. Even the double layer's
   3×10⁹ V/m gives only 1.4×10⁻⁴ of it.
7. **Cavitation.** Electrostriction from the cell field is at most
   0.76 Pa, which is 2.5×10⁻⁸ of the −30 MPa cavitation threshold. A
   bubble tuned to the drive (R0 = 0.33 mm for 10 kHz) swings by 2×10⁻⁴ of
   its radius. Inertial cavitation needs Rmax/R0 ≥ 2. No frequency from
   1 kHz to 471 kHz reaches it.
8. **Genetic search** (`-evolve`; NSGA-II, 24 individuals × 12
   generations). The genes are drive voltage, frequency, duty, limiter,
   water conductivity, cell type and varactor on or off. The objectives
   are gas per joule, gas rate and cavitation. The best design reaches
   0.85 of the ceiling at 5.8 V, 18 kHz, 90 % duty, in water of
   0.023 S/m, with the varactor on. It makes 0.42 mL/h. The front leaves
   high voltage: every design above 0.2 of the ceiling runs below 7 V, and
   the 167–190 V designs give 0.3–0.8 % of it. No design passes the
   ceiling, and no bubble reaches Rmax/R0 = 2. (Before the step-controller
   fix of 2026-12-01 the same search, on a different step sequence, ended
   at 0.84 at 5.9 V and 61 kHz: the low-voltage corner of the front is
   flat, and the point the search settles on depends on the run.)

Standard prediction (beside every row): gas follows Faraday's law; at least
1.229 V per electron is needed, and 1.481 V without heat from outside. Every
run is below the ceiling, and every joule is in a named ledger element
(ledger residual ≤ 2.2×10⁻³ in the worst row, 10⁻⁴ typical).

## Engine issue found and fixed

The bare cell with the varactor in distilled water used to stop with
"timestep too small", put down at first to `MaxStep` equal to the pulse's
1 µs rise time. The cause was a sliver step before a knot of the
piecewise-linear charge law, fixed in `analysis.Tran` on 2026-12-01 (see
the [parent README](../README.md#engine-issue-found-and-fixed)). Every
row of Part 2 now completes.
