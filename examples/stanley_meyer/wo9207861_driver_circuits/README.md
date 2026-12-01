# WO 92/07861 — control and driver circuits for a hydrogen gas fuel producing cell

S. A. Meyer, filed 1990-11-02, published 1992-05-14
([copy](../../../reference/Meyer/WO1992007861A1_control_driver_circuits_fuel_cell.pdf);
a scanned image. Text read by OCR, so quote it only against the page
images).

```
go run ./examples/stanley_meyer/wo9207861_driver_circuits [-quick]   # ~10 min
go test ./examples/stanley_meyer/wo9207861_driver_circuits
```

The application adds the following to the US 4,936,961 cell:

- the **voltage intensifier circuit (VIC)**: primary TX1, secondary TX2, a
  blocking diode, and the resonant charging chokes TX4 and TX5;
- a 12 V primary with a 30:1 ratio, giving about 360 V;
- an example cell: a 0.5 in rod in a 0.75 in ID tube, 3.0 in long;
- a **resonant scanning circuit with a phase-locked loop** that holds the
  cell at resonance, where "current draw is minimized" as the voltage
  "tends to infinity";
- **gas feedback** that gates the pulse train.

Here the VIC is the Fig. 1 circuit (`common.FuelCell`) with the 30:1
toroid. The secondary inductance is 900× the primary's, and the secondary
resistance is 10× (declared). Output: [run_output.txt](run_output.txt),
`data/scan.csv`, `data/gating.csv`.

## Results

- **Natural tanks.** The coupling capacitor with the primary rings at
  848 Hz. The secondary with the coated cell rings at 2.6 kHz. The leakage
  inductance plus the chokes with the cell rings at 18.6 kHz.
- **Scan, coated cell (distilled water).** The cell holds 260–430 V across
  1 kHz – 1 MHz: the 30:1 step-up with resonant charging, bounded by Q and
  by the diode. The highest peak (613 V at 1 kHz) is the drive-side
  coupling-capacitor tank, not the cell. Generator current is least at
  10 kHz (42 mA rms), where the cell sits at an ordinary 273 V. At the
  voltage peaks it is 0.3–0.66 A. So the "current minimized at the voltage
  maximum" claim does not hold for this circuit. A series resonance draws
  most current where it rings most, because the drive replaces that
  resonance's losses each cycle.
- **PLL.** A hill climb on the cell voltage, started at 2 kHz, locks to
  the nearest local peak. For the coated cell that is 813 Hz, which is the
  drive's own coupling tank, not the cell. For the bare cell it is 5.3 kHz,
  where the generator current is at its highest (2.4 A rms). The voltage
  is finite at every lock.
- **Bare cell, tap water.** Gas per joule is best at 133 kHz, at
  0.025 L/kJ (21 % of the ceiling). At high frequency the windings pass
  less of the pulse, the cell current falls, and so do the volts per
  electron (7.0 V).
- **Gating.** The gas rate falls as the gate closes, but not in
  proportion. Behind the diode, the double layers (about 0.3 mF) keep
  electrolysing through the off-time from their own charge. Gas per joule
  rises as the gate closes (0.0021 → 0.0069 L/kJ), because the drive's
  losses are paid only while pulses run. It is still at most 6 % of
  Faraday's ceiling.

Standard prediction: a transformer-driven LC peaks at finite voltage set
by its Q; gas follows the Faradaic current; every joule comes from the
generator.
