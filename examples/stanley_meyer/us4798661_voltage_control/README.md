# US 4,798,661 — gas generator voltage control circuit

S. A. Meyer, filed 1985-03-25, granted 1989-01-17
([copy](../../../reference/Meyer/US4798661_gas_generator_voltage_control_circuit.pdf)).
The patent states that the gas output is controlled by the voltage amplitude,
the pulse rate and the duty cycle, with the current "restricted"; it quotes
Faraday's law ("dependant on current and independant of voltage") and states
that wider plate spacing gives less gas.

```
go run ./examples/stanley_meyer/us4798661_voltage_control [-quick]   # ~1 min
go test ./examples/stanley_meyer/us4798661_voltage_control
```

The circuit is the Fig. 1 circuit of US 4,936,961 (`common.FuelCell`) with a
declared 1 kΩ current restriction in series with a bare stainless cell. One
knob turns at a time about 26 V, 10 kHz, 50 % duty and Example I's 1/16 in
gap, in distilled and tap water. Output: [run_output.txt](run_output.txt),
`data/knobs.csv`.

## Results

- **Every knob acts only through the Faradaic current.** The gas is always
  0.6272 L per A·h of electrolysis current. Amplitude raises the current
  (tap water: 3.4 mA at 6.5 V, 70 mA at 104 V). The volts paid per electron
  rise with it, from 10.4 to 165 V, so the gas per joule falls by 16×.
- **The current restriction is where the energy goes.** In tap water the
  1 kΩ limiter takes 72–94 % of the input and the gas's Gibbs share is
  0.7–12 %. In distilled water the water itself takes 39–72 %.
- **Plate spacing.** A wider gap gives less gas in distilled water (6.5 mA
  at 1/32 in, 1.6 mA at 1/4 in), as the patent says. The water's
  resistance grows with the gap. In tap water the limiter dominates and the
  gap hardly matters.
- **Best point:** 0.0174 L/kJ (15 % of the 0.1176 L/kJ ceiling), at 90 %
  duty in tap water: the lowest voltage across the limiter.

Standard prediction (computed beside every row): gas = Faraday's law; the
cell needs ≥ 1.229 V per electron; the limiter's I²R is heat. The patent's
statements about control are all reproduced. None of them raises gas per
joule above Faraday's ceiling.
