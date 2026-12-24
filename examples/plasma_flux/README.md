# plasma_flux: a spark that squeezes a trapped magnetic field

C. M. Fowler, R. S. Caird and W. B. Garn, *An Introduction to Explosive
Magnetic Flux Compression Generators* (Los Alamos LA-5890-MS, 1975, public)
trap a magnetic field inside a conductor and drive the conductor inward, so the
same flux ends up in less space at a higher field. This example asks whether a
spark in a plasma tube can do the same without explosives (user request,
2026-12-23). It is a separate study: the ship in `examples/pais_cavity` is not
changed. All sizes, gases and the bank are Claude's choices.

![Three stages of the squeeze, the field in time, and peak fields](viz/plasma_flux.png)

```
go run ./examples/plasma_flux           # run_output.txt
go run ./examples/plasma_flux -ship     # the ship built round it: run_output_ship.txt
go test ./examples/plasma_flux
```

## Result

| Tube, 10 cm across, 0.5 T trapped | Bank | Peak field | Flux kept | Field energy |
|---|---|---|---|---|
| 10 cm long, hydrogen, spark's current | 20 kJ, 20 kV | 20 T | 40 % | 1.26 kJ (16 × the seed, 6.3 % of the bank) |
| 10 cm long, hydrogen, spark's heat | 20 kJ | 3.0 T | 7 % | 34 J |
| 10 cm long, argon, spark's current | 20 kJ, 20 kV | 2.2 T | 4 % | 15 J |
| 5 m long, hydrogen, same bank | 20 kJ, 20 kV | 1.1 T | 62 % | |
| 5 m long, hydrogen, scaled | 1 MJ, 1 MV | 20 T | 40 % | 63 kJ |

- **The current does it, not the heat.** The bank's current heats the shell
  while it pushes, so the shell conducts and holds the field. Hot gas behind the
  shell leaves it colder, and the field leaks out. If all of the bank's energy
  became hot gas at once, with no losses, the spark's heat would reach 32 T; that
  is a limit, not a design.
- **Length does not raise the field.** A 5 m tube with the same current gives
  the same field, for 50 times the voltage and energy (exact in the equations,
  tested).
- **It is paid for by the bank.** The squeezed field holds 16 times the seed's
  energy, as in the paper; the capacitor bank takes the place of the explosive
  and supplies all of it. The books close to 1e-10.
- **A full-height plasma cannot share the time with the Tesla coil.** From foot
  to top it is 0.01 to 0.6 Ω beside a coil that works at 19 kΩ. As a shorted
  turn it also moves the resonance by up to 1.7 %, and the resonance is 0.5 % wide.

## A ship built round the squeeze (`-ship`)

A separate design study (user request, 2026-12-23): the ship of
`examples/pais_cavity` with a squeeze tube and its bank on the floor. Its supply
charges the bank, the spark squeezes the field, a coil inside the tube turns the
squeezed field into a charge on a capacitor, and that capacitor fires into the
ship's primary. The ship study itself is unchanged; all new sizes are Claude's.

Report: [flux_squeeze_ship_report.pdf](flux_squeeze_ship_report.pdf), built by
`python3 examples/plasma_flux/viz/make_ship_report.py`.

![The ship with the squeeze tube](viz/flux_ship.png)

| | |
|---|---|
| Tube | 6.5 cm across, 25 cm long, hydrogen at 1 Torr, 0.23 T trapped |
| Bank | 1,080 J at 40 kV, plus 65 J for the starting field |
| Squeeze | 4.6 T in 0.75 µs, 4.2:1, 121 kA |
| Into the pickup's capacitor | 78 J, 6.8 % of the shot (kronspice twin within 0.1 %) |
| Tesla coil, globe dark | 1.36 MV at the top after 30 µs; E×B sloshes up and down |
| Tesla coil, matched load at the top | 71 J flows up once, 2.5 MW at most |
| On 20 kW | 17 shots a second; 1.2 kW mean flow up against about 20 kW in the present ship |

- **The pickup has to be inside.** A tuned winding round the tube gains at most
  0.16 % of the bank in 141 cases, because the squeezed flux stays in the shell.
- **It buys a short pulse, not energy.** The same 78 J put straight into the
  primary's capacitor rings the coil to the same 1.36 MV for 1/15 of the energy.
- **It does not push the ship.** Seed coil in the Earth's field: 1e-8 N. All
  20 kW leaving one way as light: 7e-5 N. Declared weight: 98,000 N.
- **Weak points.** If the plasma breaks up at 3:1 the pickup gets 7 J; argon
  gives nothing. Not modelled: plasma touching the pickup, end losses (the tube
  is taken as long), clearing the tube in the 57 ms between shots, keeping a
  globe lit on pulses, the rectifier and the spark gap's own losses beyond a
  small resistance. The best tubes sit at the search's limits for voltage
  (40 kV) and pressure (1 Torr).

## Model

A thin plasma shell sweeps up the gas ahead of it (snowplow) under
µ0I²/(8π²R²) outside and B²/2µ0 inside. The bank, leads and shell form a circuit
with inductance µ0l/2π·ln(Rw/R). The shell has an energy balance (current heat,
swept-up gas, bremsstrahlung, lines and black-body limit), Saha ionization,
Spitzer resistivity across the field, and a thickness from pressure balance. The
trapped flux leaks as dΦ/dt = −2πR·η(B − B0)/(µ0δ).

In Kron's terms it is a machine: two windings, L1(R) and L2 = µ0πR²/l, on one
moving coordinate. `Twin` gives kronspice that circuit on the computed path; it
returns the same current and field within 0.5 %.

## Checks

- The paper's example (p. 4): kronspice gives ×54.12 in current and ×28.94 in
  load energy; the formulas give 54.13 and 28.95.
- Without resistance B·R² is constant to 1e-9.
- MAIZE gas-puff pinch (Chen et al., *IEEE Trans. Plasma Sci.* 2024, Fig. 9):
  2.6 ± 0.5 T measured from 0.75 T, about half the ideal. The model gives 1.5 T
  and keeps 29 %, so for argon it leaks too fast, by about 1.7 times. Gas mass
  and circuit were not published in what was read and are declared.

## What it does not settle

- **Break-up.** Real pinches ripple and break. The run stops at a declared
  10:1 squeeze; 5:1 gives 6.6 T and 15:1 gives 24 T.
- One dimension only: no end losses, zippering, wall material or turbulence.
- The hot gas behind the shell (shock drive) is taken as a perfect gas without
  heat loss, which favours that drive.
- The seed needs its own coil: the Tesla coil's own field is 0.53 mT.

## Sources

LA-5890-MS (sgp.fas.org/othergov/doe/lanl/docs1/00374018.pdf); NRL Plasma
Formulary (resistivity, bremsstrahlung); NIST (ionization energies); Chen et
al. 2024. Line radiation 1e-31 W·m³ and the electron-atom cross section are
declared.
