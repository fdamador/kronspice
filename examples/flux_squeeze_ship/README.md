# flux_squeeze_ship: a ship whose Tesla coil is fired by a flux squeeze

A separate ship design (user request, 2026-12-23). It takes the ship of
`examples/pais_cavity` and adds a squeeze tube: a spark squeezes a magnetic field
trapped in a gas tube, a coil inside the tube turns the squeezed field into
charge on a capacitor, and that capacitor fires the Tesla coil's primary. The
ship in `examples/pais_cavity` is not changed. All of it is calculation; nothing
was built or measured.

| Version | Status | Where |
|---|---|---|
| Short hydrogen tube on the floor, one capacitor bank | the design | `run_output.txt`, `viz/flux_ship.png`, `viz/flux_ship_shot.png` |
| 5 m helium tube inside the Tesla coil, 20 Marx generators in oil | studied variant; whether it becomes the design is open | `run_output_column.txt`, `viz/flux_ship_column.png` |

Report: [flux_squeeze_ship_report.pdf](flux_squeeze_ship_report.pdf), both versions.

```
go run ./examples/flux_squeeze_ship            # the design: run_output.txt (about 1 minute)
go run ./examples/flux_squeeze_ship -column    # the variant: run_output_column.txt
go test ./examples/flux_squeeze_ship/...
go run ./examples/flux_squeeze_ship -csv DIR && python3 examples/flux_squeeze_ship/viz/flux_ship.py DIR
python3 examples/flux_squeeze_ship/viz/make_ship_report.py
```

## The design: a short tube on the floor

All new sizes are Claude's.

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

## Studied variant: the tube inside the Tesla coil, 20 Marx generators in oil

User questions, 2026-12-24: the squeeze tube on the Tesla coil's axis from the
ship's top to its floor, filled with helium; a Marx generator for the pulse; and
20 upright Marx generators in sealed oil round the core. The tube's place, the
gas and the number of generators are the user's, all other values Claude's.

![The variant](viz/flux_ship_column.png)

| 5 m tube, 22 kJ bank energy | Into the pickup's capacitor | Share of the shot |
|---|---|---|
| best at 40 kV, one bank (helium / hydrogen) | 106 / 416 J | 0.9 / 1.3 % |
| one Marx, 20 stages of 40 kV, helium | 1,566 J | 6.8 % |
| 20 of them together, helium / hydrogen | 2,059 / 2,043 J | 9.0 / 8.9 % |
| the same, plasma breaks up at 3:1 | 133 J | 0.6 % |

- **Helium** at half hydrogen's pressure (same mass) squeezes the same. At equal
  pressure it is heavier and gives 45 J against 78 J in the short tube.
- **A Marx hurts the short tube** (2 stages: 18 J against 78 J, for the stages'
  leads add up) and the tall tube needs one.
- **The coil keeps ringing with the tube inside it**, if the tube is held at the
  foot's voltage and insulated from the coil's top: 178 pF more capacitance,
  75.7 to 53 kHz, 0.94 MV instead of 1.36 MV from the same 78 J. Joined to the
  top as well, the plasma shorts it.
- **On 20 kW**: 0.87 shots a second; 1.8 kJ a shot goes up through a lit globe
  at 0.79 MV, 1.6 kW on average. No push on the ship.
- **Cans** 20 cm across and 2 m tall fit round the core; 1.1 t of oil at most. At
  the top end 22 MV/m, against about 31 MV/m for oil in so short a pulse
  (J. C. Martin's formula) and about 3 for plain air.
- **Not modelled:** the cans' own effect on the coil. Metal cans at 0.6 m round
  its lower 2 m would add 2πε0/ln(0.6/0.25) = 64 pF/m near the foot, by hand
  estimate about 4 % off the frequency, and they would stand in the E×B flow
  there. Also the switching spread of 20 generators, the insulation of the tube
  against the coil (11 MV/m at 0.94 MV), and the pickup's leads.

Helium's lines are taken from the NRL formula for their excitation; whether they
escape or stay trapped changes the result by less than 1 % at equal mass.

## Files

- `squeeze/`: the plasma model and its circuit twins, shared with
  [examples/plasma_flux](../plasma_flux), which has the study it came from, the
  model's description, checks and sources.
- `ship.go`, `design.go`: the design and the search that found it. `coilpulse.go`:
  the Tesla coil rung by the pickup. `column.go`: the variant.
- `export/`: both versions' circuits as SPICE netlists and KiCad schematics
  (`flux_ship_*` the design, `flux_ship_marx_*` the variant).
