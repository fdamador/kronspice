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

## The circuits

kronspice solves the shot as three circuits (element names as in `export/*.cir`;
red values follow the plasma run's shell radius R(t)): (a) the squeeze as two
meshes on one moving shell (`squeeze.Tube.Twin`), (b) the pickup coil as a T
with the shell (`CoreTwin`), (c) the pickup's capacitor through the gap into the
4-turn primary, coupled to each of the 20 secondary sections (`coilpulse.go`).

![The design's circuits](viz/flux_ship_circuit.png)

The coil in (c) is the present ship's. Its whole circuit, with a globe and a primary at
each end and switches for up or down, is from [examples/tesla_ship](../tesla_ship); the
values in it are for that ship's steady 20 kW drive. The squeeze runs use only the
setting drawn (up), with the coil's foot grounded directly.

![The present ship's whole circuit, set for up](../tesla_ship/viz/ship_circuit.png)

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
- **Cans** 20 cm across and 2 m tall, one Marx generator (all 20 stages) in each, fit round the core; 1.1 t of oil at most. At
  the top end 22 MV/m, against about 31 MV/m for oil in so short a pulse
  (J. C. Martin's formula) and about 3 for plain air.
- **Not modelled:** the cans' own effect on the coil. Metal cans at 0.6 m round
  its lower 2 m would add 2πε0/ln(0.6/0.25) = 64 pF/m near the foot, by hand
  estimate about 4 % off the frequency, and they would stand in the E×B flow
  there. Also the switching spread between the 20 generators (each is modelled
  alike, with no jitter), the insulation of the tube
  against the coil (11 MV/m at 0.94 MV), and the pickup's leads.

### The Marx generators stage by stage

User request, 2026-12-24. The table above takes each generator as already
erected: one capacitor at 800 kV with its 20 stage leads in series
(`FullColumn`). Each oil can holds one generator, its 20 stages standing inside it as one
stack 8 cm across. `marx.go` draws one generator in full and drives its share of
the tube (20 × the tube's inductance at the same voltage; the tube's path R(t)
shifted by the erection time):

- 20 stages of 67.5 nF at 40 kV, each with a 50 nH, 3 mΩ lead; charging and
  grounding chains of 10 kΩ; 15 pF from every node to the can; 19 spark gaps
  of 12 mm, gap 1 triggered, the rest breaking at 44 kV.
- Gaps: the kronspice arc element with the Cassie law. While the channel
  forms this is the Rompe–Weizel spark law when τ = p·d²/(a·U0²); air's
  constant a is quoted as 0.5–1 atm·cm²/(V²·s) and both ends are run.
  J. C. Martin's resistive-phase time (6.0 ns here) is printed beside it.
- The gap and resistor losses are put back into the tube's own run as a
  series resistance, and the Marx is run again on the new path (3 passes;
  converged to 0.2 %).

| Rompe–Weizel a | 1 | 0.5 |
|---|---|---|
| erection (last gap breaks) | 11.2 ns | 20.5 ns |
| lost in the 19 gaps, per generator | 136 J (12.6 %) | 180 J (16.7 %) |
| charging resistors, leads | 1.1 J, 1.1 J | 0.9 J, 0.9 J |
| peak current per generator (erected 8.3 kA) | 7.37 kA | 7.11 kA |
| gap losses as a resistance on the tube | 0.435 Ω | 0.594 Ω |
| into the pickup's capacitor (erected 2,059 J) | 1,792 J | 1,689 J |
| compression (erected 4.09) | 4.00 | 3.97 |

![The Marx generator inside one oil can](viz/flux_ship_marx_can.png)

The same circuit laid out flat, as in the netlist:

![One Marx generator, stage by stage](viz/flux_ship_marx_circuit.png)

![The full Marx circuit](viz/flux_ship_marx.png)

- **The stack erects from both ends.** The load pulls the top gaps over as
  the bottom ones break, so the last gaps to break are in the middle.
- **The gaps cost 13–18 % of the pickup's energy.** Most of it is lost while the
  channels form, at low current, so a constant resistance on the tube
  (0.4–0.6 Ω) lowers the peak by only 5–7 %, against 11–15 % in the stage-by-stage
  run. The rest of the report (globe, shots a second) uses the erected
  figures.
- Books close to 1e-6 of the bank. Netlist and KiCad schematic:
  `export/flux_ship_marx_full.*`. Figure data: `-marxdata viz/data`, then
  `viz/plot_marx.py`.

### Proposed: charged by the Tesla coil, fired one at a time

User proposal, 2026-12-24: the Tesla coil charges the Marx generators, and the 20
generators fire one at a time in sequence. Drawn, not simulated: a tap near
the coil's foot rectified onto a 40 kV charging bus, a resistor from the bus into
each can, a trigger sequencer, and an output gap per can that holds off the
shared bus while that can charges.

![The proposed system](viz/flux_ship_marx_sequence.png)

| into the 5 m helium tube | current | compression | to the pickup |
|---|---|---|---|
| all 20 cans together, 21.6 kJ | 163 kA | 4.09 | 2,059 J |
| one can alone, 1,080 J (`run_output_column.txt`) | 34 kA | 1.07 | 0.1 J |

- **One can alone hardly moves the shell**, and each shot spends 1,292 J on the
  seed field, more than the can holds. One can per shot needs a smaller tube.
- **Shots this far apart do not add up.** One can's shot is over in about 1 µs and
  the next fires 119 ms later (mode 1 below), so the tube is at rest again and every shot
  is the 34 kA one-can shot. Landing inside one squeeze would need a can to
  recharge in about 1 µs, at 1.1 GW.
- **The loop does not pay for itself:** at most 9 % of the bank comes back through
  the pickup per shot, so the 20 kW supply makes up the rest (drawn on the primary).

#### How close together the cans can fire

User request, 2026-12-24: fire each can as soon as it is charged. `charge.go`
charges one can's generator from the 40 kV bus, stage by stage, with every
capacitor empty, the gaps open and no load (the 50 nH leads and 15 pF strays act
on nanoseconds and are left out):

| limit | time per can | note |
|---|---|---|
| 10 kΩ chains, every stage at 99 % | 1.01 s | RC ladder, slowest τ = 2·Rch·Cs·(2N/π)² = 219 ms |
| chains of 1 kΩ / 0.5 kΩ | 101 / 51 ms | more loss while the stack erects |
| 20 kW supply, resistive charging | 108 ms | draws 2,170 J to store 1,067 J |
| 20 kW supply, resonant charging | 54 ms | 1,080 J / 20 kW, the can alone |
| the same plus the 1,292 J seed field | **119 ms** | 2,372 J / 20 kW, one-can shots |
| gap recovery, air at 1 atm | ms | below the others |
| one can's shot in the tube | ≈ 1 µs | field peak at 0.48 µs |

A can charges in 54 ms at best, but every shot also needs the 1,292 J seed field
from the same supply, so the shortest spacing between one-can shots is **119 ms**
(8.4 shots a second). A shorter spacing needs more supply power, since the
spacing is the energy per shot divided by the power. Winterberg's Super Marx
([arXiv:0902.1145](https://arxiv.org/pdf/0902.1145), 2009, §3, Figs. 2–5; copy in
`reference/0902.1145v1.pdf`) works the other way round. Many ordinary Marx
generators charge large capacitors slowly, and then the capacitors discharge
together in about 1e-7 s. In Fuelling's variant, which he describes, the Marx
generators sit inside the capacitors in transformer oil, as here. For this ship
that means charging the 20 cans in turn (1.08 s) and firing them together, the
second travelling mode below.

#### Two travelling modes

User request, 2026-12-24: a second travelling mode that charges the cans in turn and
fires all 20 together. The same hardware does both; only the sequencer changes
(`charge.go`, `TravelModes`; resonant charging on 20 kW):

![The two modes](viz/flux_ship_modes.png)

| on 20 kW | mode 1: each can alone | mode 2: in turn, then together |
|---|---|---|
| energy per shot (bank + seed field) | 2,372 J | 22,892 J |
| time between shots | 119 ms | 1.145 s (20 × 54 ms + 65 ms seed) |
| shots per second | 8.4 | 0.87 |
| tube current, compression | 34 kA, 1.07 | 163 kA, 4.09 |
| to the pickup a shot | 0.075 J | 2,059 J |
| average power up the lit globe | 0.55 W | 1.57 kW |

Mode 2 moves about 2,800 times more power up through the globe. In mode 1 each shot
pays the full seed field for a 7 % squeeze. Mode 1 is useful only as a standby that
keeps the cans cycling and checks each generator on its own. Mode 2 is the variant's
existing shot (0.87 shots a second), now with its charging cycle counted.

Helium's lines are taken from the NRL formula for their excitation; whether they
escape or stay trapped changes the result by less than 1 % at equal mass.

## Files

- `squeeze/`: the plasma model and its circuit twins, shared with
  [examples/plasma_flux](../plasma_flux), which has the study it came from, the
  model's description, checks and sources.
- `ship.go`, `design.go`: the design and the search that found it. `coilpulse.go`:
  the Tesla coil rung by the pickup. `column.go`: the variant. `marx.go`: its
  Marx generators stage by stage; `charge.go`: charging one can, the spacing between cans and the two travelling modes; `viz/plot_modes.py` draws `viz/flux_ship_modes.png`; `viz/plot_marx.py` draws `viz/flux_ship_marx.png`. `viz/plot_schematics.py`
  draws the schematics `viz/flux_ship_circuit.png` and `viz/flux_ship_marx_circuit.png`;
  `viz/plot_marx_can.py` the generator inside its can, `viz/plot_marx_sequence.py` the
  proposed sequenced system.
- `export/`: both versions' circuits as SPICE netlists and KiCad schematics
  (`flux_ship_*` the design, `flux_ship_marx_*` the variant).
