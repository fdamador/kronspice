# Kapanadze: a spark pulser, two earth rods and a 50 Hz tank

A circulated Russian drawing of a "Kapanadze generator", built as drawn. A
spark gap discharges a capacitor through a stack of flyback cores into a
heavy wire between two earth rods 10 m apart. A 50 Hz tank and a load
transformer sit in that wire. Tariel Kapanadze's devices are claimed to
deliver far more than they draw. The drawing states no equation and no
measured power, so this example computes the standard prediction, with every
joule on the ledger, and what a bench test would have to show.

**Result.** At 3 kV the pulser draws 129 W and the load receives 3 nW. The
pulses last microseconds and the tank answers only to 50 Hz. What the tank
does pick up is any 50 Hz voltage already present between the two rods, and
the pulser plays no part in that. Evolving the parts raises the load to 41 W
with the earth rods kept, and to 379 W of 549 W (69 %) with a wire in place
of the earth. No design gives more than it takes.

![the circuit](viz/circuit.png)

```
go run ./examples/Kapanadze                 # about 20 seconds
go run ./examples/Kapanadze -evolve all     # the genetic search, an hour or more
go test ./examples/Kapanadze
go run ./cmd/kronspice examples/Kapanadze/export/kapanadze_drawing.cir
```

## Construction

| Part | Printed on the drawing | Declared here |
|---|---|---|
| Source | 1–3 kV AC | taken as rms at 50 Hz; 100 Ω, 1 A short-circuit current |
| Choke | from a fluorescent lamp | 1.2 H, 40 Ω, not saturating |
| Gap | fires at 50 Hz | 6 ms into each cycle, closing in 20 ns; 60 V arc; conducts for 10 ms, past the end of the follow current |
| C1 | 0.1 µF | 1 µH and 0.05 Ω in the discharge loop |
| Pulse transformer | five flyback (TVS) cores stacked | 1 : 3 turns, counted from the drawing; 2 cm² and 0.2 m per core, 0.45 T, Jiles–Atherton hysteresis |
| Earth | two rods, 10 m apart | 1.5 m × 16 mm rods in 100 Ω·m soil: 58 Ω each (Dwight); 15 µH of wire |
| Tank | 20 µF, 1000 V, resonant at 50 Hz | 0.507 H, which follows from the two printed values |
| Load transformer | powerful, maybe a welding one | 220 : 60, coupling 0.987, 60 W iron loss at 220 V |
| Load | R | 3.6 Ω, which is 1 kW at 60 V |

The pulser and the heavy wire touch only through the cores. Capacitance
between the windings and to the ground is left out, and so is any difference
between the metals of the two rods.

## Results

![results](viz/results.png)

**1. Where the power goes** (means over five cycles):

| Source | C1 at firing | C1's energy × 50 Hz | Input | Arc | Earth rods | Source, choke, diode | Primary loop | Cores | Load |
|---|---|---|---|---|---|---|---|---|---|
| 1 kV | 1.56 kV | 6.1 W | 24.8 W | 9.5 W | 4.0 W | 10.9 W | 0.2 W | 0.2 W | 0.5 nW |
| 2 kV | 3.76 kV | 35.4 W | 62.9 W | 20.2 W | 21.3 W | 17.0 W | 3.8 W | 0.6 W | 1.9 nW |
| 3 kV | 6.24 kV | 97.3 W | 129.4 W | 40.5 W | 49.7 W | 20.5 W | 17.6 W | 1.1 W | 3.4 nW |

The books close to 3×10⁻⁴ of the input. C1 charges above the source's peak
because it resonates with the choke and the source's leakage. At one shot a
cycle, C1's energy is a ceiling for everything behind the gap: 97 W at 3 kV,
whatever the rest of the circuit does. A kilowatt cannot come through it.

**2. Why the load gets nothing.** The heavy wire sees 12.8 kV and 82 A peak,
but each pulse swings both ways and ends where it began. A transformer's
voltage is the rate of change of its flux, so over a cycle it averages to
zero, and its 50 Hz part is only 0.8 mV. The cores set a limit too: with the
flux confined to ±0.45 T, the 50 Hz part can never exceed 0.54 V, or 0.24 mW
in this load, however hard the pulser drives.

**3. Changing the pulse side** (3 kV, 129 W in):

| Change | Load | Share of input |
|---|---|---|
| as drawn | 3 nW | 3×10⁻¹¹ |
| 10 : 3 turns | 0.15 µW | 10⁻⁹ |
| 10 : 30 turns | 66 µW | 5×10⁻⁷ |
| wire in place of the earth | about 1.5 µW | 10⁻⁸ |
| a diode in the heavy wire | 31 mW | 2×10⁻⁴ |
| diode and wire | 2.8 W | 2 % |
| diode, wire and 10 : 30 turns | 7.5 W | 6 % |

A diode helps because it makes the pulses one-way, so they charge C2. The
earth between the rods only wastes the pulse. The best of these still
turns 129 W into only 7 W. Study 6 does much better by retuning the tank.

**4. What the tank does pick up.** With the pulser off and a 50 Hz voltage
between the rods, each row at its best load:

| Earth loop | Load power at 1 V | At 230 V | Voltage needed for 1 kW |
|---|---|---|---|
| 116 Ω (the rods above) | 1.9 mW | 98 W | 733 V |
| 20 Ω | 12 mW | 609 W | 295 V |
| 10 Ω | 22 mW | 1.15 kW | 214 V |
| 4 Ω | 44 mW | 2.3 kW | 152 V |
| 1 Ω | 76 mW | 4.0 kW | 115 V |

Earth currents from a mains network do put small 50 Hz voltages between
rods. They give milliwatts, paid for by the network. A kilowatt needs
something like a mains phase on the loop through earths of about 10 Ω or
less. Such a connection is dangerous, and a meter on the pulser's supply
would not see it.

**5. The bench test.** With 1 V between the rods the load takes 1.6359 mW
with the pulser on and 1.6368 mW with it off. So:

- measure the load with the pulser on and off;
- measure the voltage between the rods, and the current in each earth lead,
  before anything else is connected;
- repeat with a wire in place of the earth, on a battery supply with no
  connection to the mains;
- take true input and output power over whole cycles.

A load that needs the pulser and takes more than the pulser draws would be a
deviation from this prediction. None is computed here.

**6. Evolving it for more load power.** NSGA-II (`evo`) looks for the most
power in the 3.6 Ω load from the least input. The source, the choke, the five
cores and one shot per cycle stay as they are. The genes are the turns, the
load transformer's ratio, the firing time, C1, C2 and the tank frequency. A
design is rejected if it exceeds any of these limits:

- 10 kV on C1, or the printed 1000 V on C2;
- 1.2 times the load transformer's rated flux;
- 300 mm² of copper in the cores' window;
- books open by more than 0.5 % of the input, or not settled within 1 %.

Added turns bring leakage inductance (0.1 µH per turn²) and copper
resistance with them.

![evolved designs](viz/evolved.png)

| Search (48 designs, 30 generations) | Most load power | Its input | Best efficiency |
|---|---|---|---|
| printed values kept; turns, ratio and firing time free | 4.6 mW | 400 W | 0.001 % |
| all part values free, earth rods kept | 40.8 W (second seed 32.5 W) | 712 W | 25 % at 4 W (29 % at 3 W) |
| the same with a diode in the heavy wire | 16.2 W | 219 W | 22 % at 3 W |
| diode, and a wire in place of the earth | 358 W | 790 W | 78 % at 15 W |
| wire in place of the earth, no diode | 597 W (second seed 449 W) | 1,099 W | 82 % at 31 W (81 % at 10 W) |

Rounded to values one could build:

| Design | Turns | Load transformer | C1 | C2 | Tank | Fires at | Input | Load |
|---|---|---|---|---|---|---|---|---|
| earth rods kept | 43 : 21 | 4.8 : 1 | 0.54 µF | 0.127 µF | 4.2 kHz | 9.9 ms | 711 W | 40.7 W (6 %) |
| wire, most power | 51 : 21 | 0.8 : 1 | 1.26 µF | 5.4 µF | 4.3 kHz | 9.9 ms | 1,099 W | 596 W (54 %) |
| **wire, balanced** | 69 : 16 | 1 : 1 | 0.4 µF | 5.2 µF | 4.85 kHz | 9.9 ms | 549 W | **379 W (69 %)** |
| wire, small | 85 : 11 | 1.46 : 1 | 0.054 µF | 1.8 µF | 3.8 kHz | 9.9 ms | 37 W | 30.3 W (82 %) |

What evolution changed, tested by putting one thing back in the balanced
design:

| Put back | Load |
|---|---|
| nothing | 379 W |
| the earth rods | 1.7 W |
| the printed tank, 20 µF at 50 Hz | 0.2 W |
| 1 : 3 turns on the cores | 0.05 W |

So three changes are needed together. More turns slow the pulse and match it
to the wire, a tank of a few kilohertz can ring with it, and a wire does not
waste it as the earth does. A larger C1 then sets how much energy each shot
carries. A diode is no help once the tank is tuned: taking it out of the best
diode design raises the load from 356 to 502 W.

A separate solver (`twin.go`, fixed-step Runge–Kutta with no matrix) gives
40.9, 596, 379 and 30.4 W for the four rounded designs.

Before building one:

- **The load does not get 50 Hz.** It gets a burst of a few kilohertz 50
  times a second, up to 634 V peak in the balanced design. A heater accepts
  that; ordinary appliances do not. They would need a rectifier and an
  inverter.
- **The windings need litz wire or foil.** Skin effect is not modelled. With
  five times the winding resistance the balanced design falls to 319 W.
- **The voltages are lethal**: 7 kV on C1, and hundreds of volts at up to
  300 A in the heavy wire.

## Limits of the model

- The gap's firing instant is imposed, as the drawing's 50 Hz prescribes. If
  it fired several times a cycle, input and losses would rise together.
- With 10× finer steps at 3 kV the input stays at 129.4 W and the load at
  3.4 nW. Loads far below a milliwatt depend on the cores' hysteresis, so read
  them as orders of magnitude.
- The load transformer is linear with a fixed 800 Ω iron loss, and the choke
  does not saturate. A real transformer at 4 kHz needs a ferrite or thin-strip
  core.
- Two seeds of the two main searches trace the same curve of load against
  input, but their extreme points differ, so the 597 W is not a proven maximum.
- The drawing's idea that the earth itself supplies energy comes with no
  equation, so there is no hypothetical model of it here.

## Files

| File | What it holds |
|---|---|
| `circuit.go` | the drawing with its values, the transient and its books, the 50 Hz solution |
| `main.go` | the six studies; `-data DIR` writes the CSV files |
| `evolve.go` | the genetic search, its limits and the rounded designs |
| `twin.go` | the separate solver |
| `main_test.go` | evolved designs against limits and twin, books, energy ceiling, core limit, step convergence, phasor against transient, pulser on and off |
| `export_test.go`, `export/` | netlists, KiCad schematics and results sheets |
| `viz/plot.py` | the figures |
| `kapanadze_report.pdf`, `viz/make_report.py` | this study as a PDF report, and the script that makes it |
| `run_output.txt` | the full printed run |
| `evolve_output.txt` | the searches' printed results; their "careful re-run" lines come from an earlier check that `twin.go` replaced |

## Sources

- The drawing: author and date unknown, supplied by the user. Its labels are
  translated in `viz/circuit.png`.
- T. Kapanadze, "Independent energy device," WO 2008/103129 A1, 2008: the
  claim that a device keeps generating after an initial supply. Seen only as
  a third-party copy; not checked against the WIPO record. The drawing is not
  taken from it.
- H. B. Dwight, "Calculation of resistances to ground," *Electrical
  Engineering* 55, 1319, 1936.
- D. C. Jiles, D. L. Atherton, *J. Magn. Magn. Mater.* 61, 48, 1986.
