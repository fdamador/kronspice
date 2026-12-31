# Leedskalnin's perpetual motion holder

Edward Leedskalnin's booklet *Magnetic Current* (Rock Gate, Homestead,
Florida, 1945) describes an iron U with two coils. A car battery magnetizes
it with an iron bar across the prongs. With the battery gone the bar stays
stuck, and pulling it off flashes a bulb connected to the coils. He held it
six months, "and when I pulled off the six-inch bar I got just as much light
out of it as I got in the first time", and concluded that the magnets, once
started in an orbit, "will never stop".

This is entry H56 of the hypothesis register in `CLAUDE.md`.

**Result.** The simulation reproduces what he saw: the holding, the flash,
and equal light after any wait. It does not support perpetual motion as a
source of energy. Holding takes no power and gives none, and the hand that
pulls the bar off puts in about three times the energy the bulb gets.

![The three stages](viz/stages.png)

Illustrated report: [leedskalning_pmh_report.pdf](leedskalning_pmh_report.pdf).

```
go run ./examples/leedskalning_pmh            # under a minute; output in run_output.txt
go run ./examples/leedskalning_pmh -csv w.csv # waveforms of the whole test
```

## What was built

From the booklet: U of 1.5 in round "iron or soft steel", prongs 1 ft long
and 3 in apart; two 6 in spools of 1500 turns of size 16 wire; bar 1.5 in
square and 6 in long; a 6–8 V blue-bead radio bulb.

Declared here, because the booklet does not say:

| Quantity | Value |
|---|---|
| Steel | Jiles–Atherton 1986 parameters: Ms 1.6 MA/m, a 1100, k 400 A/m, c 0.2, α 1.6e-3 |
| Conductivity | 6 MS/m; the U is solid, the bar laminated ("if possible") |
| Gap left in each joint | 25 µm ("fit good so it lies even") |
| Battery | 9 V, 1.7 Ω inside, across the two joints of the coils for 2 s (the booklet's car battery is a case in section 5) |
| Coils | in series in a closed loop, the end of each joined to the start of the other, so their fields add round the iron; 3.63 Ω each from the winding |
| Bulb | #44, 6.3 V 0.25 A: a fixed 12 Ω in the circuit, a heating filament in the check solver |
| Pull | 1 m/s, straight off, to 100 mm |

The magnetic side is a dual circuit: the rate of change of flux is a voltage
and the magnetomotive force a current. The U and the bar are two hysteretic
cores (U elements). The joints are one inductor that falls as 1/gap while the
bar moves, so the ledger books the hand's work on its mechanical port. Eddy
currents in the solid U are a resistor, from the slowest flux mode of a round
bar.

## What it does

| Pull | B before | Peak | Bulb | Hand |
|---|---|---|---|---|
| 1, charged once | 0.603 T | 0.41 A, 5.0 V | 0.186 J | 0.656 J |
| 2, bar put back, no battery | 0.110 T | 0.07 A | 0.004 J | 0.022 J |
| 3 | 0.061 T | 0.04 A | 0.001 J | 0.007 J |
| recharged with the battery | 0.603 T | 0.41 A, 5.0 V | 0.186 J | 0.656 J |

- **It holds.** The iron keeps 0.60 T and grips the bar with 326 N.
  The coil and eddy currents die away and nothing flows, not even round the
  closed loop of coils. Over five days the stored energy does not change
  beyond rounding.
- **Waiting costs nothing.** After 1 hour, 1 day and 10 days the bulb gets
  the same 0.1852 J. Leedskalnin's six months is what the model predicts. It
  was not run to six months: the simulator's clock is too coarse there to
  resolve the pull. Slow magnetic creep in real iron is not modelled.
- **The hand pays for the light.** In the first pull the hand gives 0.656 J
  and the iron 0.081 J. The bulb takes 0.186 J, the coils 0.028 J, eddy
  currents 0.343 J and hysteresis 0.177 J. The sums close to 0.4 %.
- **One charge, one flash.** Opening the joint demagnetizes the iron. Put
  back without the battery, the bar gives 2 % of the light. The booklet also
  connects the battery again before the second pull.
- **"Do it quickly" is right.** The filament stays dark at 1 mm/s, glows red
  at 1 cm/s and reaches about 1600 K, orange, at 1 m/s.
- **The fit matters.** 0.5 mm of gap leaves 48 N of grip and a dark bulb.
  Harder steel holds more (0.95 T, bright); softer iron less (0.22 T, dark).
- **The battery hardly matters** once it saturates the iron: 9 V and 6.3 V
  leave the same field.
- **Where the loop is open does not matter to the holding.** Opened at one
  joint, with the battery across the two wires left, it keeps the same 0.60 T.
  Joined start to start and end to end, the coils would cancel instead.

### Why it lasts after one charge

Each iron atom is a permanent magnet through its electrons' spin, which needs
no supply. The battery only lines up regions (domains) that were pointing
every way. Impurities and strains in the steel then hold the domain walls,
and the closed iron path leaves almost no free poles to push them back.
Heat is lost only where a current flows or the magnetism changes, so holding
costs nothing. An electromagnet needs its battery for the resistance of the
wire, not for the field. The battery gave 38.5 J, nearly all of it lost as
heat while charging; the first pull gets 0.081 J back from the field.

The magnetized iron is a store of energy that keeps itself, pinned in a
metastable state until the joint is opened. A constant flux induces no
voltage, so nothing is lost while it waits and nothing can be drawn from it.

## How far to trust it

- A separately written solver (`twin.go`) agrees on the held field, the peak
  current and the bulb's energy within 1 %.
- With the coil open and no eddy currents, the hand's work equals the pull
  Φ²/(μ0·A) times the distance within 1 %.
- The steel and the joint gap are assumed, and section 5 of the output shows
  how strongly they matter. Measure them before comparing with a bench.
- Fringing at the opening joints is left out, and the leakage between the
  prongs is an estimate for two parallel bars.
- The booklet's hanging-magnet and spinning-Alnico tests are not modelled.

**Bench test.** Measure the hand's work with a load cell and a displacement
sensor, and the bulb's with its voltage and current. An energy gain would
need bulb plus coil heat above the hand's work; the prediction is about
0.21 J against 0.66 J.

## An engine fault found here

The first runs held 0.50 T, and a second pull without the battery looked
almost as bright as the first. The separate solver disagreed. The core
element (`device/core.go`) judged the direction of H from one time step at a
time, so a slow reversal in very small steps was missed. It now measures from
the last turning point; `analysis/core_reversal_test.go` guards it.

## Source

Two copies were read:
[archive.org](https://archive.org/details/edleedskalninmagneticcurrent) and
[cpq.github.io](https://cpq.github.io/books/magncur.pdf). Both are later
retyped editions with added drawings, not scans of the 1945 print. The
holder's text is the same in both. The booklet carries a 1945 copyright
notice; its present status was not checked.
