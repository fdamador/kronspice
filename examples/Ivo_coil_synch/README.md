# Ivo_coil_synch: a high-voltage source and a high-current source on one output coil

One output coil (coil 2) sits between two sources, all coaxial and immersed
in degassed oil:

- **Coil 1, high voltage and low current.** A parallel bifilar coil used as
  the top load of a Tesla secondary.
- **Coil 3, high current and low voltage.** Two series bifilar coils inside
  the output coil, each driven by a MOSFET half-bridge through a series
  capacitor.

The aim is that the load sees both as one source: coil 1 adjusts the output
voltage, coil 3 the output amps, and feedback keeps them in phase while the
load and the distance between the coils change.

**Try it: [viz/ivo_coil_synch.html](viz/ivo_coil_synch.html).** Set volts,
amps and phase for coils 1 and 3 and read the output, for ideal connections,
for the simulated machine at any gap (add `#ivo` to the address) or for the
matched machine (`#matched`). It needs no installation or network.

```
go run ./examples/Ivo_coil_synch                       # studies 1–8 below, a few seconds
go run ./examples/Ivo_coil_synch -part control         # feedback, ~10 s
go run ./examples/Ivo_coil_synch -part bridge          # switching half-bridges, ~15 s
go run ./examples/Ivo_coil_synch -part frontier        # evolution by load, a few minutes
go run ./examples/Ivo_coil_synch -part radiation       # field check, about a minute
go run ./examples/Ivo_coil_synch -part tune            # evolve the PID gains, a few minutes
go run ./examples/Ivo_coil_synch -part panel -data examples/Ivo_coil_synch/viz    # rebuild the HTML panel
python examples/Ivo_coil_synch/viz/plot.py
go run ./examples/Ivo_coil_synch -part matched         # all three coils at one resonance, ~10 s
go run ./examples/Ivo_coil_synch -part control-matched # that machine run by two signals with feedback, ~10 s
go run ./examples/Ivo_coil_synch -part evolve-matched  # its search, many minutes: run it in Docker
go test ./examples/Ivo_coil_synch
```

`-data examples/Ivo_coil_synch/viz/data` writes the CSV files. Printed
results: [run_output.txt](run_output.txt), [frontier_output.txt](frontier_output.txt),
[matched_output.txt](matched_output.txt),
[control_matched_output.txt](control_matched_output.txt).

## Results

1. **The two sources do act as one.** For the load, the machine is one EMF
   behind one impedance (946 + j612 Ω in the 1 kΩ design). The phase that
   puts them in step is the same for every load.
2. **Power is the limit, not volts or amps.** The 1 kΩ design gives 1011 V ×
   1.011 A = 1023 W from 1384 W in. In step, the amplitudes add, so the load
   gets (√P₁ + √P₂)²: 1023 W, where the drives alone give 57 and 598 W. Both
   drives supply more to make this happen.
3. **The gap must be followed.** Moving coil 1 by 3 mm puts the sources 67°
   out of step. Returning the frequency (173.3 instead of 174.5 kHz) restores
   it.
4. **Feedback works.** Three loops hold the load voltage and bring the
   sources back into step after each disturbance.
5. **Coil 2 is an electric shield, not a magnetic one.** It cuts the
   capacitance from coil 1 to coil 3 by a factor of about 2,900. Magnetic
   coupling between them stays at k = 0.24.
6. **For power alone, the high-voltage coil is not needed.** With the
   frequency left free, coil 3 on its own gives more power inside the same
   ratings at every load tested (1448 W against 1046 W at 1 kΩ).

7. **All three coils can share one resonance with quarter-wave wires**, if
   they are spaced well apart. That machine gives about 490 W at 8.23 MHz;
   see the next section.

![stack](viz/stack.png)

## The matched machine: one resonance, quarter-wave wires

Two rules: all three coils have the same resonant frequency, and each wire is
a quarter wavelength long. The machine above does not meet them: its coils
resonate far apart (coil 1 at 174 kHz, coil 2 near 2 MHz, coil 3 higher).

One construction meets both. Each coil is held at its lower end and free at
its upper end, and its wire is cut until its first resonance is at the shared
frequency. Current is then largest at the held end and voltage at the free
end. Coil 1 stands on the Tesla secondary like Tesla's "extra coil", and no
coil needs a tuning capacitor.

![circuit and cross-section of the matched machine](viz/layout.png)

| At 8.23 MHz, λ/4 in oil = 6.14 m | Radius | Turns | Own resonance | Wire |
|---|---|---|---|---|
| coil 1, parallel bifilar | 276 mm | 2 × 3.52 | 8.2300 MHz | 6.11 m each |
| coil 2, output | 126 mm | 7.72 | 8.2300 MHz | 6.13 m |
| coil 3, series bifilar B (A inside it) | 45 mm | 21.87 | 8.2300 MHz | 6.21 m each |

Windings 600 mm high, in a closed grounded can 1.1 m across, full of oil.
Into 1 kΩ, inside the ratings:

| Drive | Load | Input |
|---|---|---|
| coil 1 alone | 357 V, 128 W | 606 W |
| coil 3 alone | 343 V, 118 W | 375 W |
| **both, in step** | **700 V, 0.70 A, 490 W** | 934 W |
| both, a quarter cycle apart | 495 V, 245 W | 996 W |
| both, half a cycle apart | 14 V, 0 W | 1028 W |

- **In step, the load takes four times what one source gives**, from less
  input than the two take separately. The rest of each source's power, lost
  as heat when it runs alone, goes to the load instead. Output stays below
  input (efficiency 0.52).
- **The shared frequency has to be hit closely.** 2 % off, the output drops
  from 490 to about 100 W. Wires cut 1 % wrong cost up to half of it; retuning
  the drive recovers part. On a bench, cut by measured resonance, not by tape.
- **Matched coils must stand apart.** Close together they split the shared
  resonance and block each other: at the first machine's spacing the same
  rules give 59 W.
- **Coil 3 is no longer a high-amps coil.** With a quarter wave of wire it
  takes 180 V and 3.7 A. A coil for 100 A at 10 V needs a few thick turns,
  far shorter than a quarter wave.
- **Radiation matters here.** At 8 MHz up to 55 W would leave as waves without
  the can (upper estimate, dipole formulas). The closed can keeps it in.
- **The searches agree.** Four runs from different seeds end at 452–485 W,
  8.3–9.6 MHz and nearly the same radii as this design.
- **Compared with the first machine**, whose coils are tuned by capacitors:
  1023 W at efficiency 0.74.

The model is separate from the first machine's (`quarter.go`): capacitances
from charged rings and inductances from current rings inside the can, ten
slices per winding. It equals kronspice's AC analysis to 1e-7 and a lone
coil's resonance agrees with Medhurst's measured data to 5 %. With 14 and 20
slices the turns move by up to 0.3 % and the output to 493 and 411 W, so read
the power as 400–500 W. Left out: loss in the can, and the travel time across
it (about 1/20 wavelength).

### Run by two signals

Both signals come from one 8.23 MHz clock (`control_matched.go`). Signal 1
drives coil 1 and leads by about 19° (6.4 ns). Signal 2 is the clock itself
and drives both half-bridges of coil 3. The controller sets three numbers:

| Loop | Senses | Sets |
|---|---|---|
| voltage | load voltage | one amplitude for both signals |
| phase | each signal's part of the load voltage | signal 1's lead |
| frequency | angle of coil 1's free end against the HV bridge's output | the clock |

To tell the two parts of the load voltage apart, signal 1's phase wobbles by
5.7° at 3.3 kHz and the controller fits what follows it.

![feedback with two signals](viz/two_signals.png)

Set to 500 V, in steady state after each change:

| Change | Load, all loops | Sources apart | Load, voltage loop only | Sources apart |
|---|---|---|---|---|
| start, 1000 Ω | 500 V | 1.3° | 500 V | 0.2° |
| load to 700 Ω | 500 V | 1.9° | 500 V | 0.2° |
| load to 1300 Ω | 500 V | 1.0° | 500 V | 0.2° |
| signal 1's driver 10 ns late | 500 V | 1.0° | 500 V, 7 % more input | 29° |
| oil permittivity −2 % | 500 V | 3.6° | 500 V, drive at 94 % | 28° |
| feed capacitor −2 % | 500 V at 8.308 MHz | 5.7° | **366 V**, drive at its limit | 10° |

- **The changes add up:** the delay stays while the oil drifts, and both stay
  while the capacitor drifts.
- **Load steps** pass in under 0.1 ms, but not without a jolt. Going from
  700 to 1300 Ω the load peaks at 810 V and stays above 600 V for 25 µs; 1000 to 700 Ω
  dips to 371 V.
- **The frequency loop is there for the feed.** The part with the sharpest
  resonance is the Tesla secondary's series capacitor, not a coil: the oil's
  2 % moves the best frequency little, the capacitor's 2 % moves it by about
  0.9 %. During that change the load sagged to 394 V and took about 4 ms to
  come back. The run squeezes the drift into 2 ms; a real one takes minutes.
- **A larger capacitor is the worse case for this loop.** At +1 % it follows
  the feed away from the coils' own resonance, and the most the machine can
  give falls to 408 W, against 470 W with the frequency left alone. Use a
  stable capacitor (C0G or vacuum), so the loop has little to do.
- **At 700 Ω the bridges are at 97 %.** 500 V is about the most this machine
  can hold over ±30 % of load.
- **Noise:** with 1 % noise on the voltage sensors the load stays within
  0.6 % and the sources within 7°.
- **It takes fast hardware:** 2 million samples a second and timing steps
  well under a nanosecond (1° is 0.34 ns), so an FPGA with fine delay lines.

- **Watch the wire heating.** If the capacitor drifts −2 % on its own, with
  the oil as designed, holding 500 V takes the hottest wire to 113 % of its
  rated current even with all loops on.

**Try it:** open [viz/ivo_coil_synch.html#signals](viz/ivo_coil_synch.html).
Set both signals, the clock, the load and the drifts, and switch each loop on
or off. The page splits the output power into three parts:

P = P₁ + P₂ + 2·√(P₁P₂)·cos δ

that is, each signal alone plus what they gain (or lose) by arriving δ apart.
At 500 V: 65 + 60 + 125 = 250 W, from 477 W drawn by the bridges. The page
also gives the watts in each coil. It shows where the loops settle, not the
way there. It solves a 32-equation
reduction of the network (`signals.go`), within 1e-7 of the full 126.

Watts coil by coil, at the starting settings and at full drive:

| | 500 V on the load | 700 V on the load |
|---|---|---|
| Drawn by the bridges | 477 W | 935 W |
| Lost before the coils (mostly the Tesla transformer) | 135 W | 265 W |
| Into coil 1 | 122 W | 238 W |
| Into coil 3 | 220 W | 432 W |
| Heat in the wire of coils 1 / 2 / 3 | 0.4 / 15 / 58 W | 0.7 / 30 / 115 W |
| Heat in the oil | 17 W | 34 W |
| Out of coil 2, into the load | 250 W | 490 W |

The simulation follows the amplitudes and phases of the full network, not the
bridges' switching edges. The gains are set by hand, not evolved.

## The question: 1000 V / 1 mA and 10 V / 100 A

Can coil 2 see 1010 V at 100.001 A? That is 101 kW, and the sources can give
1 W + 1000 W = 1001 W. Each source is modelled so that it delivers its rated
volts and amps into a matched load (`question.go`):

| Connection | Load gets |
|---|---|
| series, load chosen for 1010 V and 100 A | 0.02 V, 2 mA |
| series, no load | the volts add, no current |
| parallel, shorted | the amps add, no voltage |
| one core, coil 2 wound for 1000 V | 1000 V, 1.001 A, 1001 W |
| one core, coil 2 wound for 100 V | 100 V, 10.01 A, 1001 W |
| one core, coil 2 wound for 10 V | 10 V, 100.1 A, 1001 W |

So one coil can combine both sources completely, at any voltage it is wound
for, but it combines their power.

## Two designs

Evolved for the most load power inside the declared ratings, then rounded.

| | KVA | Balanced |
|---|---|---|
| load | 1 kΩ | 3 kΩ |
| output coil / series bifilar / HV coil turns | 98 / 2 × 22 / 2 × 6 | 110 / 2 × 20 / 2 × 10 |
| gap, coil 2 to coil 1 | 57 mm | 58.8 mm |
| capacitor across the load | 6.70 nF | 4.52 nF |
| frequency | 174.53 kHz | 175.57 kHz |
| output | 1011 V, 1.011 A, 1023 W | 1485 V, 0.495 A, 735 W |
| coil 1's drive alone / coil 3's alone | 57 / 598 W | 277 / 110 W |
| input, HV + half-bridges | 45 + 1339 W | 302 + 757 W |
| efficiency | 0.739 | 0.694 |

At a fixed load, volts and amps move together (V = I·R). Doubling the HV
drive of KVA raises both by 24 %; halving coil 3's drive lowers both by 38 %.
"Coil 1 sets the volts and coil 3 the amps" therefore describes what each
source supplies, not two independent knobs on the load.

## Distance and impedance

![gap](viz/gap.png)

The gap sets the capacitance between coils 1 and 2 and so the resonance of
coil 1, the coupling, and the source impedance. For KVA, retuned at each gap:

| Gap | C across it | Frequency | Source impedance | Matched load gets |
|---|---|---|---|---|
| 10 mm | 122 pF | 118.8 kHz | 13 + j52 Ω | 207 V, 3.88 A |
| 20 mm | 66.6 pF | 144.2 kHz | 365 + j439 Ω | 579 V, 1.01 A |
| 57 mm | 29.9 pF | 174.5 kHz | 946 + j612 Ω | 1076 V, 0.95 A |
| 80 mm | 24.0 pF | 181.5 kHz | 1133 + j652 Ω | 1249 V, 0.96 A |

These rows keep KVA's drive voltages, which are right for its own gap and
load. The others exceed the declared ratings (summed excess 0.10 at 57 mm,
0.65 at 10 mm), so read them as impedance, not as designs.

The largest current the oil lets across the gap, ω·ε·area·E, does not depend
on the distance: a wider gap holds more volts and passes the same amps.
Degassed oil allows about eight times the current of air in this geometry
(9.7 against 1.2 A peak): 2.2 times the permittivity and 5.3 times the rated
field, at a lower resonant frequency.

## Feedback

![feedback](viz/feedback.png)

- **Voltage loop** (PID): one amplitude for both drives, holds the load volts.
- **Phase loop** (PI): coil 1's phase. A 7° wobble at 250 Hz on that phase
  tags its contribution, so the controller can separate the two sources in
  the one voltage it measures.
- **Frequency loop** (PI): keeps coil 1 on resonance as the gap moves.

The gains were evolved (`-part tune`). Test: load steps of −30 % and +30 %,
then the gap moved −3 mm and +5 mm.

| | Out of step, settled after −3 mm / after +5 mm | Load voltage at the end |
|---|---|---|
| KVA, all loops | ≤ 4.7° / 2.1° | 800 V (set 800) |
| KVA, voltage loop only | 67° / 43° | 800 V |
| KVA, no feedback | 67° / 43° | 850 V |
| Balanced, all loops | ≤ 16° / 9.8° | 1201 V (set 1200) |
| Balanced, voltage loop only | 44° / 55° | 1200 V |

The limits: while the coil is moving the error reaches 34° (KVA) and 53°
(Balanced), and a load step to a higher resistance gives a spike of about
44 % before the voltage loop catches it.

**What staying in step buys.** Out of step, the voltage loop still holds the
voltage by making coil 3 work harder, and in KVA at −3 mm coil 1 is then
driven backwards (it absorbs 53 W). In step, both sources supply power. It
does not always save input or raise the most power available: for KVA at
−3 mm the limit inside the ratings falls from 1095 to 658 W, because the
half-bridges' series capacitors stay tuned to the old frequency. Retuning
them as well gives 998 W with the drives unchanged.

## The windings in the drawing

- **Parallel bifilar, "electric field magnifies, magnetic field cancels".**
  With the strands wound opposite ways and the bottom ends open, the magnetic
  field nearly cancels. The electric field is not magnified: it is the same as
  for one conductor at that voltage. In every version coil 1 acts almost only
  through its electric field (83 of 92 V at the load).
- **Series bifilar, "magnetic field amplifies".** Two strands in series have
  3.4 times the inductance of one, so their magnetic fields add. Its electric
  field changes the load voltage by 0.1 %.
- **The two inner coils** help each other when driven in phase. Driven in
  antiphase, as the opposite arrows would mean if they were simultaneous,
  they give 51 W instead of 989 W at the same 30 A.

## Coil 2 as a shield

Coil 2 is grounded at its base and stands between the sources like the grid
of a triode. Its screening factor from the grid formula (Vogdes & Elder) is
8,800. Coil 1's direct capacitance to coil 3 falls from 20.0 pF to 0.007 pF
and the current it drives into the low-voltage side from 234 mA to 0.08 mA.
Coil 2's own voltage drives 33 mA there, so that is what remains to filter.
The shield does nothing against the magnetic field: k is 0.24 between coils 1
and 3, 0.37 between 1 and 2, and 0.64 between 2 and 3.

## Does the high-voltage source help?

Both searches start from the two designs above. Without the HV drive the
frequency is free; with it, it must sit on coil 1's resonance.

| Load | Coil 3 alone | Both sources |
|---|---|---|
| 30 Ω | 1441 W (208 V, 6.93 A) | 1391 W (204 V, 6.81 A) |
| 100 Ω | 1449 W (381 V, 3.81 A) | 1380 W (371 V, 3.71 A) |
| 300 Ω | 1453 W (660 V, 2.2 A) | 1200 W (600 V, 2 A) |
| 1000 Ω | 1448 W (1203 V, 1.2 A) | 1046 W (1023 V, 1.02 A) |
| 3000 Ω | 1412 W (2058 V, 0.686 A) | 881 W (1625 V, 0.542 A) |
| 10000 Ω | 1026 W (3204 V, 0.32 A) | 29 W (538 V, 0.0538 A) |

These searches are short (two seeds), so a few percent either way means
nothing, and the 10 kΩ search with coil 1 did not converge. The direction is
clear, though: a coil wound for the load turns coil 3's power into high
voltage by itself. Coil 1 is worth having if its power comes from a source
that is already high-voltage.

## Field check: radiation from both sources

The circuit model holds the fields between the coils and leaves out waves
that travel away. `-part radiation` asks Maxwell's equations directly, on a
grid (`em/fdtd.go`), with no circuit model: an electric dipole (source 1), a
current loop (source 3) and a receiving wire with a load resistor. Results
are in [radiation_output.txt](radiation_output.txt).

1. **Radiation that has left does not care about the load.** With the load
   1.9 wavelengths away, each source sends the same energy whether the load is
   absent, 1 Ω, 73 Ω or 100 kΩ (equal to seven digits). At 0.18 wavelength it
   does: the energy sent changes by up to 15 %.
2. **The load receives both at once.** Its voltage with both sources is the
   sum of the two separate voltages, to 1 part in 10¹⁵.
3. **In step it takes four times what one source gives, not twice**, and the
   sources send no more than before. The extra energy is missing from what
   escapes elsewhere:

   | 73 Ω load, energy in nJ | Sent | Load | Escaped |
   |---|---|---|---|
   | source 1 alone | 0.3216 | 0.0012 | 0.3204 |
   | source 3 alone | 0.4282 | 0.0014 | 0.4269 |
   | both, in step | 0.7499 | 0.0052 | 0.7447 |
   | both, a quarter cycle apart | 0.7498 | 0.0026 | 0.7472 |
   | both, half a cycle apart | 0.7499 | 0.0000 | 0.7499 |

4. **Once absorbed, volts and amps follow the load.** Both add, in the ratio
   V/I = R: at 5 Ω 0.113 V and 22.6 mA, at 1000 Ω 3.01 V and 3.01 mA (peaks).
   The same radiation gives either high volts or high amps, chosen by the load.

The check is a scaled one: a 120 mm wavelength (2.5 GHz) and small antennas,
not this machine's windings. At 174.5 kHz the wavelength in air is 1.7 km, so
the real coils sit thousands of times closer than one wavelength, where a
source does feel the load. That is the regime the circuit model covers.

## Model and checks

- **Inductances** of every winding section from Maxwell's coaxial circles
  (`em.MutualCircles`), 37 windings all coupled. Capacitance between
  neighbouring coils from coaxial cylinders, split over five slices.
- **Same circuit three ways.** The compact network used for tuning, evolution
  and feedback equals kronspice's AC analysis to 1e-6 (`TestNetTwin`), whose
  ledger closes. The HTML panel's equations equal the whole circuit in
  kronspice to 1e-6 (`TestPanel`).
- **Real switching.** With MOSFET half-bridges on a 51 V bus, a kronspice
  transient gives 1007.5 V and 1015 W against 1011 V and 1023 W with sine
  drives. The HV drive's small share differs more: 29 against 45 W.
- **Frequency floor.** No tuning, search or feedback run may drive below
  33 kHz (`MinFreq`); the lowest used by the first machine is 92 kHz.
- **Declared, not measured:** oil ε_r 2.2, tan δ 1e-3, 8 kV/mm rated; wire
  ratings 35, 8 and 1 A; drive limits 500 and 1500 W; proximity effect as
  twice the skin-effect resistance; bridge resistance 20 mΩ.
- **Not in the drawing:** the capacitor across the load, the separate
  half-bridge per inner coil, and the parallel strands joined at the bottom.
- **Left out:** the work done on the coil when the gap moves, core or shield
  eddy currents, heating of the oil, and coupling to the Tesla secondary.
  Nothing has been built.

Netlists, KiCad schematics and results sheets are in [export/](export).

## Sources

- F. B. Vogdes, F. R. Elder, "Formulas for the amplification constant for
  three-element tubes," *Phys. Rev.* 24, 683, 1924.
- J. C. Maxwell, *Treatise*, Vol. II, Art. 701; E. B. Rosa, F. W. Grover,
  1912; F. W. Grover, *Inductance Calculations*, 1946.
- R. G. Medhurst, *Wireless Engineer*, 1947 (self-capacitance).
- F. E. Terman, *Radio Engineers' Handbook*, 1943 (skin effect).
