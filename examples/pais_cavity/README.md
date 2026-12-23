# The Pais annular cavity (US 10,144,532 B2) as a Kron ring line

S. C. Pais's patent "Craft using an inertial mass reduction device" (U.S.
Navy, filed 2016, issued 2018) claims an annular resonant cavity between
two hull walls, filled with xenon, driven by microwave emitters, with the
outer wall charged, vibrating and rotated, to "create a local polarized
vacuum" and reduce the craft's inertial mass. This example puts that
cavity through a Kron circuit analysis and the energy ledger, beside the
same ring circuit at other scales: [ring_towers](../ring_towers) and
[double_hull](../double_hull). Register entry H18 (CLAUDE.md §1); the full
comparison is in `doc/pais-us10144532-comparison.md`.

```
go run ./examples/pais_cavity
go run ./examples/pais_cavity -dyon   # hypothetical: the ship as q and q_m
go test ./examples/pais_cavity
```

**Standard prediction beside the claim:** a closed cavity's fields exert
no net time-averaged force on the craft (momentum conservation), mass is
unchanged, and the only way to push is to emit momentum, at most P/c. The
gyroscope weight reduction the patent cites (Hayasaka & Takeuchi 1989) was
not reproduced by three groups.

## The construction

The annulus is a closed parallel-plate TEM line around the craft (Paul
§4.2): L′ = μ₀d/h, C′ = ε₀h/d, R′ = 2R_s/h with R_s the copper surface
resistance at the drive frequency. The patent gives no gap, height,
voltage or drive power, so the geometry is declared: R = 2 m (its example
radius), gap 5 cm, walls 0.5 m, 640 sections (40 per wavelength), ring
mode n = 16 at 381.315 MHz (inside its 300 MHz–300 GHz band), Z₀ = 37.7 Ω,
1 MW total drive. Emitters are current injections.

**Kron analysis.** Happ's two-level diakoptics with a single common bus
(`kron.TwoLevel`; Happ 1971 Ch. XII §4, Fig. 12.12): the ring is torn into
16 sectors, each hinged at the inner wall, joined by 16 link branches, so
the interconnection system has order 16 against 1,280 MNA unknowns. The
twin is the same netlist through kronspice's MNA AC analysis.

## Results

| Case (1 MW scaling) | Q | Stored | V_max | E_max | Energy in the emitter's quadrant |
|---|---|---|---|---|---|
| A. 4 emitters at 0/90/180/270°, in phase | 1.477×10⁴ | 6.167 J | 148.9 kV | 2.98 MV/m | 0.250 |
| B. top emitter only, same current, on resonance | 1.477×10⁴ | 0.385 J (62.5 kW in) | 37.2 kV | 0.74 MV/m | 0.250 |
| C. top emitter only, between modes n and n + 1 | 1.5×10⁴ | 1.1 µJ (0.18 W in) | 63 V | — | 0.250 |
| D. top only, walls 2000× copper's R_s | 7.4 | 3.3×10⁻⁷ J (107 W in) | 64 V | — | 0.817 |
| E. niobium walls, R_s = 20 nΩ (declared) | 3.76×10⁹ | 6.17 J for 3.93 W | — | — | — |

- **Twin and ledger.** Off resonance Kron and MNA agree to 3.3×10⁻¹⁰. On
  the Q ≈ 1.5×10⁴ resonance the system is ill-conditioned by about Q·n,
  so both are checked by backward error (8.4×10⁻¹⁴ and 2.4×10⁻¹⁴) and
  differ by 5.8×10⁻⁸. Input power equals wall loss to 2.5×10⁻¹⁰; Q equals
  ωL′/R′ to 2×10⁻³; the resonance follows the lumped-ladder dispersion
  sin x/x exactly.
- **Sectional steering does not work on a high-Q ring.** One wave decays
  over 1/α = 2Z₀/R′ ≈ 3.7 km and the ring is 12.6 m around, so energy fed
  into one section fills the ring evenly on or off resonance. Only a ring
  with single-digit Q keeps the energy near its emitter (case D), as the
  ring-tower runs found: synchronized drives move the antinodes, not
  which sector holds the energy.

**The patent's figures against physical ceilings:**

| Figure | Value | Limit |
|---|---|---|
| σ = 1 C/m² | E = σ/ε₀ = 1.13×10¹¹ V/m | Kilpatrick 1.91×10⁷ V/m at 381 MHz; Fowler–Nordheim emission 2.45×10¹⁵ A/m² drains the charge in 4.1×10⁻¹⁶ s; wall pressure 5.65×10¹⁰ Pa against copper's 2.1×10⁸ Pa; RF drive to reach it here 1.44×10¹⁵ W |
| σ = 50,000 C/m² | 5.65×10¹⁵ V/m | 4×10⁻³ of the Schwinger field 1.32×10¹⁸ V/m; pressure 1.41×10²⁰ Pa |
| 10²⁴ W/m² (rotation) | reproduced: σ²/ε₀·Rω = 1.77×10²⁴ W/m² | the magnitude of E×H beside a moving charged surface; it circulates (∇·S = 0), so no energy leaves |
| 10³³ W/m² (vibration) | needs R_v·ν = 8.85×10²¹ m/s | 3×10¹³ c |
| 30,000 rpm at R = 2 m | rim 6,283 m/s, (v/c)² = 4.4×10⁻¹⁰ | burst margin 3.34 against a T1000G carbon-fibre hoop (`spacetime.AnalyzeRotor`): flies apart |
| wall vibration 10⁹–10¹⁸ Hz | — | lattice vibrations end at the Debye frequency: Cu 7.1×10¹² Hz, Al 8.9×10¹² Hz |
| thrust | — | zero net time-averaged force on a closed cavity; beaming all 1 MW out gives P/c = 3.34 mN |

**Bench test (H18).** Weigh a sealed, microwave-driven, charged cavity on
a balance against a dummy load dissipating the same power; the standard
prediction is no weight change beyond P/c of any escaping radiation, with
every watt booked in and out as heat. Status: *untested*.

## The ship as an electric and a magnetic charge (`-dyon`, hypothetical)

`dyon.go` puts a strong magnet at the centre of the disc, holds the hull at
high voltage, and treats the whole ship as one particle of electric charge
q and magnetic charge q_m in the Lorentz law that follows from the
energy–momentum tensor (`em.LorentzTensor`):

```
(1/c) dT/dt = ⟨F Q̂⟩₀,₁ = ½(F Q̂ + Q̄ F†),   Q = q(1 − v/c) + I(q_m/c)(1 − v_m/c)
force  q(E + v×B) + q_m(B − v_m×E/c²)      power  q E·v + q_m B·v_m      (q_m in A·m)
```

**This is a hypothetical mode (H2), off by default.** No magnetic charge
has been observed. A real magnet has two equal and opposite poles, so its
net q_m is 0; the model counts the lower pole alone. The same coil with
both poles is the standard prediction beside every number. The law also
holds only for an **external** F, so the on-board magnet is kept apart
from the fields that act on the ship from outside.

Declared values (the patent gives no magnet, voltage or mass): disc 2 m
radius and 0.5 m thick, 10 t; hull at −1 MV, so q = −152.7 µC with
2.75 MV/m at the rim; 20 T at the centre of a 0.5 m bore, 0.4 m long, so
each pole is 5.002×10⁶ A·m (6.286 Wb) and q_m = −5.002×10⁶ A·m.

| Question | One pole counted (hypothetical) | Real magnet (standard) |
|---|---|---|
| Push from the ship's own magnet | 100 MN on q_m, 100 MN back on the windings, net 10⁻¹⁴ of either | 0 |
| Lift in the Earth's field (weight 98.07 kN) | 216.6 N from q_m, 0.015 N from q; hovering needs a 453× stronger pole | ≤ 4.7×10⁻⁵ N, and a torque ≤ 100 N·m |
| Hover height above an identical opposed magnet on the ground | 2.731 m | 2.219 m |
| Lift at 5 m above it | 16.0 kN | 3.84 kN |
| Stability there | rises back if pushed down (1.07×10⁵ N/m), slides off sideways (−5.4×10⁴ N/m) | unstable too (Earnshaw) |
| One 400 km orbit | up to 758 kW in or out, 1.34 GJ swing, net 2×10⁻¹⁵ of the swing | — |
| Current left in a superconducting ring after passing through | 327.1 kA (μ₀q_m/L = 327.6 kA for the full flux) | 0.7 A of a 21.8 kA peak (0 to numerical error) |

- **No self-propulsion.** The magnet at the centre, like the cavity's
  microwaves, is part of the ship. Its force on q_m and the reaction on its
  windings are both computed and cancel (`em.MomentumLedger`). Only a field
  with its source elsewhere pushes the ship, and that source takes the
  reaction.
- **No reduction of inertial mass.** The stored field energy (20.4 MJ
  magnet, 76 J hull, 0.9 MJ field of q_m) adds 2.4×10⁻¹⁰ kg.
- **The high voltage matters little.** At 1 MV, q gives 0.015 N in the
  Earth's field, 1.4×10⁴ times less than q_m.
- **Standard side effect.** Hull charge and magnet together hold
  2.1×10⁻⁵ J·s of angular momentum (Feynman's disc), which turns the ship
  at 10⁻⁹ rad/s if the magnet is switched off.
- **Bench test.** Tow the magnet through a closed superconducting ring
  (Cabrera 1982). A net q_m leaves the current μ₀q_m/L; a real magnet
  leaves none. kronspice solves the ring as a circuit: the item-7 power on
  q_m equals minus the power entering the circuit to 9×10⁻⁵ (the PWL
  source's interpolation), and the tug's work equals heat plus ½LI².

### Pushing the ship with an external E field (`thrust.go`)

![External E for a 1 g push up, down, left and right](viz/thrust_diagram.png)

The diagram takes both charges positive and the ship flying toward the
viewer. Each field is put back into `em.LorentzTensor` and returns the push
to 10⁻¹⁵. Part 7 of the `-dyon` run sweeps voltage and speed, with two
targets: holding the 10 t ship against the Sun at 1 AU (59.3 N) and 1 g
(98.07 kN).

| Force | Setting | E to hold against the Sun | E for 1 g | Force from the solar wind's E (≈ 2 mV/m) |
|---|---|---|---|---|
| qE (standard), along E | hull 1 MV | 3.9×10⁵ V/m | 6.4×10⁸ V/m | 3.1×10⁻⁷ N |
| | 10 MV (27.5 MV/m at the rim) | 3.9×10⁴ | 6.4×10⁷ | 3.1×10⁻⁶ |
| | 100 MV (275 MV/m at the rim) | 3.9×10³ | 6.4×10⁶ | 3.1×10⁻⁵ |
| −q_m v×E/c² (hypothetical), across v | 7.7 km/s | 1.4×10⁸ | 2.3×10¹¹ | 8.6×10⁻¹⁰ |
| | 30 km/s | 3.6×10⁷ | 5.9×10¹⁰ | 3.3×10⁻⁹ |
| | 300 km/s | 3.6×10⁶ | 5.9×10⁹ | 3.3×10⁻⁸ |
| | 0.1 c | 3.6×10⁴ | 5.9×10⁷ | 3.3×10⁻⁶ |

- The v×E term passes qE (at 1 MV) only above 2.74×10⁶ m/s, and it
  steers without changing the speed.
- The far larger hypothetical term is q_m B: 1 g needs 19.6 mT of external
  B, the Sun 11.9 µT. The solar wind's 5 nT gives 0.025 N.
- A 1 g push along the motion at 30 km/s draws 2.94 GW from whatever
  makes the outside field.

Limits: the ship is a point at the coil's centre (over the bore the ground
field averages 0.988 of its axis value at 2.73 m); the ground magnet, the
Earth's dipole and the towing speed are held fixed; q_m is assumed, and no
mechanism that would give a ship one is modelled.

## An electric rod in the middle of a toroidal coil (`-polecoil`)

User design (2026-12-22): a toroidal coil round a high-voltage rod, the coil's
B and the rod's E at one frequency and in phase, so that E×B never reverses.

![rod and toroid](viz/polecoil_diagram.png)

- **Direction.** The toroid's B circles the rod and stays inside the winding,
  strongest at its inner wall (B ∝ 1/r). The rod's E is radial, so E×B points
  up there and goes as sin²ωt. (An ordinary coil would not do it: its B lies in
  planes through the axis, as E does, so E×B only circles the rod.) The turns
  must leave gaps, or the metal screens the rod's E from the space inside; the
  model takes E unscreened.
- **Force.** ε0·E×B is field momentum. The force on all charges and currents
  is −dG/dt less the momentum radiated, G = ε0∫E×B dV. For the declared pole
  (1 m, 18 µC, about 1 MV), winding (0.1 T at its inner wall) and 10 kHz, G peaks at
  1.58×10⁻⁷ N·s and the force swings ±0.0050 N at 20 kHz with mean zero. The
  Lorentz forces on pole + hull and on the winding, computed separately, equal
  ωG to 4×10⁻⁴ (test).
- **What is left** on average is the recoil of radiated waves: 0.11 of P/c at
  200 MHz, 10⁻⁸ of it at 10 kHz. The currents are prescribed, not solved.
- **With a conducting gas in the winding** (standard: a plasma thruster), a
  radial current I_r in phase with B is pushed one way in both half cycles,
  9.2 N per kA here, and the ship the other way. Lifting 10 t needs 1.07×10⁷ A
  at this field, with the coil reversed so the gas goes down.

## The inverse: a magnetic rod with capacitor plates round it (`-magrod`)

User design (2026-12-22): B runs up and down a centre rod, with capacitor
plates at its middle and bottom.

![magnetic rod and plates](viz/magrod_diagram.png)

- **Flat plates:** E and B both lie in planes through the axis, so E×B only
  circles the rod at any timing.
- **Plates on edge round the lower half:** E circles the rod in the gaps and B
  comes in sideways, so the mean E×B there is ½·E·B_ρ·cos(phase)/μ0: always up
  in step, zero a quarter cycle apart, always down in antiphase
  (3.8×10⁸ W/m² for 0.1 T in the rod and 1 MV/m; B_ρ from two point poles).
- The plates' E has no curl, so round the ring the upward E×B in the gaps is
  cancelled by the downward part between the pairs (test). The E induced by the
  rod's own flux is a quarter cycle from B and averages to zero. The mean force
  on the ship is again zero in vacuum apart from radiation recoil.

## A force on the ship that is only up (`-gaspush`)

![one-way force](viz/gaspush_diagram.png)

In vacuum F = −dG/dt, so a force that never reverses would need the field's
momentum to fall for ever; no waveform does that. The gap's only current there
is the displacement current, a quarter cycle from B. A conducting gas carries
J = σE in step with E and B, so its push goes as sin²ωt and never reverses.
With one drive reversed the gas goes down and the ship up: 0 to 18.3 N per kA
in the toroid (mean 9.2 N), 0 to 0.76 N in the six plate gaps (B at the gaps'
centre). Holding 10 t on sea-level air drawn through the hull's area takes at
least 5.5 MW of jet power (actuator disc); on carried gas at 10 km/s, 490 MW
and 9.8 kg/s; by light alone, 29 TW. Making and heating the plasma is not
included.

## Pushing on the planets' and the Sun's fields, no gas (`-fieldpush`)

![push on outside fields](viz/fieldpush_diagram.png)

Those fields are steady, so an oscillating drive averages to zero against them
and the drive must be steady. A steady ship then feels only
q(E + v×B) + ∇(m·B). The toroid keeps its field inside, so it gets 0; the
0.1 T rod gets 7×10⁻⁸ N over Earth's pole. A wire inside the ship whose current
also returns inside is a closed loop: its pushes cancel in a uniform field and
only the gradient is left (about 4×10⁻⁶ N at 20 kA). If the current leaves
at the column's ends and returns through the plasma already in space, the force
is I·L×B: with a 5 m column at 20,000 A, 3 N in low Earth orbit, 42 N close to
Jupiter, and in the Sun's field 0.036 N at 0.1 AU and 0.0005 N at 1 AU; the
hull at 1 MV gets 3×10⁻⁷ N from the solar wind's E = −v×B (2 mV/m). TSS-1R drew
about 1 A from the plasma (`examples/tether`), which gives 0.00015 N here.
The force is square to the current, so an upright column pushes the ship sideways
and never lifts it; lift needs a level east–west current across the equator's
northward B (the ship on its side, or contacts at its rim).
The ship weighs 98,000 N. Field values are typical ones, declared in
`fieldpush.go`.

## The domed craft matched to the two designs

![craft layout](viz/craft_layout.png)

From a cutaway the user supplied (not kept here): a centre column, a ring coil
and a floor of stacked wedge plates. With the ring wound round the axis and the
plates flat, E×B only circles the column. Rewinding the ring as a toroid with
the column at high voltage, or standing the floor plates on edge, gives the
upward E×B of the sections above; the mean force in vacuum stays zero.

With the charge outside instead (`viz/outside_charge.py`):

![charge outside](viz/outside_charge.png)

- On the hull's skin with the toroid inside, E is only outside and B only
  inside, so E×B = 0. With the toroid round the outside, the hull is the rod:
  E×B is up all round and the cabin has no field, but the mean force in vacuum
  is still zero.
- On a separate body the repulsion kq₁q₂/r² is a real one-way push with its
  reaction on that body: 2.1 N for 153 µC each at 10 m (point charges); 10 t
  needs 33 mC each, 216 MV on the hull.

One rod for both jobs (`viz/current_rod.py`): charged, and carrying a current
from top to bottom that returns in the hull.

![current rod](viz/current_rod.png)

- Its own B circles it, so no toroid is needed. E×B is up for a negative rod
  with the current down, or a positive rod with it up.
- B equals the toroid's for the same amperes (57 mT at 0.35 m for 100 kA), but
  one rod must carry them all.
- With 1 MV to the hull and 20 kA, V·I = 20 GW flows up between rod and hull.
  The field momentum is V·I·L/c² = 1.1×10⁻⁶ N·s (5 m): one kick at switch-on,
  undone at switch-off, no steady force.

## A Tesla transformer as the centre column (`-teslacol`)

![Tesla column](viz/teslacol_diagram.png)

The secondary (1000 turns, 0.25 m radius, 5 m, Q 200, declared) stands on the
floor's plates: every second plate on the coil, the others on the hull (24
plates, 10.2 nF, 158 Ω against the coil's 19.1 kΩ). kronspice solves it as a
100-section ladder at its 98.6 kHz resonance, 1 MV peak.

- Open top: V and I are a quarter cycle apart, so the upward flow V·I half way
  up swings ±13.1 MW with a mean of 0.018 MW (the winding's loss).
- Top loaded with the natural impedance: V and I in step, flow 0 to 52 MW, mean
  26 MW, never reversed. The whole winding, foot included, is then at 1 MV.
- The plates carry the 52 A back to the hull at 8.3 kV; between flat plates E×B
  runs sideways, so they add no upward part.
- The force on the ship is −dG/dt: ±0.6 mN open, ±1.1 mN loaded, mean zero.
- Left out: the top terminal's capacitance, end effects, coupling to the primary.

Where the load goes, with a metal cabin floor and a sleeve round the column
shielding the crew:

![where the load goes](viz/teslacol_load.png)

- Load at the bottom beside the primary (1 kΩ, 1.38 MW): it takes its power
  straight from the primary; the column above still reverses, mean 0.018 MW.
- Load at the bottom, fed from the top: the mirror image, always down, −26 MW.
- Voltage high at the top and current high at the bottom is the standing wave,
  so it reverses; in step means equal voltage all along. A top load of 10·Z0 is
  between: 104 kV at the foot, 1 MV at the top, 52 A to 5 A, −10.6 to 15.9 MW,
  mean 2.6 MW up.
- The runs leave the sleeve out. At 0.6 m radius it limits a smooth 0.25 m
  column in air (3 MV/m) to 3·10⁶·a·ln(b/a) ≈ 660 kV.

### Primary and load interchangeable (`-teslaswap`)

![swap](viz/teslaswap_diagram.png)

E×B runs from the primary to the load, so both trade places: each end has a
two-way converter that drives the column or absorbs its wave and returns the
power to a DC bus. The cabin has a metal deck and a 0.75 m sleeve; the winding
is denser inside it (290 against 200 turns/m) so the natural impedance stays
19.06 kΩ and nothing reflects. kronspice transient at 67.8 kHz, 1 MV:

- load at the top: flow 0 to +53 MW, mean +26.2 MW; at the bottom: 0 to −52 MW,
  mean −26.1 MW; reversed within a cycle, peak voltage 1,009 kV;
- 26.25 MW in at one end, 26.02 MW back at the other, 0.21 MW lost in the
  winding (books to 9e-4; converter losses left out);
- the field at the winding in the sleeve is 3.6 MV/m: vacuum or an insulating gas;
- force on the ship −dG/dt: a kick of 2.9×10⁻⁹ N·s at the swap, mean zero.

### Its magnetic field, and the floor plates (`-teslafield`)

![magnetic field](viz/teslafield_magnetic.png)

The magnetic field is made by the current in the Tesla coil's own wire.
Going round the turns gives 13.2 mT along the axis (0.21 mT coming back
outside); climbing the column gives a field circling it, B = μ₀I/(2πr),
42 µT at the wire. Only the circling part makes E×B point up. The returning
axial field also turns E×B round the column, 5 times the upward part at the
wire and 20 times at 1 m, so the power spirals up. Biot–Savart over the 1000
turns gives 20.59 µT circling at 0.5 m against 20.58 µT for a straight wire.

![plates](viz/teslafield_plates.png)

The plates' field (12.1 kV, 0.605 MV/m) stays in their gaps: 0.55 % of the
column's strongest field level with the coil's foot, 0.03 % at 1.25 m. It
adds nothing to the net upward flow, which is the current times the
column-to-hull voltage at each height, and moves ±0.32 MW sideways in and
out of the gaps, mean 0, against 26 MW up. Laplace's equation on a 10 mm
grid. Report: `tesla_column_report.pdf`.

### Tuning with switched quartz layers (`-teslalayers`)

![spectrum](viz/teslalayers_diagram.png)

Three quartz layers of different values (1 m² × 10 mm, 2 m² × 24.3 mm,
3 m² × 50 mm: 3.98, 3.28, 2.39 nF; declared) side by side between the coil's
foot and the hull, cut into 13 switched segments S-4…S-16. kronspice AC sweeps:

- open top: peaks at 68, 204, 339, 474 kHz (odd quarter waves); the switches move
  the first from 68.35 kHz (all) to 80.03 kHz (S-15 alone), as
  Z₀cot θ + 1/(ωC) = 0 gives; the peak is about 0.35 kHz wide;
- matched load at the top: no peak, so nothing to tune (0.995 to 0.997 V/V);
- less capacitance means more voltage on it: 12.7 kV with all, 279 kV on S-15;
- AT-cut crystal instead of fused quartz: the middle layer's own resonance splits
  the peak in two (declared crystal Q 10⁴);
- the coil's own frequency drifting: 1 % cuts the step-up from 211 to about 60 if
  nothing is done; a primary that follows the coil keeps 222 to 253 from −8 to
  +4 %; reswitching alone keeps 211 to 260 from −1 to +4 % but only 58 to 235
  further down, where the steps are coarser than the peak.

### A plasma ball as the load (`-plasmaball`)

![plasma ball](viz/plasmaball_diagram.png)

Argon at 1 atm, 20 cm across, in a bulb at the top, heated through one coil round
it (168 turns, 13 cm radius, 0.99 nF in parallel) that makes it look like the
column's 19.06 kΩ. Conductivity from Saha's equation and electron collisions
(7.0 kS/m at 15,000 K; about 6.6 in deVoto, Stanford SUIAA 217, 1965), the coil's
coupling from the sphere's polarizability, temperature from absorbed less lost
power. Ball size, gas gap, coil Q and light loss (2×10⁸ W/m³ at 10,000 K) are declared.

- **E×B stays up** once lit: 0 to 40 kW at the deck, mean 19.9 kW at 27.6 kV; the
  reflected wave is at most 2.7 % through ±40 % changes of the wall loss, with no
  control. The light loss rises so steeply with temperature that the ball holds
  its own temperature (8,110 to 8,234 K) and with it its resistance (277 to 287 Ω).
- Warming up from 6,500 K takes about 30 ms, during which part of the wave
  reflects and the flow reverses for part of each cycle.
- Below 6,013 K the ball goes out; heating it there takes at least 3.2 kJ. The lit
  ball survives a 69 ms interruption.
- Wired straight to the top it is a short circuit (< 0.01 Ω): −35 to +36 kW, mean 0.3.
- Five times more or less light changes the design (145 to 182 turns, 7,657 to
  8,764 K), not the result.

The ball is one uniform temperature and does not move or change size; the coil's
field is taken as uniform over it. Its power leaves as heat and light.

### A plasma ball and a primary at each end (`-twoballs`)

![up and down](viz/ship_updown.png)

![cutaway](viz/ship_cutaway.png)

One ball lit at a time chooses the direction; a change-over switch at each end of
the coil connects its ball or its primary (switches and the 20 kW igniter declared).
On the three quartz layers:

- up (top ball, bottom primary) 0 to +39.9 kW, mean +19.9; down (bottom ball, top
  primary) 0 to −39.8 kW, mean −19.9;
- change-over to a cold ball: igniter 169 ms to 6,500 K, one-way flow after 198 ms;
  back to one that has been off 0.5 s (3,070 K): 45 and 64 ms;
- load shared, 10 kW each, primary at the foot: 10.0 kW up the column, coil at
  19.5 kV; the foot's share never climbs it. The 20 kW balls at that voltage stay
  lit but share 11.6 to 7.5 kW;
- all of the load at the foot, top open: the coil is at its quarter wave, 254 Ω against
  19 kΩ, and shorts the ball, which goes out; flow ±35 kW, mean 0.1 kW.

The shared case is solved from each ball's own table and equals kronspice's
solution of the whole circuit (test, 1e-6). At 20 kW: 27.6 kV, 1.45 A, 53 kV/m at the
winding, 101 kV/m in the sleeve. The cutaway follows the user's craft drawing, which
at a 5 m coil gives a floor about 12 m across; the calculation's hull is 4 m.
The mean force on the ship stays zero in vacuum.

### The quartz layers over the whole underside (`-widefloor`)

![tuning before and after](viz/ship_tuning.png)

Each layer now covers the floor (5.9 m radius, 109 m²) instead of 1, 2 and 3 m² round
the foot; thicknesses, switches and their shares are unchanged. The hull becomes the
cutaway's (6 m floor radius, 4.9 m mean, declared), with 415 turns below the deck to
keep 19.06 kΩ. The cutaway, circuit and report show this version.

- 436 + 179 + 87 = 702 nF (was 9.65 nF); 20.3 t of fused quartz at these thicknesses;
- up +19.96 kW, down −19.89 kW mean; change-over 169 ms of igniter as before; 4.3 V on
  the plates with a ball lit;
- quarter wave 75.68 kHz (hull); the switches move the open-top resonance by 0.5 %
  (75.69 to 76.09 kHz; was 17 %, 68.35 to 80.03 kHz). A 0.45 m² piece of the bottom
  layer on its own switch would equal the old S-15;
- the mean force in vacuum stays zero, and the field stays between the plates.

### Spiral floor plates, a study beside the design (`-spiralfloor`)

Can the winding's magnetic field and that of the plates' current act on each
other (user question, 2026-12-23)? The flat plates' current is radial, so its
field circles the column at right angles to the winding's, and the two have no
mutual inductance. Cutting the three upper plates into spiral arms sends their
current round the axis as well. `spiralfloor.go` treats all that circles the
axis (winding, bottom ball's coil, arms, solid metal) as coaxial rings with
Maxwell's mutual inductances and the plates as radial lines joined by the
quartz; the same arrangement as one kronspice circuit with a K element for
every pair agrees to 1e-5, and metal rings reproduce the mirror image of a loop.

- Three turns in each arm: the coil puts 0.52 V on the top plate's arms going
  up (2.3 V going down, mostly from the bottom ball's coil 1 m above them), and
  the arms put 0.45 V on the coil, which carries 27.6 kV. The plates go from
  4.34 V to 2.54 V with the twist the coil's way and 3.42 V against it.
- The flow stays at +19.96 and −19.89 kW for either twist, and the open-top
  resonance moves by less than 0.01 %.
- From about 10 turns the arms' own inductance takes over: 17 V on the plates,
  and near 20 turns it resonates with the quartz (about 120 V, where the result
  still depends on the grid by 10 %).
- With the winding's foot 0.3 m above the hull skin, the voltages are about four
  times as large and the flow is still the same.
- Tilting the plates instead sends the displacement current round by at most
  5×10⁻⁴ (top layer) to 3×10⁻³ of a turn at 45°.
- Circling currents in the flat plates lose 0.5 mW going up and 31 mW going
  down; the rest of the hull, mostly the sleeve, 0.87 W. Slits would save nothing
  worth having, because the hull skin under them carries the current instead.

Left out: eddies inside an arm, capacitance between the arms of one plate, and
the primaries' own field (their turns are not set). Plates and hull are taken as
copper.

![Spiral plates](viz/spiral_floor.png)

### The top floor plate as Tesla's unipolar dynamo, a study (`-platedynamo`)

Tesla's "Notes on a Unipolar Dynamo" (*The Electrical Engineer*, 2 Sept. 1891,
pp. 258–260, Fig. 4) cuts the disc into spirals, so the current it generates
strengthens the field and the machine excites itself when it turns the right
way. `platedynamo.go` turns the top floor plate like that. Current leaves
through a contact at the rim and returns through the hull skin to the shaft.
The loop is a series dynamo, L·dI/dt = (ωK − R)I + e, with shaft torque K·I².

| 5 mm aluminium, 11.8 m across, 1.5 t | |
|---|---|
| best spiral | 0.72 turn, arms bending the way the plate turns |
| starts itself above | 240 rpm, rim 148 m/s |
| arms bending back, or turned the other way | never |
| two plates turning opposite ways, joined at the rims | 89 rpm, rim 55 m/s |
| 20 kW on the shaft, at the starting speed | 33.6 kA steady; 2.7 mT at the coil's foot, 0.87 mT at the deck |
| the coil's own axial field | 0.30 mT peak at 75.7 kHz |
| sea-level air drag at that speed | 278 kW, so the plate needs a vacuum housing |

The steady field above the plate has no part circling the column, so the mean
upward E×B is unchanged. Crossed with the coil's alternating E it only swings
power round the column, mean zero. All the shaft power ends as heat in the loop.
A single plate's torque (796 N·m) turns the ship the other way; the pair cancels
it. Earth's field gives only 22 mV to start on, less than carbon brushes drop,
so the contacts are taken as liquid metal.

How it could fit the ship (in `plasma_ship_report.pdf` as a possible addition,
not part of the design; `viz/dynamo_fit.py`): the two-plate form above the top
quartz layer. Its loop closes through the plates; a single plate returning
through the hull would bridge the quartz (1.04 Ω at 75.7 kHz against the layers'
3 Ω). With 20 kW it carries 31.8 kA and makes 3.8 mT at the coil's foot and
1.2 mT at the deck (above the 0.5 mT pacemaker limit), weighs 3.0 t, loses 35 kW
to sea-level air and stores 2.26 MJ. Earth's field turns its moment with up to
63 N·m and pulls it with 3e-5 N: steering, not lift.

Checked: K against Biot–Savart over 24 real arms (within 1 %); the start from
rest as a kronspice machine element against a Runge–Kutta integration (current
within 0.1 %, books 2e-8); 120 against 300 cells. Declared by Claude, not part of the design:
5 mm aluminium, 1 µΩ contacts, 20 kW, a nonmagnetic hull. Left out: skin
currents of the hull, bending of the arms and heating.

![Plate dynamo](viz/plate_dynamo.png)

### Three Tesla coils charging the hull, a study (`-threecoils`)

Three copies of the column, 2.5 m from the axis and 120° apart in phase, each
with its own rectifier, charge the hull to a steady voltage; the charge q and
the assumed magnetic charge q_m (hypothetical, H2) are then pushed by the
Earth's and Sun's fields. The report and the one-column design are unchanged.

| 20 kW shared by the coils | |
|---|---|
| resonance, three at 120° | 91.94 kHz (one coil alone 96.88, three in step 106.06) |
| voltage at each top | 283 kV; 1 MV would take 250 kW |
| hull, 10 MΩ leak: all three | −187 kV |
| one coil lost, nothing changed | −159 kV |
| the two left shifted to 180° | −172 kV |
| one coil left | −111 kV |
| hull in sea-level air | −275 kV, q = 0.152 mC; 0.1 W of leakage; halves in 5 min with all coils off |
| 20 kW holds in low orbit | 41 kV negative, 3.3 kV positive |
| 20 kW holds in the solar wind | 821 kV negative, 42 kV positive |
| Earth's fair-weather field on q | 0.015 N up |
| Earth's magnetic field on q_m = 6.29 Wb | 217 N up at 60° dip, 300 N at the pole, none at the equator |
| Sun's fields at 1 AU | 0.3 µN on q, 0.025 N on q_m |
| weight of 10 t | 98,067 N: q = 981 C at 100 V/m, or q_m = 2,846 Wb at 60° dip |

The coils couple by 10 %, far more than the 0.5 % width of the resonance, so
only their natural modes build up. Three at 120° is one; with two left it is
180°, at the same frequency, not 90°. Two at 90° is best only with globes as
matched loads, where three phases give a constant 20 kW upward E×B, two at 90°
18 to 22 kW and two at 180° 0 to 40 kW. Without rectifiers the hull gains no
charge, and with them only because the opposite charge leaves through an
emitter. The quartz layers block steady current, so a 10 kΩ path round them is
needed. Near the ground the charge is pulled down by its image; the
fair-weather field wins above 58 m. Smooth air limits this hull to 6 mC at
10.9 MV, which that field lifts with 0.6 N.

Checked: the solver against the same circuit in kronspice (tops within 1 %,
hull 0.1 %); stages without load against the modes' theory (1, √7/3, 1, 2/3);
energy books 4e-6; the plasma sheath against Langmuir and Blodgett. Declared by
Claude: positions, 20 kW, leak, rectifiers, 10 kΩ, plasma values. Left out: the
emitters' own voltage, corona, and the magnetic coupling of the coils (0.05 %).

![Three coils](viz/three_coils.png)

### The Tesla coil at a megavolt, a study (`-megavolt`)

What the column of `-widefloor` needs to reach 1 MV and more at its top (user,
2026-12-23). The report and the design are unchanged. With the globe off the
column stores its wave, V² = 8PQZ0/π; with the matched globe lit, V² = 2PZ0.

| | |
|---|---|
| 20 kW, globe lit / globe off | 27.6 kV / 441 kV |
| 1 MV, globe off, Q 200 | 103 kW, 52 A at the foot (410 kW for 2 MV) |
| the same with the copper's own Q, about 530 | 39 kW |
| primary (4 turns, 0.95 m, 18.7 µH) | 67 A peak, 3.1 kV through 0.24 µF |
| build-up at that primary current | 63 % in 0.85 ms, 95 % in 2.5 ms |
| 1 MV with the matched globe lit | 26 MW in the globe |
| 1 MV with a globe that takes only 20 kW | flow −9.3 to +9.4 MW: no longer one-way |
| winding to the 0.75 m sleeve, plain air | sparks at 412 kV |
| top cap in the 0.78 m dome, plain air | sparks at 585 kV |
| sleeve and dome sealed with dry air at 10 bar | 2.1 MV and 2.9 MV; about 50 kg of air |
| hull at 1 MV | 0.55 mC, 0.28 MV/m at the rim; sea-level air holds 10.9 MV, 1 MV glows above 18 km |
| fair-weather lift at 1 MV | 0.055 N of 98,067 N |
| space at 1 MV | solar wind takes 30 kW from a negative hull, 7.1 MW from a positive one; low orbit megawatts |
| three coils | 264 kW holds the hull at 1 MV; 5 m coils do not fit under the cabin of the drawn hull |

The idle top primary would spark at 1 MV if it stayed grounded in the sleeve,
and the globe's tank has to be cut off the hull. The rectifier blocks 2 MV.

Checked: the circuit against the quarter-wave formulas (power 0.5 %) and the
build-up against 1 − e^(−πft/Q) (3 % of the top); books 2e-4. Declared by
Claude: Q 200, the primary, 2.4 mm wire, breakdown at 3 MV/m in air and
15 MV/m at 10 bar, field doubled at the wires, the cap. Left out: end fields of
the sleeve, cooling, the converter.

![Megavolt](viz/megavolt.png)

## Files

| File | What it holds |
|---|---|
| `main.go` | the ring line, Happ two-level solve, MNA twin netlist, backward-error residual, the limits |
| `main_test.go` | Kron vs MNA on and off resonance; resonance, Q, ledger and localization; the patent figures |
| `dyon.go`, `dyon_test.go` | the ship as q and q_m, its magnet, Earth, ground magnet, orbit and ring test, with checks (`run_output_dyon.txt`) |
| `thrust.go`, `thrust_test.go` | external E for a push (`-thrust` prints the diagram's data), sweep over voltage and speed |
| `viz/thrust_diagram.py`, `.svg`, `.png`, `thrust.json` | the 1 g push diagram |
| `polecoil.go`, `polecoil_test.go`, `viz/polecoil_diagram.*` | charged pole with a coil round it: E×B, momentum balance, radiation (`run_output_polecoil.txt`) |
| `magrod.go`, `magrod_test.go`, `viz/magrod_diagram.*` | the inverse: magnetic rod and plates, E×B against timing (`run_output_magrod.txt`) |
| `gaspush.go`, `gaspush_test.go`, `viz/gaspush_diagram.*` | one-way force of both designs on a conducting gas, hover power (`run_output_gaspush.txt`) |
| `fieldpush.go`, `fieldpush_test.go`, `viz/fieldpush_diagram.*` | steady push on planetary and solar fields without gas (`run_output_fieldpush.txt`) |
| `teslacol.go`, `teslacol_test.go`, `viz/teslacol_diagram.*`, `viz/teslacol_load.*` | Tesla transformer as the column on the floor plates, open and loaded top (`run_output_teslacol.txt`) |
| `teslaswap.go`, `teslaswap_test.go`, `viz/teslaswap_diagram.*` | primary and load interchangeable, cabin shielded (`run_output_teslaswap.txt`) |
| `teslafield.go`, `teslafield_test.go`, `viz/teslafield_diagram.py` | the column's magnetic field and the floor plates' electric field (`run_output_teslafield.txt`) |
| `teslalayers.go`, `teslalayers_test.go`, `viz/teslalayers_diagram.*` | three switched quartz layers: frequency spectrum and tuning while running (`run_output_teslalayers.txt`) |
| `plasmaball.go`, `plasmaball_test.go`, `viz/plasmaball_diagram.*` | a 20 kW argon plasma ball as the load at the top (`run_output_plasmaball.txt`) |
| `twoballs.go`, `twoballs_test.go`, `viz/ship_cutaway.py`, `viz/ship_*.png` | a ball and a primary at each end: up, down, change-over, shared load; cutaway and circuit (`run_output_twoballs.txt`) |
| `widefloor.go`, `widefloor_test.go`, `viz/ship_tuning.*` | the layers over the whole underside (`run_output_widefloor.txt`) |
| `spiralfloor.go`, `spiralfloor_test.go`, `viz/spiral_floor.*` | floor plates cut into spiral arms, a study only (`run_output_spiralfloor.txt`) |
| `platedynamo.go`, `platedynamo_test.go`, `viz/plate_dynamo.*`, `viz/dynamo_fit.*` | top floor plate turned as Tesla's unipolar dynamo, a possible addition (`run_output_platedynamo.txt`) |
| `threecoils.go`, `threecoils_test.go`, `viz/three_coils.*` | three phased coils charging the hull, coils failing, push of the Earth's and Sun's fields (`run_output_threecoils.txt`) |
| `megavolt.go`, `megavolt_test.go`, `viz/megavolt.*` | the Tesla coil at 1 MV and more: power, primary, build-up, breakdown (`run_output_megavolt.txt`) |
| `plasma_ship_report.pdf`, `viz/make_ship_report.py` | report on the whole two-globe design |
| `tesla_column_report.pdf`, `viz/make_tesla_report.py` | report on the Tesla-column design |
| `viz/craft_layout.*`, `viz/outside_charge.*`, `viz/current_rod.*` | the domed craft matched to both designs (field directions only) |
| `export_test.go` | netlist, KiCad schematic and results sheet for case A and the two ring tests in `export/` |
| `run_output.txt` | the run above |

## Sources

- S. C. Pais, "Craft using an inertial mass reduction device," U.S. Patent
  10,144,532 B2 (2018).
- H. H. Happ, *Diakoptics and Networks*, Academic Press, 1971, Ch. XII §4
  (`reference/`).
- C. R. Paul, *Analysis of Multiconductor Transmission Lines*, 2nd ed.,
  §4.2 — parallel-plate line parameters.
- R. G. Forbes, *J. Vac. Sci. Technol. B* 26, 788 (2008), eq. 1 —
  Fowler–Nordheim emission; W. D. Kilpatrick, *Rev. Sci. Instrum.* 28,
  824 (1957), with T. J. Boyd's 1982 fit; C. Kittel, *Introduction to Solid
  State Physics*, 8th ed., Table 5.1 — Debye temperatures.
- H. Hayasaka, S. Takeuchi, *Phys. Rev. Lett.* 63, 2701 (1989); not
  reproduced by J. E. Faller et al., *PRL* 64, 825 (1990), T. J. Quinn,
  A. Picard, *Nature* 343, 732 (1990), and J. M. Nitschke, P. A. Wilmarth,
  *PRL* 64, 2115 (1990).
- P. Joot, *Geometric Algebra for Electrical Engineers*, v0.3.6.4, Ch. 3 —
  energy–momentum tensor and Lorentz force; J. D. Jackson, *Classical
  Electrodynamics*, 3rd ed., §5.9, §6.11 — pole model, magnetic charge.
- M. G. Kivelson, C. T. Russell (eds.), *Introduction to Space Physics*,
  Cambridge, 1995, Ch. 4 — typical solar wind at 1 AU (about 400 km/s, a few nT;
  E = −v×B follows).
- B. Cabrera, *Phys. Rev. Lett.* 48, 1378 (1982) — superconducting-ring
  search for magnetic charge; R. P. Feynman, *Lectures*, Vol. II, §17-4,
  §27-6 — angular momentum of static fields.
