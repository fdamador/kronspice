# The Tesla ship

A craft whose centre column is a Tesla coil. The coil stands on three switched
quartz layers of capacitor plates that cover the whole underside, with a 20 kW
plasma globe and a primary at each end. Top globe lit: the flow E×B/μ₀ in the
column runs up. Bottom globe lit: it runs down. The crew sits in a shielded cabin.

![The ship](viz/ship_cutaway.png)

The design (user, December 2026) grew out of [pais_cavity](../pais_cavity), which
keeps the Pais patent's edge cavity and the earlier rod-and-coil sketches.

```
go run ./examples/tesla_ship                 # the design as it stands (-widefloor)
go run ./examples/tesla_ship -megavolt       # any study below by its flag
go test ./examples/tesla_ship
```

**What holds in every run:** the one-way flow is energy moving inside the ship. In
vacuum the force on the whole ship averages to zero, F = −dG/dt. The magnetic
charge q_m in the three-coil and megavolt studies is hypothetical (H2).

| Part | Status |
|---|---|
| Two globes, quartz layers over the whole underside | the current design |
| Two counter-turning floor plates as Tesla's unipolar dynamo | possible addition, in the report |
| Three phased coils charging the hull; spiral plates; the coil at a megavolt | studies beside the design |

The sections follow the order in which the design grew; later ones replace
earlier sizes.

## A Tesla transformer as the centre column (`-teslacol`)

![One cycle in the coil](viz/tesla_wave.gif)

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

## Primary and load interchangeable (`-teslaswap`)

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

## Its magnetic field, and the floor plates (`-teslafield`)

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

## Tuning with switched quartz layers (`-teslalayers`)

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

## A plasma ball as the load (`-plasmaball`)

![The globe warming up](viz/plasma_ball.gif)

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

## A plasma ball and a primary at each end (`-twoballs`)

![Changing over from up to down and back](viz/ship_changeover.gif)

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

## The quartz layers over the whole underside (`-widefloor`)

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

## Spiral floor plates, a study beside the design (`-spiralfloor`)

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

## The top floor plate as Tesla's unipolar dynamo, a study (`-platedynamo`)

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

## Three Tesla coils charging the hull, a study (`-threecoils`)

![Coils failing one after the other](viz/three_coils_fail.gif)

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

## The Tesla coil at a megavolt, a study (`-megavolt`)

![Building up to a megavolt](viz/megavolt_buildup.gif)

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
| `main.go` | one flag per study, and `-…-json` for the scripts in `viz/` |
| `charges.go` | the ship as q and q_m, and the Earth's and the Sun's fields (from `../pais_cavity`) |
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
| `viz/animations.py`, `viz/*.gif` | five animations from the simulations' output |

## Sources

- N. Tesla, U.S. Patent 593,138 (1897), quarter-wave secondary; "Notes on a
  Unipolar Dynamo", *The Electrical Engineer*, 1891.
- J. D. Jackson, *Classical Electrodynamics*, 3rd ed., §6.7: field momentum.
- Sources for each number are cited in the Go files beside it.
