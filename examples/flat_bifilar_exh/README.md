# A 10 m flat bifilar coil: where the energy is, and which way E×H points

The whole study as a [PDF report](flat_bifilar_exh_report.pdf).

A flat (pancake) Tesla bifilar coil, 10 m across, wound with 10 AWG wire and
spaced for high voltage. The example follows its electromagnetic energy
between the centre and the rim: first under AC against frequency, then under
high-voltage one-sign pulses, then under an arbitrary signal generator that
aims E×H outward. It also shows the standing wave, asks whether the field can
carry the coil's weight, and designs a coil of thick tube that floats over a
plate.

![standing and travelling wave](viz/standing_wave_3d.gif)

**Results** (driven at the centre, 3 m above a ground plane):

- **The magnetic energy moves outward just below the first resonance.** Half
  of it lies inside 2.60 m at 1 kHz. That radius passes the middle of the
  winding (2.77 m) at **14.4 kHz**, reads 2.95 m at the 20.0 kHz resonance
  and peaks at 3.81 m at 48.7 kHz. An ordinary spiral of the same wire does
  it at 46.5 kHz.
- **The crossing depends on the height above ground**: 14.4 kHz at 3 m,
  20.0 kHz at 10 m, and none at 1 m, where the magnetic half already lies
  outside at low frequency.
- **All energy together does the opposite.** Far below resonance the open
  coil is a charged plate with its energy at the rim (half beyond 4.71 m).
  Resonance pulls the half radius in to 3.39 m.
- **An open coil holds a standing wave.** At resonance E×H swings out and in,
  and 97 % of what goes out comes back. With 17.4 kΩ at the rim the wave
  travels and 3 % comes back.
- **A shaped signal sends E×H one way (Step 3).** It moves 43 % of what the
  generator offers outward with 0.03 % coming back. A resonant sine burst
  manages 0.4 %.
- **The largest outward flow** with a matched load on the 50 Ω source is
  371 kW, at 183 kHz with 61 Ω at the rim. That is not the coil's ceiling. A
  voltage raised smoothly to 210 kV and held sends 11 MW steadily outward at
  the wire's 55 A.
- **Neither can match gravity.** The wire weighs 725 N. The outward flow is
  symmetric about the axis, so its push cancels, and at 371 kW its whole
  momentum rate is only 1.2 mN. The one real lift is repulsion from a metal plate below,
  and at the 55 A this wire can carry it reaches 7 % of the weight.
- **Thick tube over a plate does float:** 3.2 t, 0.25 m up, on 2,436 A at
  50 Hz and 427 kW of heat.
- **No plate is needed.** Over a second bifilar coil on the ground, with
  opposed direct current, the original 10 AWG coil floats 0.3 m up at its own
  55 A. Sideways it needs guides.
- **DC in one coil and AC in the other does not lift.** The force flips every half
  cycle, whichever coil gets the AC. Use DC in both, or AC in both.
- **Twelve DC pairs round an AC pair all push up.** The ring carries itself
  steadily while the centre's push pulses; the lift is not from E×H. With 20 × 3
  mm tube in the ring the craft carries 1,000 kg on 816 kW, and feedback on
  the ground currents holds it in place through take-off and landing, with the
  load off centre too.

![E×H round the coil at three frequencies](viz/exh_maps.png)

```
go run ./examples/flat_bifilar_exh          # about a minute and a half
go run ./examples/flat_bifilar_exh -part lift    # or wave, awg, pair, acdc, cluster, thick, steer, flight: one part alone
go test ./examples/flat_bifilar_exh
go run ./examples/flat_bifilar_exh -data examples/flat_bifilar_exh/viz/data -frames DIR
python examples/flat_bifilar_exh/viz/plot.py DIR      # figures and the first two GIFs
python examples/flat_bifilar_exh/viz/plot3d.py        # standing wave, Step 3 and lift, with the 3D GIFs
```

## The coil

![the coil](viz/coil.png)

| | Value | Chosen by |
|---|---|---|
| Diameter | 10 m | user |
| Wire | 10 AWG bare copper, 2.588 mm, 1,569 m, 74.0 kg | user |
| Turns | 90: two strands of 45 in series (US 512,340) | from the pitch |
| Radius of the turns | 0.55 to 5.00 m | declared |
| Pitch between neighbouring wires | 50 mm | voltage, below |
| Height above a perfect ground plane | 3 m | declared |
| Source | 50 Ω, between ground and one end; far end open | declared |
| Inductance | 32.8 mH | computed |
| Resistance | 5.0 Ω at DC, 8.4 Ω at 20 kHz | computed |

**High voltage.** Neighbouring wires belong to different strands and sit
about half the coil's voltage apart, so the spacing sets the rating. The
limit used is corona: the field at the wire surface reaching Peek's 4.96
MV/m (surface factor 0.9).

| Pitch | Turns | First resonance | Free end at corona onset | Between strands |
|---|---|---|---|---|
| 12.5 mm | 356 | 2.03 kHz | 45 kV peak | 22 kV |
| 25 mm | 178 | 6.60 kHz | 60 kV | 31 kV |
| **50 mm** | **90** | **20.0 kHz** | **70 kV** | **36 kV** |
| 100 mm | 46 | 56.3 kHz | 71 kV | 38 kV |
| 200 mm | 22 | 146 kHz | 69 kV | 38 kV |

Beyond 50 mm the bare wire's own radius is the limit and more room buys
nothing. Going past 70 kV takes a thicker conductor, thick insulation or oil,
and a smooth terminal on the free end.

## Method

Every turn is a ring with one charge and one current. The inductances are
Maxwell's coaxial circles, the capacitances the inverse of the full matrix of
ring potentials, both with ground images. That gives a network of 90 coupled
inductors and every turn-to-turn capacitor.

From the turn currents and charges the fields are exact ring fields. H_φ comes
from the Ampère–Maxwell law, including displacement current, and E_φ from
−∂A/∂t. Energy inside a radius and power through it are integrals over the
cylinder midway between two wires.

The flow has three parts: induction from turn to turn (E_φ×H_z), charge and
net radial current (E_z×H_φ), and power guided close along each wire. The
field maps show the first two. The third runs in the few centimetres round the
wires, which a field averaged round the axis cannot show. It is added from the
wire potentials, and without it the books do not close. At the higher
resonances the last two are large and opposite, so only their sum means
something there.

Checks, all in `go test`:

| Check | Agreement |
|---|---|
| Energy change + outward flow = source − heat − load, at every radius, 8 wirings | 1e-5 |
| Mean flow through each radius = heat and load beyond it | 1e-5 |
| E×H integrated point by point over a cylinder | 0.5 % |
| kronspice AC against the direct solution, full coil at resonance | 8e-10 |
| kronspice transient against the once-factored integrator (16-turn coil) | 1 % |
| Force from the image rings against Maxwell's stress on the ground | 0.5 % |
| Inductance against Wheeler's flat spiral | 5 % |
| Crowded current in a conductor against Bessel's round wire and Dowell's sheet | 2 % |
| Step 3's quadratic form against the transient of the signal it chose | 1 % |
| Sideways force on a turn against the slope of the field energy | 0.1 % |
| Weight arriving at the plate against the lift on the turns | 1 % |
| Push between two coils against the Lorentz force summed round the turns | 1e-4 |
| Induced current in a closed coil against kronspice's coupled inductors | 1e-6 |
| E×H of the pair inside every turn against the field energy lost there | 0.1 % |
| Centre coil's push on a ring coil against the slope of the mutual inductance | 0.1 % |
| Stiffness of the thirteen-coil craft along x, y and z adding to zero (Earnshaw) | 0.5 % |
| Eddy loss across a rod and a tube against the thin and thick limits | 4 %, 15 % |
| The ground winding solved whole: DC resistance, one lone turn, finer cells | 0.2 %, 1 %, 3 % |
| Steering: tabled force at a crooked position against the exact one | 0.1 % |
| Steering: the craft let go against its own e-fold growth; half the time step | 3 %, 1 % |
| Off-centre load: the mass matrix against Newton's laws for the two bodies | 1e-6 N |
| Current that carries the craft on its stops against the exact force | 0.5 % |
| Sideways stiffness against Earnshaw's −1/2 of the vertical | 0.2 % |
| Two coils against one coil over a plate at half the distance | 0.1 % |
| kronspice AC against the direct solution, lift design (in the run) | 5e-10 |

The network is linear, so the example solves it directly (one matrix per
frequency, one per pulse) and keeps kronspice as the twin. A full-size pulse
takes kronspice 104 s and the integrator under a second.

## Step 1: AC

![AC results](viz/step1_ac.png)

| Coil, driven end | First resonance | Magnetic half radius at 1 kHz / resonance | Crosses the middle |
|---|---|---|---|
| Bifilar, centre | 20.03 kHz | 2.60 / 2.95 m | 14.4 kHz outward |
| Bifilar, rim | 20.55 kHz | 3.57 / 3.02 m | 25.2 kHz inward, 55.7 kHz outward |
| Ordinary, centre | 45.04 kHz | 2.35 / 2.75 m | 46.5 kHz outward |
| Ordinary, rim | 58.13 kHz | 4.06 / 3.67 m | never |

At low frequency the current is largest at the driven end and falls to zero at
the open one, so the magnetic energy sits near the source. Approaching
resonance the current evens out along the wire, and above it the pattern
gains nodes and moves on. With equal current in every turn the half radius
would be 2.99 m, close to the 2.95 m found at resonance.

Whatever the frequency, at least 62 % of all energy lies beyond the middle
radius. The outer half of a disc is simply bigger.

**Inside one cycle.** At resonance the energy is all magnetic at one instant
and all electric a quarter cycle later, and the two sit at different radii.
So it moves out and back twice per cycle, between 2.95 and 3.74 m. The peak
flow through the middle is 116 times the mean.

![one cycle](viz/cycle.png)

**The strongest outward flow.** The mean flow always points away from the
source and equals the heat and load beyond that radius. With the far end open
it peaks at 20.03, 186.7 and 265.9 kHz, where 30, 32 and 38 % of the available
power crosses the middle to heat the outer turns. A load at the rim gives it
somewhere to go:

| Frequency | Best resistor | In the load | Through the middle | Outward at corona onset |
|---|---|---|---|---|
| 20.03 kHz | 1.41 MΩ | 13 % | 21 % | 3 kW |
| **183.5 kHz** | **61 Ω** | **67 %** | **76 %** | **371 kW** |
| 191.3 kHz | 63 Ω | 78 % | 87 % | 338 kW |
| 266.4 kHz | 476 Ω | 78 % | 93 % | 140 kW |

The 371 kW needs a 14 kV source and about 73 A rms in the load, above the
wire's continuous rating, so it is a burst figure. Past the rim the mean flow
is zero: nothing out there absorbs it. Radiation, which the model leaves out,
would take at most 4×10⁻⁴ of the input.

## Step 2: high-voltage pulses

50 kV one-sign pulses with 0.5 µs edges, driven at the centre, far end open.

![pulses](viz/step2_pulses.png)

| Coil | Pulse | In / returned / heat [J] | Half the energy first past the middle | Peak outward flow | Free end | Pulse voltage at corona onset |
|---|---|---|---|---|---|---|
| Bifilar | 2 µs | 1.48 / 0.17 / 1.11 | 0.60 µs | 1.05 MW | 48 kV | 72 kV |
| Bifilar | 25 µs | 6.64 / 5.25 / 1.07 | 0.75 µs | 1.35 MW | 69 kV | 68 kV |
| Bifilar | 1 ms, first 200 µs | 20.1 / 19.1 / 0.40 | 0.75 µs | 1.36 MW | 69 kV | 76 kV |
| Bifilar | 12 pulses of 25 µs at 20.03 kHz | 121 / 71 / 11 | 1.00 µs | 3.95 MW | 249 kV | **17 kV** |
| Ordinary | 2 µs | 0.60 / 0.03 / 0.13 | 2.20 µs | 0.35 MW | 52 kV | 67 kV |
| Ordinary | 25 µs | 3.18 / 2.44 / 0.31 | 2.25 µs | 0.62 MW | 97 kV | 61 kV |
| Ordinary | 1 ms, first 200 µs | 18.6 / 18.0 / 0.22 | 2.25 µs | 0.63 MW | 110 kV | 56 kV |
| Ordinary | 12 pulses of 25 µs at 20.03 kHz | 128 / 102 / 13 | 2.50 µs | 3.99 MW | 172 kV | 21 kV |

- **A pulse sends its energy outward at once.** In the bifilar coil half of
  it is past the middle in 0.6 µs, three to four times sooner than in the
  ordinary spiral. The strands pass charge directly to their neighbours, while
  the ordinary coil makes the wave follow the wire.
- **It does not stay there.** It reflects at the open end and sloshes between
  rim and centre until the wire and source have turned it to heat.
- **Single pulses up to about 68 kV are inside the rating. A pulse train at
  the resonance is not:** it builds up, and 12 pulses reach the corona limit
  at 17 kV. The 50 kV row is a scaling figure, not a safe setting.

Animations: [one cycle at resonance](viz/exh_cycle.gif),
[the 2 µs pulse](viz/exh_pulse.gif).

## The standing wave

![standing and travelling waves](viz/standing_wave.png)

The top row is the current along the wire at twelve instants. With the far end
open the wave reflects and stands: every instant is the same shape, larger or
smaller, with fixed zeros. The bottom row is E×H through each radius over a
cycle. In a standing wave it alternates outward and inward.

| Far end | Frequency | Peak flow / mean flow | Energy flowing back |
|---|---|---|---|
| open | 20.03 kHz | 116 | 97.3 % |
| open | 178.9 kHz | 16 | 81.7 % |
| open | 265.4 kHz | 87 | 96.4 % |
| 17.4 kΩ | 20.03 kHz | 2.2 | 3.2 % |

So resonance is not the way to send energy outward. It stores energy, and the
load is what turns the standing wave into a travelling one. Past the rim the
flow alternates in every case, because nothing out there absorbs it.

In the 3D animation at the top each strand is lifted to its instantaneous
voltage. The arrows below it are E×H through each radius, including the part
guided along the wires, with length as the cube root.

## Step 3: an arbitrary signal generator

![Step 3 in 3D](viz/step3_awg_3d.gif)

The generator feeds the centre through 50 Ω. Its signal is 64 smooth bumps
1.25 µs apart with free heights: 84 µs, with a spectrum that halves near 290
kHz. The coil is linear, so the energy crossing the middle radius is a
quadratic form in those heights. The signal with the largest net flow is
therefore an eigenvector. The one-way signal counts energy that comes back 21
times over and is found by ascent from there and from three plain humps.

| Signal, 250 Ω at the rim | Net outward, of what the generator offers | Flows back | Peak outward at corona onset | Outward per shot |
|---|---|---|---|---|
| 2 µs pulse | 15.6 % | 53 % | 2.5 MW | 3.5 J |
| Sine burst, 20.03 kHz | 0.4 % | 71 % | 0.5 MW | 2.0 J |
| Sine burst, 183.5 kHz | 49.6 % | 38 % | 2.3 MW | 22 J |
| Chirp, 10 to 300 kHz | 28.9 % | 27 % | 3.5 MW | 30 J |
| Smooth hump, 84 µs | 11.0 % | 0.0 % | 3.0 MW | 132 J |
| Shaped, largest net | 53.9 % | 39 % | 1.6 MW | 22 J |
| **Shaped, one way** | **43.0 %** | **0.03 %** | **2.4 MW** | **52 J** |

![signals and flow](viz/step3_awg.png)

- **The shaped signal rings at about 210 kHz and brakes itself.** It starts and
  stops so that the reflections cancel, and nothing swings back afterwards.
- **The load matters as much as the signal.** With 60 Ω the net flow can reach
  81 %, but 58 % of what goes out returns first. Of the loads tried, 250 Ω
  gives the most one-way flow. With the far end open no signal does it, since
  there is nowhere to go.
- **Held voltage sends the most.** With the whole coil at one potential corona
  starts at 210 kV, against 70 kV at the free end in resonance. 3.8 kΩ at the
  rim then draws the wire's 55 A, which is 11.2 MW steadily outward. Raised in
  1 µs the coil rings to 3.4 times the corona limit, in 100 µs to 1.01 times,
  so the ramp has to be slower than that or the voltage a little lower. The
  feed and load leads stand alone at this voltage and need an 18 mm pipe.

These powers are what the coil passes at its limits. A generator and amplifier
that supply them are a separate matter: the shaped signal needs 36 kV peak
behind 50 Ω.

## Against gravity

![forces](viz/gravity.png)

The field's momentum density is E×H/c². For it to hold the coil up, momentum
has to leave downward at 725 N (the bare wire, no frame).

| Mechanism | At the corona limit | Against 725 N |
|---|---|---|
| Outward flow, P/c at 371 kW | 1.2 mN, spread evenly round the axis: net zero | 0 |
| Turning the stored 4.9 J over twice a cycle | ≤ 4.1 mN, alternating, mean zero | 0 |
| A downward beam (P/c) | would need 2.2×10¹¹ W | – |
| Image currents in the ground, 3 m below, at resonance | 0.14 N up, 0.03 N down from the charges | 1.5×10⁻⁴ |

No frequency changes this. The frequency of the largest outward flow is a poor
choice for lift: there the net force is 12 mN *downward*, because the charge
attracts the ground more than the current repels it.

**What does lift.** Alternating current over a thick aluminium plate, with the
far end returned to the source so that every turn carries the full current:

| Height | Current to lift the wire | Heat in the wire | Heat in the plate, 100 Hz |
|---|---|---|---|
| 3 m | 875 A rms | 3.8 MW | 3.9 kW |
| 1 m | 352 A | 620 kW | 3.9 kW |
| 0.5 m | 267 A | 358 kW | 3.9 kW |
| 0.2 m | 223 A | 249 kW | 3.9 kW |
| 0.1 m | 208 A | 217 kW | 3.9 kW |

This is ordinary magnetic levitation, pushing on the plate. It wants low
frequency, high current and little height, the opposite of the high-voltage
resonance. 10 AWG carries about 55 A continuously, which lifts 7 % of its own
weight. (The plate's heat is the same at every height because it depends only
on the field at its surface, and so does the force.)

## The lift design: thick tube over a plate

![take-off in 3D](viz/lift_3d.gif)

The same 10 m bifilar coil in aluminium tube, every turn in series, over a
thick aluminium plate. The tubes are water-cooled at 50 °C, and the lift
carries metal, water and a frame of 25 % of both. The current is solved over
the tube's cross-section, because the plate and the neighbours crowd it.

| Conductor, 50 Hz, centre 0.25 m up | Total floated | Current | Heat, coil + plate | Per kg |
|---|---|---|---|---|
| rod 2.6 mm (10 AWG size) | 0.03 t | 142 A | 190 kW | 6,800 W |
| rod 10 mm | 0.42 t | 548 A | 204 kW | 490 W |
| rod 20 mm | 1.66 t | 1,096 A | 258 kW | 155 W |
| tube 50 × 5 mm, 100 mm pitch | 3.14 t | 2,990 A | 535 kW | 170 W |
| **tube 40 × 8 mm, 80 mm pitch** | **3.23 t** | **2,436 A** | **427 kW** | **132 W** |
| tube 80 × 10 mm, 120 mm pitch | 7.27 t | 5,449 A | 890 kW | 122 W |

- **Making the wire thicker does not lower the power of floating it.** The
  weight and the conductance grow together, so a wide sheet of any thickness
  needs the same watts per square metre, 2ρ·density·g·(1 + frame)/μ0. What
  thickness buys is far more mass floated per watt.
- **The design:** 56 turns, 985 m of tube, 2,585 kg with its water and 646 kg
  of frame. 2,436 A rms at 2.44 kV and 50 Hz, almost all reactive (5.9 MVA). A
  3,189 µF series capacitor leaves 427 kW for the supply, and 3.7 kg/s of water
  takes the coil's share away. In free air alone it would overheat (about 250 K
  of rise).
- **Take-off** from 80 mm stops comes at 2,239 A. It settles at 0.25 m with a
  0.56 Hz bounce. Height is stable by itself. Sideways and tilt are not
  modelled and need guides.
- Lower and slower is cheaper: 372 kW at 0.10 m, 341 kW at 25 Hz, 1.5 MW at
  1 kHz.

![lift design](viz/lift_design.png)

**Can the outward E×H push gravity to the side?** No, and the figure shows
where the weight goes instead. A magnetic field in air passes force on without
loss, so the path of the weight can be drawn. It runs almost straight down: the
coil's weight sits at a mean radius of 3.40 m and lands on the plate at 3.35 m,
with 2.6 % beyond the rim. The whole 31.7 kN arrives.

The turns are pressed sideways too, by 3.7 kN in all, but evenly round the
ring. The tubes hold that as 0.58 kN of tension, and none of it acts on the
weight.

The coil can send E×H outward while it floats, with a load at the rim:

| Load | Outward flow | Flows back | Source voltage, peak | Momentum rate P/c | Against 31.7 kN |
|---|---|---|---|---|---|
| 0.3 Ω | 2.0 MW | 22 % | 3.6 kV | 0.007 N | 2×10⁻⁷ |
| 3 Ω | 18 MW | 0.1 % | 11 kV | 0.06 N | 2×10⁻⁶ |
| 60 Ω | 356 MW | 0 | 207 kV, half the corona limit | 1.2 N | 4×10⁻⁵ |

Carrying the weight that way takes 9.5×10¹² W, all of it turned downward. In
the animation the orange E×H arrows show direction only. On the scale of the
force arrows they would be invisible.

## Lift without a plate: a second bifilar coil

![two coils in 3D](viz/pair_3d.gif)

Put a second bifilar coil on the ground and send its current the other way
round. The two repel. A plate works as a mirror, so a coil 0.25 m above a plate
and two equal coils 0.5 m apart need the same current. Two driven coils are
better in three ways:

- **Direct current works.** Nothing has to be induced, so the plate's heat and
  the crowding from AC are gone.
- **The ground coil can be heavy.** The push depends on the product of the two
  currents, and only the upper coil has to be lifted. So the ground coil can
  carry most of the current in thick tube.
- **The distance can be larger.** 1 m apart is within reach.

| Floating, frame included | Ground coil | Apart | Current, up / ground | Heat, up / ground |
|---|---|---|---|---|
| tube 40 × 8 mm, 3.23 t | the same | 0.5 m | 2,427 / 2,427 A | 227 / 227 kW |
| tube 40 × 8 mm, 3.23 t | tube 80 × 10 mm | 0.5 m | 2,088 / 4,206 A | 168 / 168 kW |
| 10 AWG, 92 kg | tube 80 × 10 mm | 0.1 m | 55 / 2,179 A | 17 / 45 kW |
| **10 AWG, 92 kg** | **tube 80 × 10 mm** | **0.3 m** | **55 / 2,515 A** | **17 / 60 kW** |
| 10 AWG, 92 kg | tube 80 × 10 mm | 1 m | 55 / 3,864 A | 17 / 142 kW |

The 10 AWG coil is the one from steps 1 to 3. Over a plate it could lift 7 % of
its own wire at 55 A.

**What holds it in place.** Height is stable (0.41 Hz bounce) and a tilt rights
itself. Sideways it slides off: Earnshaw's theorem makes the sideways stiffness
exactly minus half the vertical one for any steady currents. An error grows
e-fold in 0.55 s, slow enough for tethers, guide posts or a few steering coils
under feedback.

Shorting the ground coil instead of feeding it also lifts, on 50 Hz in the
upper coil alone, but takes 2,447 A in the tube coil at 0.3 m where two fed
coils need 1,957 A.

Something underneath is still needed. The push on the floating coil is matched
by an equal push down on the ground coil. A coil alone has nothing to push on
but its own field, which gives no net force.

### One coil on DC, the other on AC

![force and E×H round both coils](viz/acdc_3d.gif)

The push follows the product of the two currents. A steady current times an
alternating one is up for half a cycle and down for the next half, so it
averages to nothing. Swapping the coils leaves the product, and the force,
exactly the same. Reversing the DC only shifts it by half a cycle.

The 10 AWG coil 0.3 m over the ground coil, weight 907 N, 50 Hz:

| Top / bottom | Mean force | Swings between | Peak E×H at the middle radius |
|---|---|---|---|
| **DC / DC, opposed** | **+907 N** | **steady** | **none** |
| DC / AC, choke in the DC supply | 0 | ±1,282 N | 2,936 kW |
| AC / DC, choke in the DC supply | 0 | ±1,282 N | 204 kW |
| AC / AC, opposed | +907 N | 0 to 1,813 N | 2,511 kW |
| DC / AC, no choke | +907 N | −203 to 2,268 N | 66 kW |
| AC / DC, no choke | +907 N | −4,238 to 7,864 N | 126 kW |

The first four rows use 55 A and 2,515 A, DC or rms.

**E×H.** It needs a changing current, so two DC coils have none. With one coil
on AC the energy flows out and back. The AC coil's own field does this at
100 Hz, and the DC coil adds 204 kW at 50 Hz. Neither has a net direction.

**Without a choke** the AC coil drives a current round the DC coil through its
supply. That current always opposes the change that made it, so it always
repels, whichever coil is on AC. This lift comes from the induced current and
not from the DC. It puts 221 to 260 A rms of AC through the 10 AWG coil, four
to five times its rating (about 300 to 400 kW of heat), so the coil would burn.

**With a choke** there is no lift, and the DC supply has to stand the induced
voltage: 14.1 kV peak with DC on top, 308 V with DC below. A free coil would
tremble by ±0.14 mm and fall.

![force and flow over one cycle](viz/acdc.png)

## Twelve DC pairs round the AC pair

![the thirteen pairs in 3D](viz/cluster_3d.gif)

The 10 m pair stays in the middle on opposed AC. Twelve smaller pairs stand
round it on opposed DC. The thirteen upper coils are one rigid craft 17.6 m
across, 0.3 m above the thirteen on the ground.

| | Centre pair | Each ring pair |
|---|---|---|
| Diameter | 10 m | 3.2 m |
| Upper coil | 90 turns of 10 AWG, 55 A rms AC | 28 turns of 10 AWG, 55 A DC |
| Ground coil | tube 80 × 10 mm, 2,515 A rms AC | 12 turns of the same tube, 3,883 A DC |
| Push up | 907 N on average, 0 to 1,813 N at 100 Hz | 94 N, steady |

The ring pushes 1,128 N in all, exactly its own weight with frame. The whole
craft weighs 2,035 N and floats.

| The ring carries | Ground ring current | Push per ring coil | Heat, craft / ground |
|---|---|---|---|
| **itself** | **3,883 A** | **94 N** | **38 / 364 kW** |
| itself and 100 kg | 7,257 A | 176 N | 38 / 822 kW |
| the whole craft, centre off | 7,003 A | 170 N | 21 / 597 kW |

![plan with E×H, and the forces](viz/cluster.png)

**The push comes from each ring pair's own two DC currents.** The centre's E×H
does not lift the ring. It reaches the ring with 805 kW peak at 100 Hz, out and
back, and averages to nothing. The ring's steady field bends the flow, out
through one coil and in through the next, and leaves the total unchanged.

**Neighbours are wound in opposite senses.** The centre's AC induces 47 V in
every ring coil. In series, wound alternately, the twelve cancel, so the
craft's DC supply needs no choke. Wound the same way they would add to 566 V.
Alternating also gives 3 % more lift.

**What holds it.** Height and tilt right themselves (0.54 and 0.60 Hz). Sideways
and turning about the axis it runs away, e-fold in 0.4 s, as Earnshaw's theorem
demands. So the ground ring coils sit 0.3 m off their partners: outward,
forward, inward, backward in turn. Changing their twelve currents then steers.
Pushing back twice as hard as the craft runs away takes 35 % of the current
when it is 20 mm off centre, and 37 % when it has turned 30 mm at the ring. That
is a tight margin, and each ground coil needs its own supply. The control loop
is simulated below, for the version with tube.

The ground heat includes the centre tube's crowding at 50 Hz, which triples its
resistance.

### Thick tube in the ring

10 AWG holds the ring back: at 55 A a coil it can carry little more than
itself. Water-cooled aluminium tube carries far more current, so the ground
coils need less.

![heat and ground current against load](viz/thick.png)

Heat in all coils, centre pair on, 0.3 m up:

| Ring coils | Ring with frame | No load | 500 kg | 1,000 kg |
|---|---|---|---|---|
| 10 AWG | 115 kg | 404 kW | 5,468 kW | 17,470 kW |
| tube 12 × 2 mm | 537 kg | 417 kW | **619 kW** | 822 kW |
| tube 16 × 2 mm | 856 kg | 492 kW | 664 kW | 835 kW |
| **tube 20 × 3 mm** | 1,432 kg | 563 kW | 689 kW | **816 kW** |
| tube 30 × 3 mm | 2,345 kg | 716 kW | 826 kW | 937 kW |
| tube 40 × 8 mm | 4,095 kg | 784 kW | 856 kW | 927 kW |

Thicker is not always better, because the ring has to lift its own metal. The
least heat comes when the ring weighs about as much as its load.

**The design: 20 × 3 mm tube for 1,000 kg.**

| | |
|---|---|
| Each ring coil on the craft | 28 turns at 50 mm, 163 m, 95 kg with water |
| Craft and load | 1,524 kg + 1,000 kg, 24.8 kN |
| Ring current, craft / ground | 897 / 5,034 A DC |
| Push per ring coil | 1,987 N (10 AWG design: 94 N) |
| Twelve in series, craft / ground | 344 / 61 V |
| Heat, craft / ground | 326 / 491 kW |
| Cooling water per ring coil | 0.31 kg/s at a 20 K rise, 4.9 bar |

**The centre's AC costs more than it gives.** It uses 197 kW to carry only its
own 92 kg. With it switched off the ring lifts the centre coil too, on 914 and
5,129 A, and the total falls from 816 to 641 kW. The AC is worth keeping only
for its E×H.

It still runs away sideways, e-fold in 0.36 s. Steering takes 27 % of the
ground ring current at 20 mm, 37 % for 30 mm of turn at the ring.

### Holding it in place

![the craft brought back](viz/steer_3d.gif)

The 20 × 3 mm craft with 1,000 kg, simulated as a rigid body free in all six
directions. The force is the full one at every position. Each of the twelve
ground ring coils (0.209 mH, 5,034 A at rest) has its own ±60 V supply, and the
controller sees positions that are 0.5 mm rough and 5 ms old.

| Start or push | Outcome | Settled in | Ground currents move by |
|---|---|---|---|
| 5 mm off, no steering | **lost after 1.4 s** | – | – |
| 20 mm sideways | held | 1.2 s | 29 % |
| 30 mm of turn at the ring | held | 1.0 s | 40 % |
| 15 mm off, 15 mm turned, 20 mm high, 0.25° tilt | held | 1.3 s | 41 % |
| 400 N sideways for 2 s | held, 20 mm off meanwhile | – | 31 % |

![position and currents](viz/steer.png)

How far it can be off and still come back depends on how far the currents may
move. The next larger error tried was lost:

| Currents may move by | Sideways | Turn, at the ring |
|---|---|---|
| ±25 % | 50 mm | 30 mm |
| ±50 % | 100 mm* | 60 mm |

\* the largest tried; 120 mm counts as lost.

Steering costs almost no heat: 1 % more while it works, 0.2 kW at rest. The
centre's 50 Hz pair moves the craft less than 0.2 mm, but it induces 27 V in
the ground ring coils against the 5 V they need for their own resistance. Most
of each supply's voltage goes on cancelling that.

Assumed: the craft's ring current is held at 897 A by its own supply, and the
positions of all six directions are measured. Here the load sits centred in the
plane of the coils; the next part moves it.

### Off-centre loads, take-off and landing

![a whole flight](viz/flight_3d.gif)

The controller now also learns a lasting push, over about 0.6 s.

**Off-centre load while hovering.** The 1,000 kg load is set beside the axis:

| Load off centre by | Told to the controller | Ring's edge dips at most | Ground currents move by |
|---|---|---|---|
| 0.3 m | no | 10 mm | 9 % |
| 1 m | no | 33 mm | 17 % |
| 2 m | no | 67 mm | 30 % |
| 3 m | no | 103 mm | 44 % |
| 1 m | 90 % of it | 3 mm | 16 % |
| 3 m | 90 % of it | 11 mm | 40 % |
| 5 m | 90 % of it | 36 mm | 50 %, the limit |

A tall load is no trouble: with its centre up to 15 m above the coils the edge
moves 5 mm at most after a 10 mm start sideways.

**The flight.** The craft starts on stops 0.1 m above the ground coils, 10 mm off
and 10 mm turned. The fields come up by 3 s, it rises to 0.3 m by 8 s, hovers
until 10 s and is back on the stops by 15 s. Holding it takes 3,589 A in the
ground ring at 0.1 m and 5,034 A at 0.3 m.

| Flight with 1,000 kg | Outcome | Edge dips | Ground currents move by |
|---|---|---|---|
| load centred | landed at 34 mm/s | 0 mm | 10 % |
| load 0.5 m off and 1 m up, weighed on the stops | landed at 34 mm/s | 2 mm | 14 % |
| the same, not weighed | landed at 34 mm/s | 19 mm | 14 % |
| weighed, 200 N sideways from 5 to 7 s | landed at 34 mm/s, 9 mm off after the push | 2 mm | 23 % |
| load centred, no steering | **lost at 3.6 s**, on leaving the stops | – | – |

![flights and loads](viz/flight.png)

The stops are springs with friction (0.3, declared). Load cells in them would
give the load's position before lift-off, which is what "weighed" stands for (to
10 %). Air drag, a load that swings, and a failed coil or supply are not modelled.

## Limits of the model

- Quasi-static: the longest turn is λ/32 and the coil λ/100 across at
  300 kHz, where the sweeps stop. A 0.5 µs edge reaches about 0.7 MHz, so the
  finest ripple in the pulse plots is approximate.
- Each turn is one cell, and the feed wires' own inductance is left out.
- The ground is a perfect conductor. Real soil is lossy and would lower the
  gain at resonance.
- Extra resistance from the other turns' field is not included for the 10 AWG
  coil (about 1 %). The lift design includes it.
- The lift design treats every turn as one of an endless row of equal turns, so
  the innermost and outermost turns are approximate. The plate is taken as
  wider than the coil and at least 3 skin depths thick (36 mm at 50 Hz).
- Frame share, water temperature and the take-off's damping (0.3 of critical)
  are declared, not designed.
- Step 3's optimum is for the middle radius and this coil's exact values. A real
  one would be tuned on the measured response.
- Peek's law is a power-frequency fit. At tens of kHz corona can start lower,
  so treat the ratings as upper limits.
- The thirteen-coil craft leaves out hoses, cables and power supplies. The eddy
  loss in the ring's own tubes (2 kW) takes each tube as standing alone.
- No measurement of such a coil is known. A bench test would be a smaller
  copy: sweep a small loop along the radius at 1 kHz and at 2.5 times the
  first resonance, and compare where the field peaks.

## Files

| File | What it holds |
|---|---|
| `coil.go` | ring matrices, the network, the AC solution and its kronspice twin, corona limit |
| `field.go` | ring fields, energy and E×H flow by radius |
| `maps.go` | E×H on a grid, for the pictures |
| `sweep.go` | frequency sweeps, crossings, best load |
| `pulse.go` | pulses, integrator and kronspice twin |
| `force.go` | forces from the ground, plate heat, radiation bound |
| `standing.go` | standing and travelling waves |
| `awg.go` | Step 3: best signals, ordinary signals, held voltage |
| `conductor.go` | resistance of a tube crowded by plate and neighbours |
| `lift.go` | lift design, path of the weight, take-off |
| `pair.go` | two coils without a plate |
| `acdc.go` | one coil on DC, the other on AC |
| `cluster.go` | twelve DC pairs round the AC pair |
| `thick.go` | tube in the ring, crowding and eddy loss at 50 Hz |
| `steer.go` | the craft in motion, held by twelve ground currents |
| `flight.go` | off-centre loads, take-off and landing |
| `main.go` | the study |
| `export_test.go`, `export/` | netlist, KiCad schematic and results sheet of a 10-turn version (the full coil has 8,000 coupling elements) |
| `viz/plot.py`, `viz/plot3d.py` | figures and animations |
| `viz/make_report.py` | writes `flat_bifilar_exh_report.pdf` |
| `run_output.txt` | the full printed run |

## Sources

- N. Tesla, "Coil for Electro-Magnets," US 512,340, 1894 (`reference/`).
- J. C. Maxwell, *Treatise*, Vol. II, Art. 701 (coaxial circles).
- J. H. Poynting, *Phil. Trans. R. Soc.* 175, 343, 1884 (energy flow).
- F. W. Peek, *Dielectric Phenomena in High Voltage Engineering*, 1929.
- H. A. Wheeler, *Proc. IRE* 16, 1398, 1928 (flat spiral inductance).
- S. Ramo, J. R. Whinnery, T. Van Duzer, *Fields and Waves in Communication
  Electronics* (skin effect of a round wire).
- P. L. Dowell, *Proc. IEE* 113, 1387, 1966 (eddy loss in a layer).
- J. R. Wait's complex image: a real plate's image plane lies δ/2 below its
  surface.
- J. D. Jackson, *Classical Electrodynamics*, 3rd ed. (ring fields, field
  momentum, dipole radiation).
- The 55 A continuous rating for 10 AWG in free air is a declared round
  figure in line with common wiring tables.
