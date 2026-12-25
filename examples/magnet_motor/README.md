# Magnet motor experiment: generator coils and repelling magnets on one axle

FDA's design (2026-12-16). One axle carries three stages:

1. a **drive motor**, a real AC induction motor on 120 V, 60 Hz;
2. **generator A**: 12 permanent magnets on the rotor, pulled into a
   soft-steel stator of 12 teeth, with a pickup coil on every tooth. The
   coils are not driven: they feed a load;
3. **stage B**: magnets on a rotor and on a stator, repelling, bigger than
   A's and with adjustable spacing. FDA's idea is that, sized and spaced
   right, B's push matches the drag of the loaded coils, so that the net
   torque on the shaft is zero with the load on.

Meters: motor input V, A, W, kVA and power factor (Meter 1), shaft torque
and speed (Meter 2), coil output V, A, W (Meter 3).

![design](viz/design_diagram.png)

```
go run ./examples/magnet_motor               # the diagram's design, one run
go run ./examples/magnet_motor -sweep        # B size × spacing, phase, cam, load (≈ 10 min)
go run ./examples/magnet_motor -evolve       # NSGA-II, 24 × 12 (≈ 15 min)
python3 examples/magnet_motor/viz/plots.py   # charts from results/
python3 examples/magnet_motor/viz/equations.py
go test ./examples/magnet_motor
```

## Model: the whole axle as one Kron system

The equations are in `doc/magnet-motor-kron.md`, typeset in
[viz/equations.png](viz/equations.png). The axle has 19 windings and one
shaft angle θ. Each stage is a kronspice N element (Kron's frame I, the
motion carried by L(θ)) on one shaft node.

- **Motor**: Hoffmann's single-phase squirrel-cage motor (*Rev. Mod.
  Phys.* 21, 535, 1949, eq. 42; the values of `examples/hoffmann_motor`),
  plus an auxiliary winding at 90° through a run capacitor.
- **Magnets as windings**: each magnet ring is its Amperian current sheet,
  a winding held at constant current by an ideal current source (Furlani
  2001 §3.2). Magnets, steel and copper share one inductance matrix, and
  the current sources put every joule the magnets give or take on the
  ledger.
- **Generator A**: magnet-to-coil mutual Ψ_A cos 6θ (12 poles), with
  Ψ_A = N_c·B_g·A_t from the magnet and air-gap circuit. The coil
  inductance swings 10 % with tooth alignment. Cogging is the declared
  fraction 0.01 of the gap's magnetic energy, at 12θ.
- **Stage B**: the two rings' interaction energy at their fundamental
  pole harmonic, U_B = W_B(g) cos 6(θ − φ_B), with
  W_B = 2πR_B L_B (μ0 M1²/2k)(1 − e^(−k t_B))² e^(−k g), k = 6/R_B. Spacing
  g, size (R_B, L_B, t_B) and phase φ_B are all adjustable. A cam can also
  move the spacing with the shaft angle, g(θ) = g_B + Δg cos 6(θ − φ_B),
  opening it as like poles meet. B's rotor inertia is added to the shaft.

Every run starts from the running speed and settles for at least six
mechanical time constants. It then measures 30 mains cycles. A run is
accepted only if its energy books close (Pin + Pmagnets = losses + Pout +
d(stored)/dt, residual < 0.5 % of Pin) and its mean speed over whole turns
has stopped drifting (< 1 % of Pin). These checks are there so that
integration error, or kinetic energy borrowed from the flywheel, can
never look like a gain (CLAUDE.md §1 rule 4).

## Results (kronspice, 16 December 2026; `results/`)

**Diagram's design** (30-turn coils, 1 mm gap, 1 kΩ load): Meter 1 reads
120 V, 1.355 A, 144.9 W, 0.163 kVA, PF 0.892. The shaft turns at 3535 rpm.
Meter 3 reads 305 V, 0.305 A, 93.3 W, so efficiency is 64 %. Generator A
puts 0.252 N·m of drag on the shaft.

**FDA's question: can stage B cancel the load torque?** In the simulation
it cannot. Stage B in three sizes, from as big as A to a 60 mm ring with
12 mm magnets, at spacings from 1 to 30 mm:

![sweep](viz/sweep_size_gap.png)

| | B removed | small, 1 mm | medium, 1 mm | large, 1 mm | large, 30 mm |
|---|---|---|---|---|---|
| B peak torque | 0 | 79 N·m | 231 N·m | 545 N·m | 30 N·m |
| B mean torque over whole turns | 0 | −0.00001 N·m | 0.003 N·m | 0.006 N·m | 0.001 N·m |
| motor input (Meter 1) | 144.90 W | 145.01 W | 145.37 W | 145.85 W | 144.91 W |
| coil output (Meter 3) | 93.26 W | 93.22 W | 93.35 W | 93.53 W | 93.25 W |
| speed ripple | 0.4 % | 8.8 % | 14 % | 16 % | 1 % |

Cancelling A's load would need a mean of −0.252 N·m from B. Every
measured mean is at most 0.012 N·m in size and scatters in sign. That
leftover is integration error, at most 2.4e-5 of B's peak power. The
reason is how repelling magnets act on a turning shaft. Where like
poles meet, B's magnets push the rings apart; they do not pull. But the
push acts at an angle, so its turning effect changes sign:

- **Approach.** As a rotor magnet closes on a like stator pole, the
  push has a component against the rotation. B brakes the shaft, and the
  motor has to do work to squeeze the like poles together. That work is
  stored in the field (U_B rises to its peak with the poles facing).
- **Departure.** Past the facing point the same push has a component
  along the rotation. B drives the shaft and gives the stored energy
  back.

The two are equal, because the torque is the slope of that stored
energy, T_B = −dU_B/dθ, and the shaft comes back to the same position:
∫T_B dθ = U_B(θ0) − U_B(θ0 + 2π) = 0, whatever B's size, spacing or
phase. With alternating poles (N S N S …) unlike poles face each other
halfway between, at ±30°, which is the energy's low point; with all
magnets facing the same way the pattern repeats every 30° instead, and
the result is the same.

![B torque against angle](viz/torque_angle.png)

The plot is medium B at 4 mm, the case of `TestStageBNetZero`
(`viz/torque_angle.py`, from the same W_B as `params.go`; its 161.4 N·m
peak equals the simulation's). The red area (braking on approach) equals
the green area (driving on departure). A bigger B and
a closer spacing raise B's torque swing, up to 2000 times A's load
torque, but not its average. The swing shakes the shaft (16 % speed
ripple), and the motor then draws slightly more, up to +0.95 W. The
phase sweep (0–50°) and the cam (±1 to ±3 mm on a 4 mm gap) give the same
result, because a cam on the same axle still makes U_B a function of θ
alone. Over loads from 1 kΩ to open circuit, B removed and B fitted
differ by at most 0.4 W of input, and B fitted is always the higher.

**B set per load (FDA's load matching).** As the coil load rises, A
drags the shaft harder every turn, and B is set to repel harder to
match it (`go run ./examples/magnet_motor -match`, `results/loadmatch.csv`,
`loadmatch_angle.csv`, `viz/loadmatch.py`). For each load B is the large
ring at two settings: *matched*, with the spacing set so B's peak push
torque equals A's drag at that load (6·W_B(g) = |T_A|), and *maximum*, at
1 mm. Torques are folded onto one pole pitch against the angle from like
poles facing:

![load matched](viz/loadmatch.png)

| load | A's drag | B setting | B mean | A + B mean | motor input | coil output |
|---|---|---|---|---|---|---|
| 3000 Ω | −0.0850 N·m | off | 0 | −0.0850 | 71.68 W | 31.80 W |
| | | matched, 88.7 mm | −0.0000 | −0.0850 | 71.68 W | 31.77 W |
| | | maximum, 1 mm | −0.0073 | −0.0922 | 72.38 W | 31.85 W |
| 2000 Ω | −0.1271 N·m | off | 0 | −0.1271 | 89.78 W | 47.40 W |
| | | matched, 84.6 mm | +0.0000 | −0.1271 | 89.78 W | 47.45 W |
| | | maximum, 1 mm | +0.0090 | −0.1180 | 90.55 W | 47.54 W |
| 1000 Ω | −0.2519 N·m | off | 0 | −0.2519 | 144.90 W | 93.26 W |
| | | matched, 77.8 mm | −0.0000 | −0.2519 | 144.92 W | 93.13 W |
| | | maximum, 1 mm | +0.0061 | −0.2456 | 145.85 W | 93.53 W |

The matched spacings are wide (71–89 mm) because B's push only has to
reach A's drag, 0.085–0.25 N·m, and repulsion at 1 mm is about 2000
times that. A's torque swings with the coil current and cogging but
averages to its drag over each pitch. B's push is against the rotation
while the like poles close (red) and with it while they part (green),
and averages to zero at every setting. The 500 Ω load ran with B off
(259.82 W in, 178.68 W out, −0.493 N·m) but not with B fitted: Newton
failed partway in both settings, also at 500 and 600 steps per cycle
(kept in the CSV as errors). The failure is not caused by B's forces: B
removed but its rings' inertia added to the motor (J 0.0016 → 0.0083
kg·m²) fails the same way at the same time. It is a solver limit with
the heavier flywheel at this load.

**Audit (16 December 2026, after FDA's "something is wrong").**

- *B by forces, not energy* (`viz/dipole_check.py`): the 24 magnets as
  point dipoles, the force on each rotor magnet from each stator magnet
  summed directly from the dipole force law, torque Σ(r × F). Alternating
  poles: peak 318 N·m, mean over a turn 0 (by symmetry). All like poles
  facing (every pair always repels): peak 316 N·m, mean 4e-15 N·m, while
  the outward repelling push averages 3,090 N. The push is radial, along
  the line from the shaft, so it turns into torque only through its small
  sideways part, which reverses on approach and departure.
- *Generator energy*: A's shaft power equals coil output plus coil copper
  loss (1000 Ω: 93.27 W against 93.26 + 0.08 W; the difference is the
  window: whole turns against the full window).
- *Matched rows equal B off* because at the matched spacing B's peak is
  only 0.08–0.25 N·m; that is what matching the drag means.

If net shaft torque were zero, the motor would draw its no-load input:
the open-circuit run gives 120 V, 0.573 A, 35.85 W, 0.069 kVA, PF 0.52
at 3591 rpm (21.7 W motor copper, 14.1 W friction).

For B to give a mean torque, the spacing would have to be moved by
something outside the shaft, an actuator with its own supply. Its
energy would then have to go on the ledger as another input. It is not
modelled here.

**Genetic search** (NSGA-II, population 24, 12 generations, seed 1;
genes: B's radius, length, magnet thickness, spacing, phase and cam,
A's gap, coil turns, load and run capacitor; objectives: least motor
input, most coil output). It produced a front of 24 designs, from 28 W in
and 0.06 W out up to 354 W in and 243 W out. The best efficiency is
75.1 % (256 W in, 192 W out). Each front design was re-run with stage B
removed:

![front](viz/front.png)

| | Pin with B | Pin without B | Pout with B | Pout without B |
|---|---|---|---|---|
| front 13 | 127.96 W | 127.64 W | 89.00 W | 88.99 W |
| front 18 | 255.82 W | 255.51 W | 192.18 W | 192.01 W |
| front 24 | 353.63 W | 355.00 W | 242.56 W | 242.05 W |

Removing B changes the input by −1.4 to +0.5 W. The search used B only
as a free gene that it could not turn into a gain. The front is set by
the motor and generator, chiefly coil turns, load and run capacitor. Every
design's output stays below its input, with the gap going to motor
copper, rotor and friction losses.

Two of the 24 front designs failed to re-run at the finer step (Newton
did not converge partway through). So did one sweep point, a 300 Ω load
with large B, where the overloaded motor at 2504 rpm meets ±545 N·m of
B torque. They are reported as errors in the CSVs, not dropped.

## Reproducibility

Every number above can be regenerated from this directory. Runs are
deterministic (CLAUDE.md §1 goal 5): the same commands give the same CSVs
on the same Go version. Results here were made with go1.24.7 linux/amd64
on parent commit `7f476d0`.

**Commands and run times** (8 cores):

| Command | Output | Time |
|---|---|---|
| `go run ./examples/magnet_motor` | the diagram's design, printed | ≈ 5 s |
| `go run ./examples/magnet_motor -sweep` | `results/sweeps.csv`, stdout in `run_output.txt` | ≈ 10 min |
| `go run ./examples/magnet_motor -evolve -pop 24 -gens 12 -seed 1` | `results/front.csv` | ≈ 15 min |
| `go run ./examples/magnet_motor -match` | `results/loadmatch.csv`, `loadmatch_angle.csv`, `loadmatch_output.txt` | ≈ 1 min |
| `go run ./examples/magnet_motor -design examples/magnet_motor/design.csv -results r.csv` | one design file run, one results row | ≈ 5 s |
| `go run ./examples/magnet_motor -template my_design.csv` | a fresh design file with the defaults | instant |
| `go test ./examples/magnet_motor` | the acceptance tests below and the design-file tests | ≈ 30 s |

**The design file (`design.csv`).** Every physical dimension and setting
is one row: `name,value,unit,description`. Edit the value column only, in
the row's unit (millimetres, µF, degrees; diameters, not radii). The rows
cover the supply; the drive motor's electrical values (it is Hoffmann's
motor, given by its inductances and resistances, not by dimensions) and
inertia; generator A's ring diameter, stack length, magnet thickness, air
gap, tooth width, cogging; the coils' turns, winding window, fill factor,
end-turn length, wire resistivity and load; stage B fitted or not, its
ring diameter, stack length, magnet thickness, spacing, phase and cam; the
rotor build (back-iron thickness, shaft diameter, spoke count, width and
thickness, all counted in the shaft inertia); the materials (remanence,
recoil permeability, densities); and the time stepping. The template is
the diagram's design and reproduces its run exactly. The pole count (12)
is FDA's design and fixes the circuit, so it is not a row.

A file is checked before it runs: every row must appear once, a value must
be a number inside the range the error message states, whole numbers where
they must be, and the geometry must fit (magnets and back iron outside the
shaft, the cam never closing B's spacing, M² < Ls·Lr). Any failure names the
line and runs nothing.

With `-design`, `-sweep`, `-match` and `-evolve` start from the file's
design instead of the default.

**For an outside optimizer** (one program writes design files, this one
simulates them): run the built program non-interactively,
`go build -o magnet_motor ./examples/magnet_motor`, then
`./magnet_motor -design d.csv -results r.csv`. The results file is a
header and one row: `status`, the net mean torque of A and B
(`TA_plus_TB_Nm`), the books residual and shaft drift as fractions of
input, then every column of `sweeps.csv` (input V, A, W, kVA, PF, rpm,
coil V, A, W, efficiency, every loss and the books). Exit codes:

| Code | `status` | Meaning |
|---|---|---|
| 0 | `ok` | ran; books closed within 0.5 % of input, shaft settled within 1 % |
| 2 | (no results file) | design file unusable; stderr names the rows |
| 3 | `simulation_failed` | the transient did not run (the `error` column says why) |
| 4 | `books_not_closed` or `shaft_not_settled` | ran, but the numbers fail the acceptance checks; do not score them |
| 1 | | other errors (files, flags) |

`go run` reports every non-zero code as 1, so use the built program when
the code matters.

**Declared values** (`params.go`; none fitted to the result):

| | Value | Source / role |
|---|---|---|
| Motor | Ls 0.25 H, M 0.23 H, Lr 0.25 H, Rs 2 Ω, Rr 3 Ω, J 1e-3 kg·m², b 1e-4 N·m·s | Hoffmann 1949 values, as in `examples/hoffmann_motor` |
| Auxiliary winding | turns ratio 1, Ra 4 Ω, run capacitor 20 µF | declared |
| Supply | 120 V rms, 60 Hz | declared |
| Magnets | NdFeB N42, Br 1.30 T, μr 1.05, 7500 kg/m³ | typical data sheet |
| Generator A | ring radius 40 mm, length 30 mm, magnets 5 mm, gap 1 mm, 12 teeth (face 0.8 of pitch), 30 turns per coil, 60 mm² slot at fill 0.4, copper 1.72e-8 Ω·m, load 1 kΩ | declared |
| A, declared fractions | coil inductance swing 10 % of mean; cogging 0.01 of the gap energy | declared, not measured |
| Stage B (diagram) | radius 40 mm, length 30 mm, magnets 5 mm, spacing 10 mm, phase 0, no cam | declared; swept and evolved |
| B sweep sizes | small 40/30/5 mm, medium 50/40/8 mm, large 60/50/12 mm (radius/length/magnet) | declared |
| Steel back iron | 7850 kg/m³, as thick as the magnets, counted in shaft inertia | declared |
| Shaft, spokes | shaft 16 mm; spokes 0 (not counted) by default | declared; rows of `design.csv` |

**Numerical aids, and why each one cannot make energy:**

- *Magnet current Im = 100 A, magnet self-inductance 0.1 H.* A magnet is
  a winding held at constant current, so its flux linkage with the other
  windings is Ψ/Im × Im. Any Im gives the same torques and powers. The
  values were chosen so the inductance matrix stays well conditioned and
  positive definite (`TestGenSpecPositive`).
- *1e7 Ω across each magnet winding, and from each joint between the
  series coils to ground.* They give every node a DC path so the matrix is
  not singular. They draw microwatts, and that power is booked under
  losses (`PFriction` column), not dropped.
- *Settling.* Each run starts from the speed the machine reaches without
  B (a 0.6 s pre-run), then settles for at least six mechanical time
  constants (6J / 0.035 N·m·s per rad/s), rounded up to whole mains cycles.
- *Time step.* 400 steps per mains cycle (200 inside the GA), doubled when
  B's energy W_B exceeds 5 J and quadrupled above 20 J, so B's fast torque
  swings are resolved.
- *End of run.* The simulation stops half a step past the measuring
  window. Without this, a final step of almost zero length made Newton
  fail; the window itself is unchanged.

**How the books are checked (the ledger fixes).** The books are kept
over the measuring window [t0, t0 + 0.5 s]:

  Pin + Pmagnets = motor copper + coil copper + friction and leaks + Pout + ΔW_stored / 0.5 s

- *Stored energy at the exact window ends.* The first version read the
  stored energy (inductors plus the flywheel ½Jω²) at the nearest saved
  time step. With B's fast swings, energy moved in and out of storage
  between the step and the true window end, and the books showed up to
  8 W unaccounted for. The stored energy is now interpolated at exactly
  t0 and t0 + 0.5 s, and all means use the same interpolated ends. The
  residual is now ≤ 0.05 W in every sweep run and ≤ 0.4 W (≤ 0.2 % of
  Pin) on the re-run front (column `residual_W`).
- *Drift over whole turns.* Whether the shaft has stopped speeding up or
  slowing down is judged by the mean speed over the first two and the last
  two whole shaft turns of the window, not over arbitrary instants, so
  B's ripple cannot hide a drift or fake one.
- *B's torque over whole turns.* B's mean torque and power are taken over
  the whole turns inside the window, using the shaft angle integrated from
  the speed. A partial turn would show a mean torque that is only the
  part of B's swing that happened to be inside the window.

A run is accepted only when the residual is below 0.5 % of Pin and the
drift below 1 % of Pin. Both are written to the CSVs (`residual_W`,
`drift_W`) for every run, and runs that failed are kept with their error.
One sweep run fails the drift check: the 300 Ω load with B removed, where
the overloaded motor is still slowing (−47.7 W of drift, 12 % of Pin). It
is kept in the CSV and not used in any comparison.

**Acceptance tests** (`main_test.go`):

- `TestBSpecMatchesEnergy`: B's Fourier inductance series reproduces
  U_B(θ) = W_B(g(θ)) cos 6(θ − φ_B), with and without cam.
- `TestGenSpecPositive`: generator A's inductance matrix is positive
  definite at every angle.
- `TestStageBNetZero`: medium B at 4 mm against B removed. The books
  close, the shaft has settled, B's mean power over whole turns is below
  1e-3 of its peak power, and the motor input changes by less than 0.5 %
  (145.004 W against 145.093 W; ⟨ωT_B⟩ = −2.4 W against a 161 N·m peak).

**Genetic search settings** (`ga.go`): NSGA-II, population 24, 12
generations, seed 1, mutation σ 0.15 (log scale), timeout 300 s per
candidate, 288 evaluations. Constraints: residual < 0.5 % and drift < 1 %
of Pin. Gene ranges: B radius 30–60 mm, length 10–40 mm, magnet 3–12 mm,
spacing 0.5–30 mm, phase 0–60°, cam 0.001–0.8 of the spacing; A's gap
0.5–3 mm, coil turns 5–120 (whole), load 10 Ω–100 kΩ, run capacitor
1–60 µF. Inside the search runs are shorter (0.5 s settle, 0.25 s window,
200 steps per cycle). Every front design is then re-run at the full
settings, with and without B, and those re-runs are what the table above
reports.

**Known limits.** Magnets are rigid, linear (fixed Br and μr) and at one
temperature. Steel is linear, with no saturation, hysteresis or eddy
loss. B's interaction keeps only its fundamental pole harmonic, and A's
cogging is a declared fraction. These change the size of the torques, not
the result: any stage whose energy depends on the shaft angle alone does
no net work over a turn, which is exactly what makes the books close.
A bench test would measure true input power (watts, over whole cycles)
and the coil load power, with B fitted and removed.

## Files

| File | |
|---|---|
| `params.go` | declared values; A's flux, coil L and R, cogging; B's energy W_B(g), cam, inertia |
| `machine.go` | the three N elements on one shaft, the meters, the books and settle checks |
| `ga.go` | NSGA-II problem |
| `main.go` | sweeps, evolution, CSV, design-file runs and exit codes |
| `design_csv.go`, `design.csv` | the design file: rows, units, ranges, checks; the template |
| `results/` | `sweeps.csv`, `front.csv`, `run_output.txt` |
| `match.go` | B set per load (matched, maximum), torque folded onto one pole pitch |
| `viz/` | design diagram (and `draw_diagram.py`), typeset equations, charts, B's torque against angle (`torque_angle.py`) |
