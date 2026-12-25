# The flux squeeze: read-aloud script

Length 1:41. For your own voice, play `flux_squeeze_no_voice.mp4` and start each scene at the time shown.
Say "Kronspice" as one word: KRON-spice.

The numbers come from `examples/plasma_flux`, commit 3ab8bdd (draft PR 33). Both programs were run again on 23 December 2026 and matched the committed output exactly.

## 1. 0:00.1 to 0:08.2

- 0:00.1  Trap a magnetic field inside a conductor.
- 0:02.4  Now shrink the conductor.
- 0:04.3  The same flux is forced into less space, and the field climbs.

Sources: Width 32 %, field × 9.8: ideal case, field = 1/width² (1/0.32²). An illustration, not a run.

## 2. 0:08.5 to 0:21.5

- 0:08.5  In nineteen seventy-five, three Los Alamos scientists explained how to do this with explosives.
- 0:14.2  We ran the worked example from their paper in Kronspice.
- 0:17.6  The current grows fifty-four times, just as their formula says.

Sources: × 54.12 and × 54.13: run_output.txt part 1. The curve is the load current of export/la5890_example.cir, run in Kronspice. Paper: C. M. Fowler, R. S. Caird, W. B. Garn, An Introduction to Explosive Magnetic Flux Compression Generators, LA-5890-MS, Los Alamos, 1975, worked example on p. 4.

## 3. 0:21.9 to 0:33.5

- 0:21.9  Our question was different.
- 0:23.2  Could a spark do the squeezing, with no explosive at all?
- 0:26.2  A capacitor bank fires through a tube of gas.
- 0:28.9  The spark runs down the wall, and its own magnetic field drives it inward.

Sources: 20 kJ at 20 kV, 10 cm across: run_output.txt part 2. The drawing is a sketch, not to scale.

## 4. 0:33.9 to 0:45.5

- 0:33.9  Watch it slowed down about four million times.
- 0:36.8  Half a tesla is trapped at the start.
- 0:38.9  In two microseconds the plasma closes to a tenth of its width,
- 0:42.3  and in hydrogen the model reaches twenty tesla.

Sources: 0.5 T, 20.2 T, 2.15 µs, 359 kA peak: run_output.txt part 2, hydrogen pinched by the current. Every frame is read from hydrogen_pinch.csv; the dots show the share of flux kept. 4 million times: 2.154 µs shown in 8.6 s.

## 5. 0:45.9 to 0:51.5

- 0:45.9  The gas matters.
- 0:46.8  Argon leaks.
- 0:47.8  The field slips out through the plasma, and it stops near two tesla.

Sources: Argon 2.2 T, keeps 4 %; hydrogen keeps 40 %: run_output.txt part 2; curves from argon_pinch.csv and hydrogen_pinch.csv.

## 6. 0:51.8 to 0:59.7

- 0:51.8  None of this is free energy.
- 0:53.6  The squeezed field holds sixteen times the energy it started with,
- 0:57.1  and the capacitor bank pays for all of it.

Sources: 20 kJ, 1.26 kJ, 6.3 %, × 16 (16.2): run_output.txt part 2. About 94 % is the rest of the 20 kJ.

## 7. 1:00.0 to 1:09.3

- 1:00.0  Then we drew a ship around it.
- 1:01.5  A smaller tube sits on the floor, with a pickup coil inside the plasma.
- 1:05.6  Each shot hands seventy-eight joules to the Tesla coil.

Sources: 1,145 J = 1,080 J bank + 65 J starting field; 78 J (77.9); 6.5 cm across, 25 cm long: run_output_ship.txt parts 2 and 3. Ship: drawing code of viz/flux_ship.py, redrawn without its labels and field arrows.

## 8. 1:09.6 to 1:14.3

- 1:09.6  The coil rings up to one point three six million volts in thirty microseconds.

Sources: 1.36 MV at 30.3 µs (a negative swing): run_output_ship.txt part 4, globe dark. Curve: flux_ship.csv, first 60 µs.

## 9. 1:14.7 to 1:23.3

- 1:14.7  But the model is honest.
- 1:16.2  Charging the coil directly reaches the same voltage for one fifteenth of the energy.
- 1:20.8  And the squeeze does not push the ship.

Sources: One fifteenth: 14.7 times the energy, run_output_ship.txt part 5. 78 J against 1,145 J. 0.00000001 N: 1.3e-8 N, seed coil in the Earth's field. 98,000 N: 10 t, declared. run_output_ship.txt part 5.

## 10. 1:23.7 to 1:36.7

- 1:23.7  This is a simulation, not a built machine.
- 1:26.4  Real plasmas ripple and break up.
- 1:28.6  Depending on when that happens, the answer runs from seven to twenty-four tesla.
- 1:33.0  Against a published argon experiment, our model reads low.

Sources: 5:1 gives 6.6 T, 10:1 (assumed) 20.2 T, 15:1 24 T: run_output.txt parts 2 and 4. 2.6 ± 0.5 T measured, 1.5 T (1.53) modelled: run_output.txt part 7; MAIZE, Chen et al., IEEE Trans. Plasma Sci. 2024. The ripples are an illustration, not computed.

## 11. 1:37.0 to 1:39.6

- 1:37.0  What should we simulate next?
- 1:38.2  Tell us in the comments.

Sources: No numbers.

## Making it again

`tts.py` records the voice (Kokoro, am_puck, speed 1.12), `video.py` draws and joins everything, `check.py` checks the result.
`ship_art.py` redraws the ship and needs a copy of the PR branch in `src`; its picture is already in `data`.
