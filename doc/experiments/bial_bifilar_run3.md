# Bi–Al capacitor element with a bifilar coil: run 3 (Knight coil model)

Run 3 repeats runs 1 and 2 (same seed, populations and generations) with the
coil's self-capacitance from Knight's model (`em/helix.go`, `-coil-model
knight`, now the default) in place of the superseded turn-to-turn model
(CLAUDE.md §3e, "Superseded for prediction"). The ordinary coil's
self-capacitance is Knight's DAE value of the solenoid, set by its length and
diameter and independent of the turn count; the bifilar coil adds the
strand-to-strand capacitance (N − 1)·C_tt/4 (adjacent turns at V/2, two-wire
formula, a first approximation until Paul's coupled-line model). The free
coil's first self-resonance from Knight's helical-line model is reported for
every best design. Runs 1 and 2 are kept as the record of the old model;
`go run ./examples/bial_bifilar -coil-model turn` reproduces them.

**Result: the old numbers stand.** Re-simulating the best designs of runs
1–2 with Knight's model moves their resonance and Q by less than 1 % for the
bifilar coils the experiment evolves:

| Design (runs 1–2) | f0, Q with the turn model | f0, Q with Knight's model |
|---|---|---|
| dry, highest Q (39 turns, 150 mm) | 311.7 kHz, 1,050 | 311.1 kHz, 1,049 |
| dry, highest energy (15 turns, 5 mm) | 78.93 kHz, 0.754 | 78.93 kHz, 0.754 |
| wet, highest Q (23 turns) | 11.16 kHz, 6.43 | 11.16 kHz, 6.43 |
| wet, highest energy (10 turns) | 15.63 kHz, 2.40 | 15.63 kHz, 2.40 |
| thermopile, highest Q (11 turns) | 21.15 MHz, 1,245 | 20.97 MHz, 1,240 |
| thermopile, highest energy (19 turns) | 27.75 MHz, 43.3 | 27.62 MHz, 43.5 |
| dry highest-Q geometry wound ordinary | 621.5 kHz, 1,479 | 619.1 kHz, 1,476 |

Why so little: a bifilar coil's self-capacitance is dominated by the real
strand-to-strand capacitance (868 pF of the 39-turn coil's 872 pF), which
both models share, and Knight's end-to-end term adds only a few pF. The
ordinary coil's self-capacitance does change (2.3 → 4.6 pF for that coil),
but in this circuit it sits in parallel with the Bi–Al plate capacitance,
which sets the tank. Stored energy per volume does not depend on the coil
model at all: at the steady state no voltage stands across the
self-capacitance.

The fronts of run 3 itself differ from runs 1–2 more than this (dry best Q
1,400 at 3.669 MHz with 14 turns, against 1,050 at 311.7 kHz), but that is
the search taking a different path from the same seed once the fitness
values shift in their last digits, not the model: the 39-turn design scores
the same under both. The ranges are the same:

| Variant | Highest Q, runs 1–2 | run 3 | Highest energy per volume, runs 1–2 | run 3 |
|---|---|---|---|---|
| dry | 1,050 at 311.7 kHz | 1,400 at 3.669 MHz | 1.254 µJ/m³ | 1.254 µJ/m³ |
| wet | 6.43 at 11.16 kHz | 6.37 at 11.60 kHz | 89.3 J/m³ | 89.6 J/m³ |
| thermopile | 1,245 at 21.15 MHz | 1,202 at 2.112 MHz | 31.25 J/m³ | 31.31 J/m³ |

Ledger: no design failed the operating-point check; worst per-point
residual 0, worst integration mismatch 9.2e-4 of the energy taken in,
model-supplied energy 0 J.

What is still a first approximation: the strand coupling uses the two-wire
formula with adjacent turns at V/2; Paul's coupled-line model (CLAUDE.md
§3e) is the next refinement, and it is the term that matters here.

The run's own report follows unchanged.

---


Generated 2026-11-27 00:13 UTC by `examples/bial_bifilar` (seed 1; 5 weighted-sum runs per variant, population 40, 30 generations).

## Set-up

A coil wound bifilar (Tesla, US 512,340) in parallel with a bismuth–aluminium element, self-driven: the element is the only energy source. Evolution trades the tank's quality factor Q at resonance against the energy stored per volume (coil + element) once the element's EMF is on. Each non-dominated design is also simulated with an ordinary coil of the same geometry.

| Assumption | Value | Source |
|---|---|---|
| Bi–Al Seebeck coefficient | 75.5 µV/K (S_Al − S_Bi, relative to Pt: +3.5 and −72 µV/K) | Electronics Cooling (2006), Seebeck coefficient table |
| Dry: plates above coil connections | ΔT = 100 K → EMF 7.55 mV | assumption |
| Wet: cell EMF | 1.97 V (1 × standard 1.970 V: Al³⁺/Al −1.662 V, Bi³⁺/Bi +0.308 V) | CRC electrochemical series; real cells are lower |
| Wet: electrolyte | ρ = 0.21 Ω·m (sea water), ε = 80 | UNESCO 1981 |
| Wet: double layer, charge transfer | 20 µF/cm², 10 Ω·cm² per electrode | Bard & Faulkner (typical); assumed |
| Plates | 1 mm Bi + 1 mm Al | assumption |
| Coil | copper; Wheeler inductance; self-capacitance = Knight's DAE capacitance of the solenoid (independent of N), plus (N − 1)·C_tt/4 between the strands for bifilar (adjacent turns at V/2); free-coil SRF from Knight's helical-line model; skin effect at f0 | Wheeler 1928; Knight 2016 §5, §11; Tesla US 512,340; Terman 1943 |
| Spectral line | Cu I 324.754 nm (air), 922.9 THz | NIST Handbook of Basic Atomic Spectroscopic Data |

## Dry (Seebeck) variant

5710 evaluations, 274 penalized (170 × invalid: coil too short for Wheeler's formula; 70 × invalid: wire too thick for the coil; 40 × invalid: plate gap not small against the plates; 6 × no-measurement: no resonance; 2 × invalid: wire longer than λ/10 at resonance). 63 non-dominated designs (highest Q first):

| # | turns | coil Ø | wire Ø | pitch | plate | gap | f0 | Q | stored | per volume | ordinary coil: f0 / Q / per volume |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 14 | 64.71 mm | 1.995 mm | 1.08×d | 52.5 mm | 1.269 mm | 3.669 MHz | 1.4e+03 | 1.123 fJ | 9.223 pJ/m³ | 6.704 MHz / 1.88e+03 / 9.223 pJ/m³ |
| 2 | 17 | 43.05 mm | 1.992 mm | 1.08×d | 47.73 mm | 1.277 mm | 4.761 MHz | 1.36e+03 | 1.216 fJ | 17.61 pJ/m³ | 7.823 MHz / 1.74e+03 / 17.61 pJ/m³ |
| 3 | 19 | 66.62 mm | 2 mm | 1.08×d | 62.21 mm | 1.231 mm | 2.145 MHz | 1.25e+03 | 3.19 fJ | 18.58 pJ/m³ | 3.164 MHz / 1.52e+03 / 18.58 pJ/m³ |
| 4 | 19 | 56.86 mm | 1.984 mm | 1.09×d | 104.2 mm | 1.265 mm | 2.199 MHz | 1.14e+03 | 5.532 fJ | 36.31 pJ/m³ | 2.738 MHz / 1.27e+03 / 36.31 pJ/m³ |
| 5 | 17 | 65.41 mm | 1.952 mm | 1.18×d | 99.78 mm | 1.221 mm | 1.964 MHz | 1.06e+03 | 7.992 fJ | 44.85 pJ/m³ | 2.247 MHz / 1.13e+03 / 44.85 pJ/m³ |
| 6 | 18 | 73.45 mm | 2 mm | 1.05×d | 121.5 mm | 1.263 mm | 1.233 MHz | 991 | 14.55 fJ | 64.36 pJ/m³ | 1.426 MHz / 1.06e+03 / 64.36 pJ/m³ |
| 7 | 18 | 62 mm | 1.991 mm | 1.17×d | 116.7 mm | 1.279 mm | 1.667 MHz | 980 | 12.37 fJ | 66.47 pJ/m³ | 1.82 MHz / 1.02e+03 / 66.47 pJ/m³ |
| 8 | 17 | 61.38 mm | 2 mm | 1.08×d | 150 mm | 1.3 mm | 1.552 MHz | 965 | 13.83 fJ | 70.42 pJ/m³ | 1.767 MHz / 1.03e+03 / 70.42 pJ/m³ |
| 9 | 18 | 69.82 mm | 1.997 mm | 1.05×d | 147.9 mm | 1.183 mm | 1.229 MHz | 962 | 16.5 fJ | 71.56 pJ/m³ | 1.392 MHz / 1.02e+03 / 71.56 pJ/m³ |
| 10 | 20 | 28.32 mm | 1.993 mm | 1.16×d | 96.58 mm | 1.342 mm | 4.378 MHz | 959 | 5.622 fJ | 85.35 pJ/m³ | 4.879 MHz / 1.01e+03 / 85.35 pJ/m³ |
| 11 | 18 | 53.31 mm | 2 mm | 1.10×d | 150 mm | 1.202 mm | 1.645 MHz | 927 | 14.83 fJ | 86.4 pJ/m³ | 1.843 MHz / 979 / 86.4 pJ/m³ |
| 12 | 18 | 55.23 mm | 1.753 mm | 1.07×d | 134.6 mm | 1.173 mm | 1.544 MHz | 882 | 14.93 fJ | 100.7 pJ/m³ | 1.705 MHz / 925 / 100.7 pJ/m³ |
| 13 | 20 | 52.37 mm | 1.766 mm | 1.09×d | 134.9 mm | 1.198 mm | 1.478 MHz | 865 | 15.87 fJ | 105.1 pJ/m³ | 1.615 MHz / 903 / 105.1 pJ/m³ |
| 14 | 18 | 51.71 mm | 1.808 mm | 1.18×d | 132.5 mm | 1.162 mm | 1.735 MHz | 857 | 15.39 fJ | 105.3 pJ/m³ | 1.84 MHz / 881 / 105.3 pJ/m³ |
| 15 | 21 | 15.27 mm | 1.797 mm | 1.05×d | 77.55 mm | 1.634 mm | 8.383 MHz | 855 | 3.536 fJ | 112.8 pJ/m³ | 9.671 MHz / 915 / 112.8 pJ/m³ |
| 16 | 20 | 36.05 mm | 1.993 mm | 1.17×d | 150 mm | 1.163 mm | 2.28 MHz | 822 | 15.4 fJ | 121.8 pJ/m³ | 2.398 MHz / 842 / 121.8 pJ/m³ |
| 17 | 24 | 11.56 mm | 1.813 mm | 1.06×d | 54.04 mm | 1.425 mm | 11.91 MHz | 807 | 2.382 fJ | 142.3 pJ/m³ | 14.28 MHz / 881 / 142.3 pJ/m³ |
| 18 | 13 | 42.63 mm | 1.846 mm | 1.08×d | 150 mm | 1.206 mm | 2.215 MHz | 802 | 20.04 fJ | 173.7 pJ/m³ | 2.317 MHz / 819 / 173.7 pJ/m³ |
| 19 | 10 | 38.69 mm | 2 mm | 1.08×d | 138.6 mm | 1.106 mm | 2.865 MHz | 796 | 22.1 fJ | 244.8 pJ/m³ | 2.938 MHz / 805 / 244.8 pJ/m³ |
| 20 | 19 | 33.75 mm | 1.888 mm | 1.08×d | 143.1 mm | 632.8 µm | 1.747 MHz | 707 | 29.44 fJ | 312.2 pJ/m³ | 1.804 MHz / 718 / 312.2 pJ/m³ |
| 21 | 10 | 5.019 mm | 872.1 µm | 1.05×d | 19.75 mm | 10 µm | 1.838 MHz | 117 | 983.7 fJ | 930 nJ/m³ | 1.838 MHz / 117 / 930 nJ/m³ |
| 22 | 11 | 5.316 mm | 1.004 mm | 1.07×d | 27.69 mm | 10 µm | 1.256 MHz | 103 | 1.932 pJ | 994.2 nJ/m³ | 1.256 MHz / 103 / 994.2 nJ/m³ |
| 23 | 10 | 5.006 mm | 924.9 µm | 1.06×d | 28.33 mm | 10 µm | 1.32 MHz | 97.9 | 2.026 pJ | 1.061 µJ/m³ | 1.32 MHz / 97.9 / 1.061 µJ/m³ |
| 24 | 10 | 5.011 mm | 830.5 µm | 1.06×d | 26.77 mm | 10 µm | 1.337 MHz | 97.2 | 1.809 pJ | 1.064 µJ/m³ | 1.337 MHz / 97.2 / 1.064 µJ/m³ |
| 25 | 10 | 5.034 mm | 680.1 µm | 1.06×d | 26.15 mm | 10 µm | 1.262 MHz | 91.5 | 1.726 pJ | 1.094 µJ/m³ | 1.263 MHz / 91.5 / 1.094 µJ/m³ |
| 26 | 10 | 5.011 mm | 737.4 µm | 1.07×d | 28.16 mm | 10 µm | 1.217 MHz | 90.4 | 2.001 pJ | 1.101 µJ/m³ | 1.217 MHz / 90.4 / 1.101 µJ/m³ |
| 27 | 10 | 5.012 mm | 821.6 µm | 1.08×d | 31.99 mm | 10 µm | 1.12 MHz | 87.3 | 2.583 pJ | 1.115 µJ/m³ | 1.12 MHz / 87.3 / 1.115 µJ/m³ |
| 28 | 10 | 5.019 mm | 785.8 µm | 1.06×d | 32.3 mm | 10 µm | 1.083 MHz | 86.3 | 2.63 pJ | 1.125 µJ/m³ | 1.083 MHz / 86.3 / 1.125 µJ/m³ |
| 29 | 10 | 5 mm | 557.5 µm | 1.05×d | 29.55 mm | 10 µm | 1.038 MHz | 79.7 | 2.204 pJ | 1.153 µJ/m³ | 1.039 MHz / 79.7 / 1.153 µJ/m³ |
| 30 | 10 | 5.016 mm | 495.6 µm | 1.05×d | 28.47 mm | 10 µm | 1.032 MHz | 77.2 | 2.045 pJ | 1.158 µJ/m³ | 1.032 MHz / 77.2 / 1.158 µJ/m³ |
| 31 | 10 | 5.003 mm | 580.9 µm | 1.05×d | 32.98 mm | 10 µm | 945.6 kHz | 76.3 | 2.745 pJ | 1.168 µJ/m³ | 945.7 kHz / 76.3 / 1.168 µJ/m³ |
| 32 | 10 | 5.01 mm | 473.1 µm | 1.05×d | 31.07 mm | 10 µm | 930.7 kHz | 72.4 | 2.436 pJ | 1.178 µJ/m³ | 930.8 kHz / 72.4 / 1.178 µJ/m³ |
| 33 | 10 | 5.009 mm | 479.3 µm | 1.06×d | 34.1 mm | 10 µm | 853.6 kHz | 69.2 | 2.934 pJ | 1.189 µJ/m³ | 853.6 kHz / 69.2 / 1.189 µJ/m³ |
| 34 | 10 | 5.004 mm | 498.4 µm | 1.06×d | 36.12 mm | 10 µm | 818.4 kHz | 68.1 | 3.291 pJ | 1.193 µJ/m³ | 818.4 kHz / 68.1 / 1.193 µJ/m³ |
| 35 | 10 | 5.008 mm | 458.4 µm | 1.06×d | 40.88 mm | 10 µm | 702.1 kHz | 61.6 | 4.213 pJ | 1.209 µJ/m³ | 702.1 kHz / 61.6 / 1.209 µJ/m³ |
| 36 | 11 | 5.641 mm | 954.8 µm | 1.05×d | 100.9 mm | 10 µm | 317.2 kHz | 51.8 | 25.68 pJ | 1.231 µJ/m³ | 317.2 kHz / 51.8 / 1.231 µJ/m³ |
| 37 | 10 | 5.476 mm | 724.3 µm | 1.05×d | 85.48 mm | 10 µm | 365.5 kHz | 51.4 | 18.44 pJ | 1.234 µJ/m³ | 365.5 kHz / 51.4 / 1.234 µJ/m³ |
| 38 | 10 | 6.784 mm | 967.1 µm | 1.05×d | 124.1 mm | 10 µm | 232.7 kHz | 50 | 38.87 pJ | 1.234 µJ/m³ | 232.7 kHz / 50 / 1.234 µJ/m³ |
| 39 | 10 | 5.476 mm | 853.3 µm | 1.05×d | 112.6 mm | 10.01 µm | 295.7 kHz | 46.6 | 31.95 pJ | 1.24 µJ/m³ | 295.7 kHz / 46.6 / 1.24 µJ/m³ |
| 40 | 10 | 5 mm | 775.3 µm | 1.09×d | 98.34 mm | 10 µm | 358 kHz | 46.1 | 24.39 pJ | 1.24 µJ/m³ | 358 kHz / 46.1 / 1.24 µJ/m³ |
| 41 | 10 | 5.728 mm | 879.4 µm | 1.05×d | 122.9 mm | 10 µm | 263.6 kHz | 45.5 | 38.06 pJ | 1.24 µJ/m³ | 263.6 kHz / 45.5 / 1.24 µJ/m³ |
| 42 | 10 | 5.483 mm | 929.1 µm | 1.05×d | 124 mm | 10 µm | 277.7 kHz | 45.1 | 38.77 pJ | 1.241 µJ/m³ | 277.7 kHz / 45.1 / 1.241 µJ/m³ |
| 43 | 10 | 7.413 mm | 759.1 µm | 1.05×d | 142.9 mm | 10 µm | 171.1 kHz | 43.9 | 51.51 pJ | 1.241 µJ/m³ | 171.1 kHz / 43.9 / 1.241 µJ/m³ |
| 44 | 10 | 5.499 mm | 766 µm | 1.05×d | 128.1 mm | 10 µm | 248.3 kHz | 41.9 | 41.36 pJ | 1.245 µJ/m³ | 248.3 kHz / 41.9 / 1.245 µJ/m³ |
| 45 | 10 | 6.059 mm | 795.8 µm | 1.05×d | 141.5 mm | 10 µm | 209.3 kHz | 41.7 | 50.53 pJ | 1.245 µJ/m³ | 209.3 kHz / 41.7 / 1.245 µJ/m³ |
| 46 | 10 | 6.046 mm | 695.4 µm | 1.05×d | 135 mm | 10 µm | 209.2 kHz | 40.8 | 45.96 pJ | 1.245 µJ/m³ | 209.2 kHz / 40.8 / 1.245 µJ/m³ |
| 47 | 10 | 5.436 mm | 770 µm | 1.05×d | 136.9 mm | 10.01 µm | 235.1 kHz | 40.2 | 47.27 pJ | 1.246 µJ/m³ | 235.1 kHz / 40.2 / 1.246 µJ/m³ |
| 48 | 10 | 5.44 mm | 704.9 µm | 1.05×d | 131.3 mm | 10 µm | 236.8 kHz | 40 | 43.53 pJ | 1.247 µJ/m³ | 236.8 kHz / 40 / 1.247 µJ/m³ |
| 49 | 10 | 5.016 mm | 767.9 µm | 1.05×d | 133.1 mm | 10 µm | 259.4 kHz | 39.5 | 44.71 pJ | 1.247 µJ/m³ | 259.4 kHz / 39.5 / 1.247 µJ/m³ |
| 50 | 10 | 5.475 mm | 728.8 µm | 1.05×d | 148.7 mm | 10 µm | 210.5 kHz | 37.8 | 55.82 pJ | 1.248 µJ/m³ | 210.5 kHz / 37.8 / 1.248 µJ/m³ |
| 51 | 10 | 5 mm | 691.2 µm | 1.05×d | 137.3 mm | 10 µm | 242 kHz | 37.5 | 47.59 pJ | 1.249 µJ/m³ | 242 kHz / 37.5 / 1.249 µJ/m³ |
| 52 | 10 | 5.208 mm | 405.4 µm | 1.05×d | 103.8 mm | 10 µm | 256.2 kHz | 28.8 | 27.17 pJ | 1.249 µJ/m³ | 256.2 kHz / 28.8 / 1.249 µJ/m³ |
| 53 | 10 | 5.413 mm | 479.4 µm | 1.05×d | 136.2 mm | 10 µm | 199.7 kHz | 28.2 | 46.83 pJ | 1.25 µJ/m³ | 199.7 kHz / 28.2 / 1.25 µJ/m³ |
| 54 | 10 | 5.201 mm | 497.7 µm | 1.05×d | 150 mm | 10 µm | 190 kHz | 27.2 | 56.78 pJ | 1.251 µJ/m³ | 190 kHz / 27.2 / 1.251 µJ/m³ |
| 55 | 10 | 5.001 mm | 474 µm | 1.05×d | 150 mm | 10 µm | 193.1 kHz | 25.4 | 56.78 pJ | 1.252 µJ/m³ | 193.1 kHz / 25.4 / 1.252 µJ/m³ |
| 56 | 10 | 5.001 mm | 474 µm | 1.05×d | 150 mm | 10 µm | 193.1 kHz | 25.4 | 56.78 pJ | 1.252 µJ/m³ | 193.1 kHz / 25.4 / 1.252 µJ/m³ |
| 57 | 11 | 5.007 mm | 391.1 µm | 1.09×d | 150 mm | 10 µm | 171.8 kHz | 18.1 | 56.78 pJ | 1.252 µJ/m³ | 171.8 kHz / 18.1 / 1.252 µJ/m³ |
| 58 | 10 | 5.046 mm | 205 µm | 1.44×d | 142.1 mm | 10 µm | 169.9 kHz | 6.09 | 50.93 pJ | 1.253 µJ/m³ | 169.9 kHz / 6.09 / 1.253 µJ/m³ |
| 59 | 11 | 5.015 mm | 181.9 µm | 1.74×d | 149 mm | 10 µm | 153.4 kHz | 4.23 | 56 pJ | 1.253 µJ/m³ | 153.4 kHz / 4.23 / 1.253 µJ/m³ |
| 60 | 12 | 5.07 mm | 126.7 µm | 1.77×d | 150 mm | 10 µm | 119.6 kHz | 1.77 | 56.78 pJ | 1.254 µJ/m³ | 119.6 kHz / 1.77 / 1.254 µJ/m³ |
| 61 | 10 | 5 mm | 112.6 µm | 2.08×d | 149.4 mm | 10 µm | 133.1 kHz | 1.25 | 56.3 pJ | 1.254 µJ/m³ | 133.1 kHz / 1.25 / 1.254 µJ/m³ |
| 62 | 11 | 5 mm | 109.6 µm | 1.71×d | 149.3 mm | 10 µm | 116.5 kHz | 1.19 | 56.23 pJ | 1.254 µJ/m³ | 116.5 kHz / 1.19 / 1.254 µJ/m³ |
| 63 | 10 | 5.049 mm | 103.2 µm | 1.97×d | 150 mm | 10 µm | 119.4 kHz | 0.894 | 56.78 pJ | 1.254 µJ/m³ | 119.4 kHz / 0.894 / 1.254 µJ/m³ |

**Highest Q** — 14 turns, L = 13.6 µH, coil self-capacitance 98.89 pF bifilar (ordinary would be 2.025 pF; ratio 48.83), free-coil SRF 34.39 MHz (Knight), coil resistance at f0 224 mΩ. Element EMF 7.55 mV. At the steady state no current flows (the plate capacitance blocks DC): the EMF only charges the plates, with time constant (R_int + R_coil)·C_plate = 8.88 ps; a switch-on transient shorter than that ends with the plates partly charged. Resonance 3.669 MHz is the n = 2.51506e+08 subharmonic of Cu I, offset 1.7 ppb (any frequency is within 1/(2n) = 1.99 ppb of some subharmonic).

  Switch-on transient over 545.1 µs (80020 steps): energy in from the thermal port 151.3 pJ; dissipated 151.3 pJ; stored at the end 1.117 fJ; integration mismatch -4.799 fJ; worst ledger residual 0; model-supplied 0 J. It rings at 3.68 MHz (resonance 3.669 MHz, difference 0.29 %).

**Highest energy per volume** — 10 turns, L = 582.1 nH, coil self-capacitance 1.79 pF bifilar (ordinary would be 162.4 fF; ratio 11.03), free-coil SRF 593.9 MHz (Knight), coil resistance at f0 318.3 mΩ. Element EMF 7.55 mV. At the steady state no current flows (the plate capacitance blocks DC): the EMF only charges the plates, with time constant (R_int + R_coil)·C_plate = 636.8 ns; a switch-on transient shorter than that ends with the plates partly charged. Resonance 119.4 kHz is the n = 7.7264e+09 subharmonic of Cu I, offset -0.0432 ppb (any frequency is within 1/(2n) = 0.0647 ppb of some subharmonic).

  Switch-on transient over 167.4 µs (824 steps): energy in from the thermal port 552.6 pJ; dissipated 496.3 pJ; stored at the end 56.78 pJ; integration mismatch -509.5 fJ; worst ledger residual 0; model-supplied 0 J. The ringing dies out within about two cycles (Q = 0.894).

## Wet (galvanic) variant

5710 evaluations, 707 penalized (271 × invalid: wire too thick for the coil; 213 × no-measurement: no resonance; 195 × invalid: coil too short for Wheeler's formula; 46 × invalid: plate gap not small against the plates). 44 non-dominated designs (highest Q first):

| # | turns | coil Ø | wire Ø | pitch | plate | gap | f0 | Q | stored | per volume | ordinary coil: f0 / Q / per volume |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 20 | 140.2 mm | 2 mm | 1.61×d | 5.614 mm | 50 µm | 11.6 kHz | 6.37 | 6.072 µJ | 5.752 mJ/m³ | 11.6 kHz / 6.37 / 5.752 mJ/m³ |
| 2 | 20 | 142.5 mm | 1.976 mm | 1.53×d | 5.802 mm | 50 µm | 10.92 kHz | 6.36 | 6.488 µJ | 6.32 mJ/m³ | 10.92 kHz / 6.36 / 6.32 mJ/m³ |
| 3 | 19 | 136.6 mm | 1.995 mm | 1.54×d | 5.719 mm | 50 µm | 11.93 kHz | 6.36 | 6.299 µJ | 6.926 mJ/m³ | 11.93 kHz / 6.36 / 6.926 mJ/m³ |
| 4 | 19 | 135.3 mm | 1.975 mm | 1.45×d | 6.04 mm | 50 µm | 11.18 kHz | 6.36 | 7.029 µJ | 8.413 mJ/m³ | 11.18 kHz / 6.36 / 8.413 mJ/m³ |
| 5 | 19 | 122.3 mm | 1.982 mm | 1.56×d | 5.829 mm | 50 µm | 12.73 kHz | 6.31 | 6.541 µJ | 8.908 mJ/m³ | 12.73 kHz / 6.31 / 8.908 mJ/m³ |
| 6 | 20 | 115.9 mm | 1.983 mm | 1.56×d | 5.85 mm | 50 µm | 12.74 kHz | 6.3 | 6.59 µJ | 9.461 mJ/m³ | 12.74 kHz / 6.3 / 9.461 mJ/m³ |
| 7 | 19 | 112.1 mm | 1.98 mm | 1.48×d | 6.09 mm | 50 µm | 12.84 kHz | 6.29 | 7.141 µJ | 12.13 mJ/m³ | 12.84 kHz / 6.29 / 12.13 mJ/m³ |
| 8 | 19 | 85.29 mm | 1.983 mm | 1.46×d | 5.703 mm | 50 µm | 16.97 kHz | 5.86 | 6.253 µJ | 18.32 mJ/m³ | 16.97 kHz / 5.86 / 18.32 mJ/m³ |
| 9 | 10 | 11.46 mm | 2 mm | 1.05×d | 48.54 mm | 50 µm | 14.88 kHz | 5.11 | 451.6 µJ | 55.74 J/m³ | 14.88 kHz / 5.11 / 55.74 J/m³ |
| 10 | 10 | 11.84 mm | 2 mm | 1.05×d | 58.36 mm | 50 µm | 11.99 kHz | 5.05 | 652.5 µJ | 62.48 J/m³ | 11.99 kHz / 5.05 / 62.48 J/m³ |
| 11 | 10 | 11.94 mm | 2 mm | 1.05×d | 59.05 mm | 50 µm | 11.76 kHz | 5.04 | 668.1 µJ | 62.68 J/m³ | 11.76 kHz / 5.04 / 62.68 J/m³ |
| 12 | 10 | 11.62 mm | 2 mm | 1.05×d | 58.85 mm | 50 µm | 12.1 kHz | 5.04 | 663.4 µJ | 63.5 J/m³ | 12.1 kHz / 5.04 / 63.5 J/m³ |
| 13 | 10 | 11.66 mm | 2 mm | 1.05×d | 59.07 mm | 50 µm | 12.02 kHz | 5.04 | 668.4 µJ | 63.51 J/m³ | 12.02 kHz / 5.04 / 63.51 J/m³ |
| 14 | 10 | 11.64 mm | 2 mm | 1.05×d | 59.11 mm | 50 µm | 12.02 kHz | 5.04 | 669.3 µJ | 63.59 J/m³ | 12.02 kHz / 5.04 / 63.59 J/m³ |
| 15 | 10 | 11.58 mm | 2 mm | 1.05×d | 59.03 mm | 50 µm | 12.1 kHz | 5.04 | 667.4 µJ | 63.73 J/m³ | 12.1 kHz / 5.04 / 63.73 J/m³ |
| 16 | 10 | 11.56 mm | 2 mm | 1.05×d | 59.04 mm | 50 µm | 12.12 kHz | 5.04 | 667.9 µJ | 63.8 J/m³ | 12.12 kHz / 5.04 / 63.8 J/m³ |
| 17 | 10 | 11.56 mm | 2 mm | 1.05×d | 59.06 mm | 50 µm | 12.11 kHz | 5.04 | 668.2 µJ | 63.82 J/m³ | 12.11 kHz / 5.04 / 63.82 J/m³ |
| 18 | 10 | 11.52 mm | 2 mm | 1.05×d | 59.02 mm | 50 µm | 12.16 kHz | 5.04 | 667.2 µJ | 63.88 J/m³ | 12.16 kHz / 5.04 / 63.88 J/m³ |
| 19 | 10 | 11.52 mm | 2 mm | 1.05×d | 59.09 mm | 50 µm | 12.14 kHz | 5.04 | 668.9 µJ | 63.95 J/m³ | 12.14 kHz / 5.04 / 63.95 J/m³ |
| 20 | 10 | 11.51 mm | 2 mm | 1.05×d | 59.1 mm | 50 µm | 12.15 kHz | 5.04 | 669.1 µJ | 63.99 J/m³ | 12.15 kHz / 5.04 / 63.99 J/m³ |
| 21 | 10 | 11.44 mm | 2 mm | 1.05×d | 59.16 mm | 50 µm | 12.21 kHz | 5.03 | 670.5 µJ | 64.25 J/m³ | 12.21 kHz / 5.03 / 64.25 J/m³ |
| 22 | 10 | 10.78 mm | 2 mm | 1.05×d | 59.01 mm | 50 µm | 12.92 kHz | 5.01 | 667 µJ | 66.11 J/m³ | 12.92 kHz / 5.01 / 66.11 J/m³ |
| 23 | 10 | 10.49 mm | 2 mm | 1.05×d | 59.09 mm | 50 µm | 13.22 kHz | 5 | 668.9 µJ | 67.03 J/m³ | 13.22 kHz / 5 / 67.03 J/m³ |
| 24 | 10 | 11.56 mm | 2 mm | 1.05×d | 66.21 mm | 50 µm | 10.8 kHz | 4.9 | 839.4 µJ | 68.2 J/m³ | 10.8 kHz / 4.9 / 68.2 J/m³ |
| 25 | 10 | 11.4 mm | 2 mm | 1.05×d | 67.05 mm | 50 µm | 10.79 kHz | 4.89 | 860.6 µJ | 69.07 J/m³ | 10.79 kHz / 4.89 / 69.07 J/m³ |
| 26 | 10 | 10.44 mm | 1.949 mm | 1.05×d | 65.43 mm | 52.08 µm | 11.86 kHz | 4.78 | 818.9 µJ | 71.29 J/m³ | 11.86 kHz / 4.78 / 71.29 J/m³ |
| 27 | 10 | 11.65 mm | 2 mm | 1.05×d | 74.64 mm | 50 µm | 9.497 kHz | 4.69 | 1.066 mJ | 72.07 J/m³ | 9.497 kHz / 4.69 / 72.07 J/m³ |
| 28 | 10 | 11.77 mm | 2 mm | 1.05×d | 76.04 mm | 50 µm | 9.238 kHz | 4.65 | 1.106 mJ | 72.39 J/m³ | 9.238 kHz / 4.65 / 72.39 J/m³ |
| 29 | 10 | 10.39 mm | 2 mm | 1.06×d | 78.7 mm | 50 µm | 10.01 kHz | 4.65 | 1.184 mJ | 76.48 J/m³ | 10.01 kHz / 4.65 / 76.48 J/m³ |
| 30 | 10 | 9.525 mm | 1.885 mm | 1.05×d | 81.75 mm | 50 µm | 10.17 kHz | 4.46 | 1.276 mJ | 80.11 J/m³ | 10.17 kHz / 4.46 / 80.11 J/m³ |
| 31 | 10 | 8.944 mm | 1.734 mm | 1.05×d | 85.76 mm | 50 µm | 9.893 kHz | 4.17 | 1.401 mJ | 83.08 J/m³ | 9.893 kHz / 4.17 / 83.08 J/m³ |
| 32 | 10 | 8.707 mm | 1.73 mm | 1.05×d | 85.09 mm | 52.56 µm | 10.21 kHz | 4.12 | 1.379 mJ | 83.23 J/m³ | 10.21 kHz / 4.12 / 83.23 J/m³ |
| 33 | 10 | 8.2 mm | 1.493 mm | 1.05×d | 80.88 mm | 50.88 µm | 10.67 kHz | 3.86 | 1.243 mJ | 84.65 J/m³ | 10.67 kHz / 3.86 / 84.65 J/m³ |
| 34 | 10 | 7.575 mm | 1.491 mm | 1.05×d | 83 mm | 50.89 µm | 11.16 kHz | 3.83 | 1.309 mJ | 85.9 J/m³ | 11.16 kHz / 3.83 / 85.9 J/m³ |
| 35 | 10 | 7.75 mm | 1.498 mm | 1.05×d | 97.58 mm | 50.26 µm | 9.287 kHz | 3.54 | 1.802 mJ | 87.13 J/m³ | 9.287 kHz / 3.54 / 87.13 J/m³ |
| 36 | 10 | 7.695 mm | 1.494 mm | 1.05×d | 99.96 mm | 50 µm | 9.111 kHz | 3.49 | 1.89 mJ | 87.38 J/m³ | 9.111 kHz / 3.49 / 87.38 J/m³ |
| 37 | 10 | 7.628 mm | 1.492 mm | 1.05×d | 104.3 mm | 50.87 µm | 8.79 kHz | 3.38 | 2.053 mJ | 87.66 J/m³ | 8.79 kHz / 3.38 / 87.66 J/m³ |
| 38 | 10 | 7.575 mm | 1.491 mm | 1.05×d | 106.5 mm | 50.89 µm | 8.66 kHz | 3.34 | 2.139 mJ | 87.83 J/m³ | 8.66 kHz / 3.34 / 87.83 J/m³ |
| 39 | 10 | 7.645 mm | 1.492 mm | 1.05×d | 107.4 mm | 50 µm | 8.511 kHz | 3.33 | 2.176 mJ | 87.85 J/m³ | 8.511 kHz / 3.33 / 87.85 J/m³ |
| 40 | 10 | 7.558 mm | 1.491 mm | 1.05×d | 111.7 mm | 50.92 µm | 8.26 kHz | 3.23 | 2.351 mJ | 88.05 J/m³ | 8.26 kHz / 3.23 / 88.05 J/m³ |
| 41 | 10 | 7.576 mm | 1.493 mm | 1.05×d | 119.8 mm | 50.78 µm | 7.674 kHz | 3.08 | 2.696 mJ | 88.28 J/m³ | 7.674 kHz / 3.08 / 88.28 J/m³ |
| 42 | 10 | 7.552 mm | 1.48 mm | 1.05×d | 124.1 mm | 50.98 µm | 7.393 kHz | 2.97 | 2.888 mJ | 88.35 J/m³ | 7.393 kHz / 2.97 / 88.35 J/m³ |
| 43 | 10 | 5 mm | 934.4 µm | 1.05×d | 69.62 mm | 51.93 µm | 15.9 kHz | 2.74 | 915.7 µJ | 89.39 J/m³ | 15.9 kHz / 2.74 / 89.39 J/m³ |
| 44 | 10 | 5 mm | 931.6 µm | 1.05×d | 72.28 mm | 50.12 µm | 15.26 kHz | 2.72 | 985.9 µJ | 89.57 J/m³ | 15.26 kHz / 2.72 / 89.57 J/m³ |

**Highest Q** — 20 turns, L = 60.71 µH, coil self-capacitance 158.2 pF bifilar (ordinary would be 4.402 pF; ratio 35.93), free-coil SRF 11.06 MHz (Knight), coil resistance at f0 47.12 mΩ. Element EMF 1.97 V. At the steady state the cell drives 30.86 mA through the coil; source power 60.79 mW, all of it dissipated (60.79 mW). Aluminium plate capacity 912.9 C (0.254 Ah): at the steady-state current it lasts 8h13m4s. Resonance 11.6 kHz is the n = 7.95693e+10 subharmonic of Cu I, offset 0.00451 ppb (any frequency is within 1/(2n) = 0.00628 ppb of some subharmonic).

  Switch-on transient over 1.724 ms (832 steps): energy in from the chemical port 145 µJ; dissipated 110.8 µJ; stored at the end 6.071 µJ; integration mismatch -36.2 nJ; worst ledger residual 0; model-supplied 0 J. It rings at 11.48 kHz (resonance 11.6 kHz, difference -1 %).

**Highest energy per volume** — 10 turns, L = 204.5 nH, coil self-capacitance 8.163 pF bifilar (ordinary would be 191.4 fF; ratio 42.66), free-coil SRF 997.1 MHz (Knight), coil resistance at f0 3.872 mΩ. Element EMF 1.97 V. At the steady state the cell drives 5.068 A through the coil; source power 9.984 W, all of it dissipated (9.984 W). Aluminium plate capacity 151.3 kC (42 Ah): at the steady-state current it lasts 8h17m40s. Resonance 15.26 kHz is the n = 6.04748e+10 subharmonic of Cu I, offset 0.00731 ppb (any frequency is within 1/(2n) = 0.00827 ppb of some subharmonic).

  Switch-on transient over 1.311 ms (832 steps): energy in from the chemical port 16.83 mJ; dissipated 14.07 mJ; stored at the end 985.9 µJ; integration mismatch -5.797 µJ; worst ledger residual 0; model-supplied 0 J. The ringing dies out within about two cycles (Q = 2.72).

## Thermopile (Seebeck, n pairs) variant

5710 evaluations, 389 penalized (189 × invalid: thermopile legs must be at least 5 diameters long (1-D conduction); 109 × invalid: coil too short for Wheeler's formula; 45 × invalid: wire longer than λ/10 at resonance; 30 × invalid: plate gap not small against the plates; 18 × invalid: wire too thick for the coil). 23 non-dominated designs (highest Q first):

| # | turns | coil Ø | wire Ø | pitch | plate | gap | pairs | leg Ø × length | f0 | Q | stored | per volume | ordinary coil: f0 / Q / per volume |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 26 | 74.27 mm | 1.901 mm | 1.48×d | 22.16 mm | 811.7 µm | 6 | 1.958 mm × 15.41 mm | 2.112 MHz | 1.2e+03 | 16.52 fJ | 48.14 pJ/m³ | em: outside model validity: wire length 6.07 m exceeds λ/10 = 4.75 m at the resonance 6.317e+06 Hz (not quasi-static) |
| 2 | 31 | 41.99 mm | 1.898 mm | 1.10×d | 37.67 mm | 1.204 mm | 8 | 2 mm × 24.44 mm | 2.563 MHz | 1.13e+03 | 56.99 fJ | 536.2 pJ/m³ | 6.227 MHz / 1.51e+03 / 536.2 pJ/m³ |
| 3 | 30 | 38.28 mm | 1.764 mm | 1.21×d | 22.41 mm | 877.7 µm | 9 | 1.965 mm × 15.48 mm | 3.437 MHz | 1.11e+03 | 51.55 fJ | 606.6 pJ/m³ | 8.171 MHz / 1.54e+03 / 606.6 pJ/m³ |
| 4 | 28 | 61.2 mm | 2 mm | 1.13×d | 67.07 mm | 909.8 µm | 6 | 2 mm × 17.36 mm | 1.448 MHz | 1.07e+03 | 134.6 fJ | 616.8 pJ/m³ | 2.444 MHz / 1.26e+03 / 616.8 pJ/m³ |
| 5 | 28 | 86.32 mm | 1.584 mm | 1.14×d | 77.83 mm | 1.821 mm | 11 | 1.554 mm × 17.85 mm | 1.013 MHz | 1.02e+03 | 299.1 fJ | 878.6 pJ/m³ | 2.1 MHz / 1.21e+03 / 878.6 pJ/m³ |
| 6 | 30 | 34.67 mm | 2 mm | 1.21×d | 43.55 mm | 872.7 µm | 9 | 1.949 mm × 15.6 mm | 3.483 MHz | 1.01e+03 | 171.6 fJ | 2.016 nJ/m³ | 5.267 MHz / 1.08e+03 / 2.016 nJ/m³ |
| 7 | 30 | 41.38 mm | 1.746 mm | 1.21×d | 53.76 mm | 696.3 µm | 8 | 1.934 mm × 15.74 mm | 2.371 MHz | 931 | 213.6 fJ | 2.053 nJ/m³ | 3.404 MHz / 1e+03 / 2.053 nJ/m³ |
| 8 | 28 | 5.3 mm | 499.6 µm | 1.05×d | 147.3 mm | 10 µm | 5000 | 50 µm × 21.8 mm | 19.8 MHz | 232 | 1.369 mJ | 30.79 J/m³ | em: outside model validity: wire length 0.466 m exceeds λ/10 = 0.105 m at the resonance 2.858e+08 Hz (not quasi-static) |
| 9 | 14 | 5.496 mm | 272.5 µm | 1.11×d | 146.6 mm | 10 µm | 5000 | 50 µm × 26.76 mm | 43.35 MHz | 215 | 1.356 mJ | 30.92 J/m³ | em: outside model validity: wire length 0.242 m exceeds λ/10 = 0.0717 m at the resonance 4.181e+08 Hz (not quasi-static) |
| 10 | 17 | 5.498 mm | 438.8 µm | 1.11×d | 149.4 mm | 10 µm | 5000 | 50 µm × 18.86 mm | 36.57 MHz | 212 | 1.407 mJ | 30.96 J/m³ | em: outside model validity: wire length 0.294 m exceeds λ/10 = 0.0733 m at the resonance 4.091e+08 Hz (not quasi-static) |
| 11 | 14 | 5 mm | 243.8 µm | 1.05×d | 147.8 mm | 10 µm | 5000 | 50 µm × 19.3 mm | 37.33 MHz | 188 | 1.378 mJ | 31.05 J/m³ | em: outside model validity: wire length 0.22 m exceeds λ/10 = 0.0666 m at the resonance 4.5e+08 Hz (not quasi-static) |
| 12 | 17 | 5.45 mm | 179.1 µm | 1.11×d | 146.9 mm | 10 µm | 5000 | 50 µm × 19.43 mm | 27.85 MHz | 150 | 1.362 mJ | 31.05 J/m³ | em: outside model validity: wire length 0.291 m exceeds λ/10 = 0.0922 m at the resonance 3.253e+08 Hz (not quasi-static) |
| 13 | 14 | 5.029 mm | 359.8 µm | 1.05×d | 148.5 mm | 10 µm | 4996 | 50.82 µm × 13.53 mm | 54.99 MHz | 148 | 1.389 mJ | 31.05 J/m³ | em: outside model validity: wire length 0.221 m exceeds λ/10 = 0.0601 m at the resonance 4.988e+08 Hz (not quasi-static) |
| 14 | 22 | 5.334 mm | 241.9 µm | 1.19×d | 150 mm | 10 µm | 5000 | 50 µm × 14.6 mm | 28.53 MHz | 124 | 1.419 mJ | 31.07 J/m³ | em: outside model validity: wire length 0.369 m exceeds λ/10 = 0.0972 m at the resonance 3.084e+08 Hz (not quasi-static) |
| 15 | 16 | 5.006 mm | 243 µm | 1.05×d | 136.4 mm | 10 µm | 5000 | 51.4 µm × 13.08 mm | 44.28 MHz | 115 | 1.174 mJ | 31.08 J/m³ | em: outside model validity: wire length 0.252 m exceeds λ/10 = 0.0734 m at the resonance 4.086e+08 Hz (not quasi-static) |
| 16 | 19 | 5 mm | 175.2 µm | 1.14×d | 148.9 mm | 10 µm | 4998 | 50 µm × 15.73 mm | 47.35 MHz | 95.3 | 1.398 mJ | 31.09 J/m³ | em: outside model validity: wire length 0.298 m exceeds λ/10 = 0.0889 m at the resonance 3.373e+08 Hz (not quasi-static) |
| 17 | 24 | 5.029 mm | 182 µm | 1.05×d | 136.3 mm | 10 µm | 5000 | 50.88 µm × 12.59 mm | 27.33 MHz | 88.5 | 1.173 mJ | 31.09 J/m³ | em: outside model validity: wire length 0.379 m exceeds λ/10 = 0.107 m at the resonance 2.8e+08 Hz (not quasi-static) |
| 18 | 12 | 5.014 mm | 149.7 µm | 1.25×d | 142 mm | 10 µm | 4999 | 50 µm × 13.51 mm | 83.65 MHz | 87.3 | 1.272 mJ | 31.13 J/m³ | em: outside model validity: wire length 0.189 m exceeds λ/10 = 0.0666 m at the resonance 4.502e+08 Hz (not quasi-static) |
| 19 | 16 | 5.032 mm | 178.5 µm | 1.27×d | 140.4 mm | 10 µm | 5000 | 50 µm × 10.84 mm | 70.2 MHz | 65.9 | 1.243 mJ | 31.16 J/m³ | em: outside model validity: wire length 0.253 m exceeds λ/10 = 0.0765 m at the resonance 3.919e+08 Hz (not quasi-static) |
| 20 | 14 | 5 mm | 178.1 µm | 1.32×d | 141.2 mm | 10 µm | 5000 | 51.22 µm × 10.64 mm | 87.8 MHz | 62.2 | 1.258 mJ | 31.16 J/m³ | em: outside model validity: wire length 0.22 m exceeds λ/10 = 0.0683 m at the resonance 4.386e+08 Hz (not quasi-static) |
| 21 | 20 | 5.035 mm | 171.8 µm | 1.55×d | 149 mm | 10 µm | 5000 | 50 µm × 10.69 mm | 66.66 MHz | 56.8 | 1.4 mJ | 31.16 J/m³ | em: outside model validity: wire length 0.316 m exceeds λ/10 = 0.0859 m at the resonance 3.491e+08 Hz (not quasi-static) |
| 22 | 45 | 5.08 mm | 105.2 µm | 1.05×d | 150 mm | 10 µm | 5000 | 50 µm × 1.659 mm | 6.449 MHz | 17.7 | 1.419 mJ | 31.29 J/m³ | em: outside model validity: wire length 0.718 m exceeds λ/10 = 0.199 m at the resonance 1.507e+08 Hz (not quasi-static) |
| 23 | 33 | 5.038 mm | 100 µm | 1.05×d | 150 mm | 10 µm | 5000 | 50 µm × 1.57 mm | 9.532 MHz | 17 | 1.419 mJ | 31.31 J/m³ | em: outside model validity: wire length 0.522 m exceeds λ/10 = 0.16 m at the resonance 1.871e+08 Hz (not quasi-static) |

**Highest Q** — 26 turns, L = 34.49 µH, coil self-capacitance 148.5 pF bifilar (ordinary would be 2.302 pF; ratio 64.5), free-coil SRF 20.05 MHz (Knight), coil resistance at f0 380.3 mΩ. Element EMF 45.3 mV. At the steady state no current flows (the plate capacitance blocks DC): the EMF only charges the plates, with time constant (R_int + R_coil)·C_plate = 6.795 ps; a switch-on transient shorter than that ends with the plates partly charged. Thermopile: 6 pairs, legs 1.958 mm × 15.41 mm, internal resistance 41.73 mΩ; holding ΔT = 100 K costs 28.73 W of heat conducted through the legs (not part of the electrical ledger). Resonance 2.112 MHz is the n = 4.36879e+08 subharmonic of Cu I, offset 0.753 ppb (any frequency is within 1/(2n) = 1.14 ppb of some subharmonic).

  Switch-on transient over 946.8 µs (80021 steps): energy in from the thermal port 2.536 pJ; dissipated 2.52 pJ; stored at the end 16.51 fJ; integration mismatch -15.7 aJ; worst ledger residual 0; model-supplied 0 J. It rings at 2.119 MHz (resonance 2.112 MHz, difference 0.29 %).

**Highest energy per volume** — 33 turns, L = 4.747 µH, coil self-capacitance 58.73 pF bifilar (ordinary would be 152.5 fF; ratio 385.2), free-coil SRF 208.2 MHz (Knight), coil resistance at f0 1.322 Ω. Element EMF 37.75 V. At the steady state no current flows (the plate capacitance blocks DC): the EMF only charges the plates, with time constant (R_int + R_coil)·C_plate = 10.49 ms; a switch-on transient shorter than that ends with the plates partly charged. Thermopile: 5000 pairs, legs 50 µm × 1.57 mm, internal resistance 5.265 kΩ; holding ΔT = 100 K costs 153.1 W of heat conducted through the legs (not part of the electrical ledger). Resonance 9.532 MHz is the n = 9.682e+07 subharmonic of Cu I, offset 1.39 ppb (any frequency is within 1/(2n) = 5.16 ppb of some subharmonic).

  Switch-on transient over 5.366 µs (2059 steps): energy in from the thermal port 1.452 µJ; dissipated 1.451 µJ; stored at the end 492.9 pJ; integration mismatch -740.3 fJ; worst ledger residual 0; model-supplied 0 J. It rings at 9.51 MHz (resonance 9.532 MHz, difference -0.23 %).

## Reading the results

- **dry (Seebeck), bifilar against ordinary.** On 20 of 63 front designs the bifilar winding lowers the resonance by more than 0.1 %; on 0 it raises Q by more than 0.1 %. The stored energy at the steady state is the same for both windings: at DC no voltage stands across the coil's turn-to-turn capacitance, so the winding style changes the resonance, not the stored energy.
- **dry (Seebeck):** the highest energy per volume sits at the edge of the allowed range for turns, plate_side_m, gap_m, dielectric_eps; a wider range would move it further, so that optimum is set by the chosen limits.
- **dry (Seebeck), physical limit.** The only store is the field in the gap, ½·ε·(EMF/gap)², diluted by the plates: for the best design 1.255 µJ/m³, against 1.254 µJ/m³ simulated (coil volume adds to the denominator). With a millivolt-level Seebeck EMF the energy per volume is necessarily microscopic; a thermopile of many junctions in series, or a larger ΔT, raises it as EMF².
- **wet (galvanic), bifilar against ordinary.** On 0 of 44 front designs the bifilar winding lowers the resonance by more than 0.1 %; on 0 it raises Q by more than 0.1 %. The stored energy at the steady state is the same for both windings: at DC no voltage stands across the coil's turn-to-turn capacitance, so the winding style changes the resonance, not the stored energy.
- **wet (galvanic):** the highest energy per volume sits at the edge of the allowed range for turns, coil_diameter_m, pitch_ratio; a wider range would move it further, so that optimum is set by the chosen limits.
- **Wet, what limits it.** The stored energy is mostly ½·L·I² from the steady cell current; the current is set by the assumed charge-transfer resistance (10 Ω·cm² per electrode) and reaches 5.068 A (97 mA/cm²) in the best design. A real aluminium electrode passivates well below such current densities, so these numbers are upper bounds until the cell is measured. The aluminium plate's charge lasts the same few hours for every design because both capacity and current scale with plate area.
- **thermopile (Seebeck, n pairs), bifilar against ordinary.** On 6 of 23 front designs the bifilar winding lowers the resonance by more than 0.1 %; on 0 it raises Q by more than 0.1 %. The stored energy at the steady state is the same for both windings: at DC no voltage stands across the coil's turn-to-turn capacitance, so the winding style changes the resonance, not the stored energy.
- **thermopile (Seebeck, n pairs):** the highest energy per volume sits at the edge of the allowed range for wire_diameter_m, pitch_ratio, plate_side_m, gap_m, dielectric_eps, pairs, leg_diameter_m; a wider range would move it further, so that optimum is set by the chosen limits.
- **thermopile (Seebeck, n pairs), physical limit.** The only store is the field in the gap, ½·ε·(EMF/gap)², diluted by the plates: for the best design 31.39 J/m³, against 31.31 J/m³ simulated (coil volume adds to the denominator). With 5000 pairs the EMF is 37.75 V, 5000 times one junction's, and the stored energy rises with its square; the legs' heat leak (153.1 W) is the price of holding ΔT.
- Energy accounting: 0 evaluated designs failed the operating-point ledger check. Over the 6 switch-on transients: worst per-point ledger residual 0 (relative to the run's peak power), worst integration mismatch 0.00092 of the energy taken in, model-supplied energy 0 J. So all stored and dissipated energy is accounted for by the element's declared source — heat for the dry variant, the aluminium plate's chemistry for the wet one — and nothing else.
- The ordinary coil's self-capacitance is Knight's DAE value, set by the solenoid's length and diameter and not by its turn count; the bifilar winding adds the strand-to-strand capacitance (N − 1)·C_tt/4, so the bifilar/ordinary ratio is far below Tesla's idealized N²/4 for short coils and approaches it only when the strand coupling dominates. The inductance is unchanged.
- The strand coupling is the two-wire formula with adjacent turns at V/2, a first approximation until Paul's coupled-line model (CLAUDE.md §3e); the coil is lumped (λ/10 check), so f0 must stay below the coil's own self-resonance.
- The neutrino channel is not yet computed (the environment model, M9k); it is listed as not modeled.
