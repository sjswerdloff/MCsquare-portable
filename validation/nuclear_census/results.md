
## water 100 MeV

10 runs with nuclear on and 10 with nuclear off, 1000000 primaries each, 8 threads.

**Controls**

- nuclear off: largest of 86 nuclear counters and sums over 10 runs = 0; nuclear on, smallest inelastic count in a run = 88847
- independent sums, largest difference over 20 runs: family sums 0; pops 0; ends 0; steps 0; open families 0; anomalous lanes 0; families vs engine 0; family histogram 0
- on-the-spot nuclear energy, six parts summed where they arise against the total summed from the return value: 9.67e-12 MeV per primary; depth-radius tallies against the scored totals: 7.53e-12 MeV per primary
- census scored 97.69318 MeV per primary; engine Energy grid 97.69318; difference +0.00000 (+0.0000%)

**Nuclear interactions per primary** (calls of `Compute_Nuclear_interaction`; count = events simulated, weighted = sum of the projectile's weight)

| Projectile | Elastic on hydrogen | Elastic on a heavier nucleus | Inelastic | No interaction | Inelastic, weighted |
|---|---|---|---|---|---|
| primary proton | 0.02877 ± 0.00004 | 0.22789 ± 0.00015 | 0.08920 ± 0.00010 | 0.00023 ± 0.00001 | 0.08920 ± 0.00010 |
| secondary proton | 0.00053 ± 0.00000 | 0.00719 ± 0.00003 | 0.00109 ± 0.00001 | 0.00002 ± 0.00000 | 0.00142 ± 0.00002 |
| deuteron | 0.00029 ± 0.00000 | 0.00364 ± 0.00001 | 0.00060 ± 0.00001 | 0.00001 ± 0.00000 | 0.00014 ± 0.00000 |
| alpha | 0.00000 ± 0.00000 | 0.00008 ± 0.00000 | 0.00001 ± 0.00000 | 0.00000 ± 0.00000 | 0.00000 ± 0.00000 |
| all | 0.02959 ± 0.00004 | 0.23880 ± 0.00019 | 0.09090 ± 0.00011 | 0.00026 ± 0.00001 | |

Elastic, both kinds, all projectiles: 0.26839 ± 0.00021. Inelastic, all projectiles: 0.09090 ± 0.00011.

**Secondaries followed per primary**

| Type | Followed (count) | Sum of weights | Mean weight | Share born in generation 1 / 2 / 3 / 4+ |
|---|---|---|---|---|
| p | 0.11789 ± 0.00010 | 0.14670 ± 0.00014 | 1.2444 | 0.9791 / 0.0208 / 0.00015 / 0.000000 |
| d | 0.08695 ± 0.00010 | 0.01683 ± 0.00002 | 0.1936 | 0.9835 / 0.0164 / 0.00009 / 0.000000 |
| a | 0.08517 ± 0.00010 | 0.06214 ± 0.00007 | 0.7296 | 0.9810 / 0.0188 / 0.00012 / 0.000000 |

Of the secondary protons, 0.02918 ± 0.00004 per primary are recoil protons of elastic scattering on hydrogen. All types together: 0.29001 ± 0.00030 per primary.

**Family of one primary** (10000000 families). Size = secondaries followed, the primary not counted.

| Size | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10+ | max seen |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Families | 8830227 | 273374 | 109618 | 762047 | 12086 | 3367 | 9007 | 163 | 38 | 72 | 1 | 10 |
| Share | 8.83e-01 | 2.73e-02 | 1.10e-02 | 7.62e-02 | 1.21e-03 | 3.37e-04 | 9.01e-04 | 1.63e-05 | 3.80e-06 | 7.20e-06 | 1.00e-07 | |

| Deepest generation in the family | 0 | 1 | 2 | 3 | 4 | 5 | 6+ | max seen |
|---|---|---|---|---|---|---|---|---|
| Families | 8830227 | 1145153 | 24444 | 176 | 0 | 0 | 0 | 3 |

| Most members alive at once (waiting or in flight, primary included) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8+ | max seen |
|---|---|---|---|---|---|---|---|---|---|
| Families | 8830227 | 275478 | 108986 | 777276 | 7028 | 993 | 11 | 1 | 8 |

Most inelastic interactions in one family: 3; most elastic: 6.

**Buffer `HadronToSimulate[150]`** (one per thread; primaries wait in it too, 16 are generated at a time)

- Largest number waiting at once: 24 of 150 (nuclear off: 16). Highest slot written: 23. Pushes to slot 150 or beyond: 0.
- Largest number of secondaries waiting at once (buffer minus waiting primaries): 11.
- Secondaries waiting, sampled after every vector step: none 0.8776 of steps; 0.99 quantile = 3, 0.999 quantile = 4, 0.9999 quantile = 6, 0.999999 quantile = 8.
- Buffer depth after a vector step, share of steps: ≥16: 1.24e-02, ≥18: 1.10e-03, ≥20: 4.53e-05, ≥24: 4.37e-08, ≥28: 0.00e+00, ≥32: 0.00e+00.

**Secondaries at birth**

| Type | Mean energy, MeV | Quantiles 10% / 50% / 90% / 99%, MeV | Max, MeV | Energy at which the range in water is 1 mm, MeV | Share with range in water under 1 mm | Share whose track was under 1 mm | Share that ended within 1 mm of birth | Median track, mm |
|---|---|---|---|---|---|---|---|---|
| p | 19.457 ± 0.017 | 2.42 / 12.10 / 48.86 / 80.85 | 99.9 | 8.93 | 0.4077 ± 0.0005 | 0.4088 ± 0.0005 | 0.4090 ± 0.0005 | 1.71 |
| d | 22.869 ± 0.019 | 2.83 / 15.14 / 56.03 / 74.46 | 87.2 | 12.12 | 0.4441 ± 0.0005 | 0.4428 ± 0.0005 | 0.4431 ± 0.0005 | 1.49 |
| a | 5.955 ± 0.008 | 1.20 / 4.21 / 12.15 / 32.11 | 84.0 | 35.70 | 0.9926 ± 0.0001 | 0.9924 ± 0.0001 | 0.9924 ± 0.0001 | 0.04 |

How secondaries ended (share of each type): primary proton: stopped 0.9108, inelastic 0.0892, left the grid 0.00000; secondary proton: stopped 0.9895, inelastic 0.0093, left the grid 0.00120; deuteron: stopped 0.9928, inelastic 0.0069, left the grid 0.00037; alpha: stopped 0.9999, inelastic 0.0001, left the grid 0.00003.

**Energy per primary, MeV**

| Where it goes | Nuclear on | Share of beam | Nuclear off |
|---|---|---|---|
| Beam energy at generation | 99.99922 ± 0.00000 | 100% | 99.99922 ± 0.00000 |
| Scored by primary protons | 93.7432 ± 0.0064 | 93.744% | 99.9992 ± 0.0000 |
| Scored by secondary protons | 2.8491 ± 0.0037 | 2.849% | 0.0000 ± 0.0000 |
| Scored by deuterons | 0.4233 ± 0.0008 | 0.423% | 0.0000 ± 0.0000 |
| Scored by alphas | 0.3759 ± 0.0007 | 0.376% | 0.0000 ± 0.0000 |
| Scored on the spot at a nuclear interaction | 0.2988 ± 0.0003 | 0.299% | 0.0000 ± 0.0000 |
|   of which: inelastic, "recoils" fraction | 0.2416 ± 0.0003 | 0.242% | 0.0000 ± 0.0000 |
|   of which: elastic, recoil of the struck nucleus | 0.0552 ± 0.0001 | 0.055% | 0.0000 ± 0.0000 |
|   of which: secondaries under the energy cut | 0.0020 ± 0.0000 | 0.002% | 0.0000 ± 0.0000 |
| Not scored: removed at inelastic interactions (neutrons, gammas, binding; by difference at each interaction) | 2.3049 ± 0.0033 | 2.305% | 0.0000 ± 0.0000 |
| Not scored: carried out of the grid | 0.0040 ± 0.0001 | 0.004% | 0.0000 ± 0.0000 |
| Residual (beam minus all of the above) | -2.54e-09 (largest run 3.05e-08) | | |

Energy given to followed secondaries at birth, MeV per primary: protons 2.9104 ± 0.0040, deuterons 0.4291 ± 0.0008, alphas 0.3761 ± 0.0007.
Removed at inelastic interactions, by projectile: primary proton 2.2816 ± 0.0031, secondary proton 0.0212 ± 0.0003, deuteron 0.0021 ± 0.0000, alpha 0.0000 ± 0.0000.
Part of the scored energy that goes through the second scoring call of a step (delta electron, or what a particle has left under the cut after one), MeV per primary: primary proton 4.2970 ± 0.0002, secondary proton 0.0333 ± 0.0001, deuteron 0.0007 ± 0.0000, alpha 0.0000 ± 0.0000.

**Share of deposited energy by particle type against depth** (all radii; R80 of the energy profile = 77.40 mm, peak bin 76-77 mm)

| Depth, mm | MeV per primary in the band | Primary | Secondary proton | Deuteron | Alpha | Nuclear, on the spot |
|---|---|---|---|---|---|---|
| 0-8 | 6.1436 ± 0.0006 | 96.419 ± 0.011% | 2.080 ± 0.007% | 0.306 ± 0.001% | 0.704 ± 0.004% | 0.490 ± 0.001% |
| 8-15 | 5.6758 ± 0.0007 | 94.987 ± 0.013% | 3.281 ± 0.008% | 0.599 ± 0.002% | 0.664 ± 0.004% | 0.470 ± 0.002% |
| 15-23 | 6.8362 ± 0.0011 | 94.211 ± 0.021% | 3.874 ± 0.016% | 0.874 ± 0.003% | 0.592 ± 0.004% | 0.450 ± 0.002% |
| 23-31 | 7.2556 ± 0.0009 | 93.759 ± 0.017% | 4.272 ± 0.015% | 1.012 ± 0.004% | 0.525 ± 0.002% | 0.431 ± 0.001% |
| 31-39 | 7.7462 ± 0.0011 | 93.772 ± 0.012% | 4.432 ± 0.011% | 0.896 ± 0.003% | 0.492 ± 0.003% | 0.408 ± 0.002% |
| 39-46 | 7.2868 ± 0.0009 | 94.051 ± 0.009% | 4.376 ± 0.006% | 0.723 ± 0.002% | 0.469 ± 0.003% | 0.380 ± 0.001% |
| 46-54 | 9.1239 ± 0.0010 | 94.572 ± 0.012% | 4.092 ± 0.010% | 0.556 ± 0.002% | 0.437 ± 0.002% | 0.343 ± 0.001% |
| 54-62 | 10.4382 ± 0.0007 | 95.364 ± 0.010% | 3.561 ± 0.008% | 0.370 ± 0.001% | 0.409 ± 0.001% | 0.297 ± 0.001% |
| 62-70 | 13.0379 ± 0.0016 | 96.616 ± 0.005% | 2.638 ± 0.004% | 0.173 ± 0.000% | 0.322 ± 0.001% | 0.252 ± 0.001% |
| 70-72 | 4.1165 ± 0.0003 | 97.731 ± 0.006% | 1.769 ± 0.004% | 0.054 ± 0.001% | 0.226 ± 0.001% | 0.220 ± 0.001% |
| 72-78 | 18.8348 ± 0.0017 | 99.133 ± 0.002% | 0.718 ± 0.002% | 0.006 ± 0.000% | 0.055 ± 0.000% | 0.088 ± 0.000% |
| 78-83 | 1.1950 ± 0.0011 | 99.914 ± 0.002% | 0.081 ± 0.002% | 0.000 ± 0.000% | 0.001 ± 0.000% | 0.005 ± 0.000% |

**Share by particle type against distance from the beam axis, depth 37-42 mm (mid-range)**

| Radius, mm | Share of the slab's energy in this ring | Primary | Secondary proton | Deuteron | Alpha | Nuclear, on the spot |
|---|---|---|---|---|---|---|
| 0-5 | 0.706612 ± 0.000146 | 96.38 ± 0.01% | 2.20 ± 0.01% | 0.53 ± 0.00% | 0.49 ± 0.00% | 0.40 ± 0.00% |
| 5-10 | 0.262996 ± 0.000140 | 92.57 ± 0.03% | 5.32 ± 0.03% | 1.25 ± 0.01% | 0.47 ± 0.01% | 0.39 ± 0.00% |
| 10-15 | 0.019007 ± 0.000053 | 58.35 ± 0.14% | 36.91 ± 0.15% | 4.11 ± 0.03% | 0.35 ± 0.02% | 0.29 ± 0.01% |
| 15-20 | 0.006277 ± 0.000042 | 36.91 ± 0.20% | 61.31 ± 0.20% | 1.26 ± 0.03% | 0.29 ± 0.02% | 0.23 ± 0.01% |
| 20-30 | 0.003781 ± 0.000036 | 24.20 ± 0.24% | 75.19 ± 0.26% | 0.23 ± 0.02% | 0.23 ± 0.03% | 0.15 ± 0.01% |
| 30-50 | 0.001287 ± 0.000032 | 21.02 ± 0.71% | 78.52 ± 0.71% | 0.08 ± 0.02% | 0.20 ± 0.04% | 0.18 ± 0.02% |
| 50-100 | 0.000040 ± 0.000004 | 61.45 ± 4.86% | 38.53 ± 4.86% | 0.00 ± 0.00% | 0.00 ± 0.00% | 0.02 ± 0.01% |

Whole grid: primary 95.959 ± 0.005%, secondary proton 2.916 ± 0.004%, deuteron 0.433 ± 0.001%, alpha 0.385 ± 0.001%, nuclear on the spot 0.306 ± 0.000%.

**Particle steps per primary** (one lane of one call of `hadron_step`)

| Particle | Nuclear on | Nuclear off |
|---|---|---|
| primary proton | 141.835 ± 0.008 | 148.139 ± 0.006 |
| secondary proton | 2.478 ± 0.003 | 0.000 ± 0.000 |
| deuteron | 1.477 ± 0.002 | 0.000 ± 0.000 |
| alpha | 0.688 ± 0.001 | 0.000 ± 0.000 |
| all | 146.479 ± 0.005 | 148.139 ± 0.006 |

On over off, all particles: 0.9888. Secondaries are 3.17% of the steps with nuclear on.
Calls of `hadron_step` (16 lanes each) per primary: on 9.156 ± 0.000, off 9.259 ± 0.000; mean lanes busy per call: on 15.999, off 15.999.

## water 150 MeV

10 runs with nuclear on and 10 with nuclear off, 1000000 primaries each, 8 threads.

**Controls**

- nuclear off: largest of 86 nuclear counters and sums over 10 runs = 0; nuclear on, smallest inelastic count in a run = 156979
- independent sums, largest difference over 20 runs: family sums 0; pops 0; ends 0; steps 0; open families 0; anomalous lanes 0; families vs engine 0; family histogram 0
- on-the-spot nuclear energy, six parts summed where they arise against the total summed from the return value: 1.23e-11 MeV per primary; depth-radius tallies against the scored totals: 1.20e-11 MeV per primary
- census scored 144.07474 MeV per primary; engine Energy grid 144.07474; difference -0.00000 (-0.0000%)

**Nuclear interactions per primary** (calls of `Compute_Nuclear_interaction`; count = events simulated, weighted = sum of the projectile's weight)

| Projectile | Elastic on hydrogen | Elastic on a heavier nucleus | Inelastic | No interaction | Inelastic, weighted |
|---|---|---|---|---|---|
| primary proton | 0.04065 ± 0.00007 | 0.25110 ± 0.00010 | 0.15796 ± 0.00022 | 0.00022 ± 0.00001 | 0.15796 ± 0.00022 |
| secondary proton | 0.00137 ± 0.00001 | 0.01526 ± 0.00004 | 0.00333 ± 0.00002 | 0.00003 ± 0.00000 | 0.00499 ± 0.00003 |
| deuteron | 0.00072 ± 0.00001 | 0.00748 ± 0.00002 | 0.00186 ± 0.00001 | 0.00001 ± 0.00000 | 0.00056 ± 0.00000 |
| alpha | 0.00001 ± 0.00000 | 0.00018 ± 0.00001 | 0.00001 ± 0.00000 | 0.00000 ± 0.00000 | 0.00001 ± 0.00000 |
| all | 0.04275 ± 0.00007 | 0.27402 ± 0.00012 | 0.16317 ± 0.00023 | 0.00026 ± 0.00001 | |

Elastic, both kinds, all projectiles: 0.31677 ± 0.00011. Inelastic, all projectiles: 0.16317 ± 0.00023.

**Secondaries followed per primary**

| Type | Followed (count) | Sum of weights | Mean weight | Share born in generation 1 / 2 / 3 / 4+ |
|---|---|---|---|---|
| p | 0.20133 ± 0.00019 | 0.29295 ± 0.00026 | 1.4551 | 0.9645 / 0.0350 / 0.00050 / 0.000003 |
| d | 0.15722 ± 0.00021 | 0.04042 ± 0.00005 | 0.2571 | 0.9699 / 0.0297 / 0.00037 / 0.000001 |
| a | 0.15347 ± 0.00022 | 0.12095 ± 0.00016 | 0.7881 | 0.9679 / 0.0316 / 0.00044 / 0.000001 |

Of the secondary protons, 0.04229 ± 0.00007 per primary are recoil protons of elastic scattering on hydrogen. All types together: 0.51202 ± 0.00060 per primary.

**Family of one primary** (10000000 families). Size = secondaries followed, the primary not counted.

| Size | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10+ | max seen |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Families | 8032934 | 374187 | 179376 | 1341205 | 32056 | 8849 | 29850 | 830 | 203 | 482 | 28 | 12 |
| Share | 8.03e-01 | 3.74e-02 | 1.79e-02 | 1.34e-01 | 3.21e-03 | 8.85e-04 | 2.98e-03 | 8.30e-05 | 2.03e-05 | 4.82e-05 | 2.80e-06 | |

| Deepest generation in the family | 0 | 1 | 2 | 3 | 4 | 5 | 6+ | max seen |
|---|---|---|---|---|---|---|---|---|
| Families | 8032934 | 1896301 | 69753 | 1006 | 6 | 0 | 0 | 4 |

| Most members alive at once (waiting or in flight, primary included) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8+ | max seen |
|---|---|---|---|---|---|---|---|---|---|
| Families | 8032934 | 379174 | 177954 | 1390246 | 18374 | 1264 | 53 | 1 | 9 |

Most inelastic interactions in one family: 4; most elastic: 7.

**Buffer `HadronToSimulate[150]`** (one per thread; primaries wait in it too, 16 are generated at a time)

- Largest number waiting at once: 24 of 150 (nuclear off: 16). Highest slot written: 23. Pushes to slot 150 or beyond: 0.
- Largest number of secondaries waiting at once (buffer minus waiting primaries): 11.
- Secondaries waiting, sampled after every vector step: none 0.8436 of steps; 0.99 quantile = 3, 0.999 quantile = 4, 0.9999 quantile = 6, 0.999999 quantile = 8.
- Buffer depth after a vector step, share of steps: ≥16: 1.54e-02, ≥18: 1.33e-03, ≥20: 6.23e-05, ≥24: 3.52e-08, ≥28: 0.00e+00, ≥32: 0.00e+00.

**Secondaries at birth**

| Type | Mean energy, MeV | Quantiles 10% / 50% / 90% / 99%, MeV | Max, MeV | Energy at which the range in water is 1 mm, MeV | Share with range in water under 1 mm | Share whose track was under 1 mm | Share that ended within 1 mm of birth | Median track, mm |
|---|---|---|---|---|---|---|---|---|
| p | 26.646 ± 0.023 | 2.49 / 14.13 / 72.62 / 121.95 | 149.7 | 8.93 | 0.3742 ± 0.0004 | 0.3753 ± 0.0004 | 0.3754 ± 0.0004 | 2.25 |
| d | 29.953 ± 0.020 | 2.55 / 13.84 / 86.23 / 119.13 | 138.3 | 12.12 | 0.4687 ± 0.0003 | 0.4672 ± 0.0003 | 0.4674 ± 0.0003 | 1.28 |
| a | 6.857 ± 0.006 | 1.26 / 4.69 / 13.95 / 40.91 | 126.4 | 35.70 | 0.9871 ± 0.0001 | 0.9868 ± 0.0001 | 0.9869 ± 0.0001 | 0.04 |

How secondaries ended (share of each type): primary proton: stopped 0.8420, inelastic 0.1580, left the grid 0.00000; secondary proton: stopped 0.9827, inelastic 0.0165, left the grid 0.00076; deuteron: stopped 0.9879, inelastic 0.0119, left the grid 0.00023; alpha: stopped 0.9999, inelastic 0.0001, left the grid 0.00002.

**Energy per primary, MeV**

| Where it goes | Nuclear on | Share of beam | Nuclear off |
|---|---|---|---|
| Beam energy at generation | 149.99942 ± 0.00000 | 100% | 149.99942 ± 0.00000 |
| Scored by primary protons | 133.7096 ± 0.0153 | 89.140% | 149.9994 ± 0.0000 |
| Scored by secondary protons | 7.6485 ± 0.0072 | 5.099% | 0.0000 ± 0.0000 |
| Scored by deuterons | 1.3033 ± 0.0021 | 0.869% | 0.0000 ± 0.0000 |
| Scored by alphas | 0.8438 ± 0.0011 | 0.563% | 0.0000 ± 0.0000 |
| Scored on the spot at a nuclear interaction | 0.5696 ± 0.0007 | 0.380% | 0.0000 ± 0.0000 |
|   of which: inelastic, "recoils" fraction | 0.4929 ± 0.0006 | 0.329% | 0.0000 ± 0.0000 |
|   of which: elastic, recoil of the struck nucleus | 0.0727 ± 0.0001 | 0.048% | 0.0000 ± 0.0000 |
|   of which: secondaries under the energy cut | 0.0039 ± 0.0000 | 0.003% | 0.0000 ± 0.0000 |
| Not scored: removed at inelastic interactions (neutrons, gammas, binding; by difference at each interaction) | 5.9191 ± 0.0102 | 3.946% | 0.0000 ± 0.0000 |
| Not scored: carried out of the grid | 0.0055 ± 0.0002 | 0.004% | 0.0000 ± 0.0000 |
| Residual (beam minus all of the above) | -1.96e-08 (largest run 9.89e-08) | | |

Energy given to followed secondaries at birth, MeV per primary: protons 7.9333 ± 0.0081, deuterons 1.3375 ± 0.0021, alphas 0.8442 ± 0.0011.
Removed at inelastic interactions, by projectile: primary proton 5.8049 ± 0.0105, secondary proton 0.1017 ± 0.0011, deuteron 0.0124 ± 0.0002, alpha 0.0001 ± 0.0000.
Part of the scored energy that goes through the second scoring call of a step (delta electron, or what a particle has left under the cut after one), MeV per primary: primary proton 8.6096 ± 0.0005, secondary proton 0.1763 ± 0.0003, deuteron 0.0124 ± 0.0000, alpha 0.0000 ± 0.0000.

**Share of deposited energy by particle type against depth** (all radii; R80 of the energy profile = 158.21 mm, peak bin 156-157 mm)

| Depth, mm | MeV per primary in the band | Primary | Secondary proton | Deuteron | Alpha | Nuclear, on the spot |
|---|---|---|---|---|---|---|
| 0-16 | 9.3811 ± 0.0011 | 93.904 ± 0.014% | 3.762 ± 0.009% | 0.581 ± 0.002% | 1.115 ± 0.005% | 0.638 ± 0.002% |
| 16-32 | 9.9528 ± 0.0021 | 91.331 ± 0.022% | 6.010 ± 0.016% | 1.033 ± 0.003% | 1.039 ± 0.004% | 0.587 ± 0.001% |
| 32-47 | 9.8108 ± 0.0024 | 89.943 ± 0.025% | 7.118 ± 0.022% | 1.442 ± 0.004% | 0.948 ± 0.003% | 0.549 ± 0.001% |
| 47-63 | 11.0250 ± 0.0018 | 89.002 ± 0.016% | 7.753 ± 0.012% | 1.864 ± 0.004% | 0.858 ± 0.003% | 0.523 ± 0.001% |
| 63-79 | 11.6481 ± 0.0024 | 88.802 ± 0.018% | 7.999 ± 0.015% | 1.931 ± 0.005% | 0.775 ± 0.003% | 0.493 ± 0.001% |
| 79-95 | 12.3670 ± 0.0026 | 89.464 ± 0.015% | 7.829 ± 0.012% | 1.577 ± 0.003% | 0.668 ± 0.003% | 0.463 ± 0.001% |
| 95-111 | 13.3588 ± 0.0024 | 90.610 ± 0.009% | 7.242 ± 0.007% | 1.166 ± 0.002% | 0.551 ± 0.002% | 0.432 ± 0.001% |
| 111-127 | 14.9569 ± 0.0023 | 92.098 ± 0.014% | 6.231 ± 0.012% | 0.803 ± 0.002% | 0.478 ± 0.002% | 0.391 ± 0.001% |
| 127-142 | 16.8445 ± 0.0023 | 94.183 ± 0.014% | 4.627 ± 0.011% | 0.456 ± 0.002% | 0.418 ± 0.002% | 0.316 ± 0.001% |
| 142-153 | 17.3395 ± 0.0032 | 96.765 ± 0.008% | 2.559 ± 0.007% | 0.146 ± 0.001% | 0.291 ± 0.001% | 0.238 ± 0.001% |
| 153-159 | 15.2374 ± 0.0045 | 99.069 ± 0.004% | 0.772 ± 0.003% | 0.007 ± 0.000% | 0.061 ± 0.000% | 0.092 ± 0.000% |
| 159-164 | 2.1523 ± 0.0010 | 99.772 ± 0.005% | 0.204 ± 0.004% | 0.000 ± 0.000% | 0.005 ± 0.000% | 0.020 ± 0.000% |
| 164-189 | 0.0008 ± 0.0000 | 99.948 ± 0.051% | 0.051 ± 0.051% | 0.000 ± 0.000% | 0.000 ± 0.000% | 0.000 ± 0.000% |

**Share by particle type against distance from the beam axis, depth 77-82 mm (mid-range)**

| Radius, mm | Share of the slab's energy in this ring | Primary | Secondary proton | Deuteron | Alpha | Nuclear, on the spot |
|---|---|---|---|---|---|---|
| 0-5 | 0.641885 ± 0.000171 | 95.23 ± 0.02% | 2.85 ± 0.01% | 0.67 ± 0.00% | 0.76 ± 0.01% | 0.50 ± 0.00% |
| 5-10 | 0.279133 ± 0.000132 | 90.17 ± 0.04% | 6.74 ± 0.03% | 1.85 ± 0.01% | 0.75 ± 0.01% | 0.49 ± 0.00% |
| 10-15 | 0.031086 ± 0.000133 | 49.97 ± 0.11% | 37.50 ± 0.13% | 11.67 ± 0.05% | 0.50 ± 0.02% | 0.36 ± 0.01% |
| 15-20 | 0.015959 ± 0.000059 | 31.20 ± 0.13% | 52.61 ± 0.15% | 15.48 ± 0.09% | 0.43 ± 0.03% | 0.29 ± 0.01% |
| 20-30 | 0.017760 ± 0.000082 | 24.86 ± 0.14% | 63.70 ± 0.18% | 10.86 ± 0.15% | 0.33 ± 0.02% | 0.25 ± 0.01% |
| 30-50 | 0.011810 ± 0.000098 | 20.77 ± 0.22% | 77.03 ± 0.24% | 1.73 ± 0.05% | 0.24 ± 0.02% | 0.23 ± 0.01% |
| 50-100 | 0.002352 ± 0.000039 | 6.53 ± 0.35% | 92.84 ± 0.34% | 0.19 ± 0.05% | 0.25 ± 0.08% | 0.20 ± 0.03% |
| 100 and beyond | 0.000017 ± 0.000003 | 54.78 ± 10.42% | 45.22 ± 10.42% | 0.00 ± 0.00% | 0.00 ± 0.00% | 0.00 ± 0.00% |

Whole grid: primary 92.806 ± 0.007%, secondary proton 5.309 ± 0.005%, deuteron 0.905 ± 0.001%, alpha 0.586 ± 0.001%, nuclear on the spot 0.395 ± 0.000%.

**Particle steps per primary** (one lane of one call of `hadron_step`)

| Particle | Nuclear on | Nuclear off |
|---|---|---|
| primary proton | 260.407 ± 0.017 | 283.791 ± 0.012 |
| secondary proton | 6.868 ± 0.006 | 0.000 ± 0.000 |
| deuteron | 4.084 ± 0.006 | 0.000 ± 0.000 |
| alpha | 1.293 ± 0.002 | 0.000 ± 0.000 |
| all | 272.653 ± 0.015 | 283.791 ± 0.012 |

On over off, all particles: 0.9608. Secondaries are 4.49% of the steps with nuclear on.
Calls of `hadron_step` (16 lanes each) per primary: on 17.042 ± 0.001, off 17.738 ± 0.001; mean lanes busy per call: on 15.999, off 15.999.

## water 200 MeV

10 runs with nuclear on and 10 with nuclear off, 1000000 primaries each, 8 threads.

**Controls**

- nuclear off: largest of 86 nuclear counters and sums over 10 runs = 0; nuclear on, smallest inelastic count in a run = 236126
- independent sums, largest difference over 20 runs: family sums 0; pops 0; ends 0; steps 0; open families 0; anomalous lanes 0; families vs engine 0; family histogram 0
- on-the-spot nuclear energy, six parts summed where they arise against the total summed from the return value: 2.78e-11 MeV per primary; depth-radius tallies against the scored totals: 3.59e-11 MeV per primary
- census scored 188.27754 MeV per primary; engine Energy grid 188.27755; difference -0.00000 (-0.0000%)

**Nuclear interactions per primary** (calls of `Compute_Nuclear_interaction`; count = events simulated, weighted = sum of the projectile's weight)

| Projectile | Elastic on hydrogen | Elastic on a heavier nucleus | Inelastic | No interaction | Inelastic, weighted |
|---|---|---|---|---|---|
| primary proton | 0.05202 ± 0.00007 | 0.25455 ± 0.00016 | 0.23684 ± 0.00016 | 0.00019 ± 0.00000 | 0.23684 ± 0.00016 |
| secondary proton | 0.00264 ± 0.00002 | 0.02582 ± 0.00004 | 0.00733 ± 0.00002 | 0.00005 ± 0.00000 | 0.01219 ± 0.00003 |
| deuteron | 0.00127 ± 0.00001 | 0.01174 ± 0.00003 | 0.00391 ± 0.00003 | 0.00002 ± 0.00000 | 0.00140 ± 0.00001 |
| alpha | 0.00001 ± 0.00000 | 0.00033 ± 0.00001 | 0.00003 ± 0.00000 | 0.00000 ± 0.00000 | 0.00003 ± 0.00000 |
| all | 0.05595 ± 0.00008 | 0.29244 ± 0.00015 | 0.24812 ± 0.00016 | 0.00026 ± 0.00001 | |

Elastic, both kinds, all projectiles: 0.34839 ± 0.00021. Inelastic, all projectiles: 0.24812 ± 0.00016.

**Secondaries followed per primary**

| Type | Followed (count) | Sum of weights | Mean weight | Share born in generation 1 / 2 / 3 / 4+ |
|---|---|---|---|---|
| p | 0.29739 ± 0.00020 | 0.48656 ± 0.00031 | 1.6361 | 0.9500 / 0.0489 / 0.00108 / 0.000011 |
| d | 0.23968 ± 0.00017 | 0.07504 ± 0.00005 | 0.3131 | 0.9563 / 0.0429 / 0.00081 / 0.000008 |
| a | 0.23450 ± 0.00016 | 0.19227 ± 0.00013 | 0.8199 | 0.9547 / 0.0444 / 0.00092 / 0.000010 |

Of the secondary protons, 0.05546 ± 0.00008 per primary are recoil protons of elastic scattering on hydrogen. All types together: 0.77157 ± 0.00052 per primary.

**Family of one primary** (10000000 families). Size = secondaries followed, the primary not counted.

| Size | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10+ | max seen |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Families | 7145106 | 458868 | 250404 | 1994495 | 62670 | 18015 | 65643 | 2428 | 640 | 1597 | 134 | 13 |
| Share | 7.15e-01 | 4.59e-02 | 2.50e-02 | 1.99e-01 | 6.27e-03 | 1.80e-03 | 6.56e-03 | 2.43e-04 | 6.40e-05 | 1.60e-04 | 1.34e-05 | |

| Deepest generation in the family | 0 | 1 | 2 | 3 | 4 | 5 | 6+ | max seen |
|---|---|---|---|---|---|---|---|---|
| Families | 7145106 | 2709211 | 142460 | 3189 | 34 | 0 | 0 | 4 |

| Most members alive at once (waiting or in flight, primary included) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8+ | max seen |
|---|---|---|---|---|---|---|---|---|---|
| Families | 7145106 | 467419 | 248527 | 2100531 | 36598 | 1694 | 119 | 6 | 8 |

Most inelastic interactions in one family: 4; most elastic: 7.

**Buffer `HadronToSimulate[150]`** (one per thread; primaries wait in it too, 16 are generated at a time)

- Largest number waiting at once: 25 of 150 (nuclear off: 16). Highest slot written: 24. Pushes to slot 150 or beyond: 0.
- Largest number of secondaries waiting at once (buffer minus waiting primaries): 12.
- Secondaries waiting, sampled after every vector step: none 0.8126 of steps; 0.99 quantile = 3, 0.999 quantile = 5, 0.9999 quantile = 6, 0.999999 quantile = 9.
- Buffer depth after a vector step, share of steps: ≥16: 1.84e-02, ≥18: 1.61e-03, ≥20: 7.83e-05, ≥24: 7.35e-08, ≥28: 0.00e+00, ≥32: 0.00e+00.

**Secondaries at birth**

| Type | Mean energy, MeV | Quantiles 10% / 50% / 90% / 99%, MeV | Max, MeV | Energy at which the range in water is 1 mm, MeV | Share with range in water under 1 mm | Share whose track was under 1 mm | Share that ended within 1 mm of birth | Median track, mm |
|---|---|---|---|---|---|---|---|---|
| p | 33.959 ± 0.017 | 2.58 / 15.78 / 97.91 / 163.27 | 199.7 | 8.93 | 0.3522 ± 0.0003 | 0.3532 ± 0.0003 | 0.3533 ± 0.0003 | 2.74 |
| d | 35.313 ± 0.026 | 2.42 / 12.69 / 112.65 / 163.79 | 184.9 | 12.12 | 0.4879 ± 0.0004 | 0.4861 ± 0.0004 | 0.4863 ± 0.0004 | 1.10 |
| a | 7.680 ± 0.003 | 1.33 / 5.14 / 15.58 / 47.40 | 174.2 | 35.70 | 0.9842 ± 0.0001 | 0.9839 ± 0.0001 | 0.9839 ± 0.0001 | 0.05 |

How secondaries ended (share of each type): primary proton: stopped 0.7632, inelastic 0.2368, left the grid 0.00000; secondary proton: stopped 0.9746, inelastic 0.0247, left the grid 0.00074; deuteron: stopped 0.9835, inelastic 0.0163, left the grid 0.00021; alpha: stopped 0.9999, inelastic 0.0001, left the grid 0.00001.

**Energy per primary, MeV**

| Where it goes | Nuclear on | Share of beam | Nuclear off |
|---|---|---|---|
| Beam energy at generation | 199.99952 ± 0.00000 | 100% | 199.99952 ± 0.00000 |
| Scored by primary protons | 167.2636 ± 0.0209 | 83.632% | 199.9995 ± 0.0000 |
| Scored by secondary protons | 15.7271 ± 0.0129 | 7.864% | 0.0000 ± 0.0000 |
| Scored by deuterons | 2.7746 ± 0.0026 | 1.387% | 0.0000 ± 0.0000 |
| Scored by alphas | 1.4969 ± 0.0015 | 0.748% | 0.0000 ± 0.0000 |
| Scored on the spot at a nuclear interaction | 0.9341 ± 0.0005 | 0.467% | 0.0000 ± 0.0000 |
|   of which: inelastic, "recoils" fraction | 0.8439 ± 0.0005 | 0.422% | 0.0000 ± 0.0000 |
|   of which: elastic, recoil of the struck nucleus | 0.0839 ± 0.0001 | 0.042% | 0.0000 ± 0.0000 |
|   of which: secondaries under the energy cut | 0.0062 ± 0.0000 | 0.003% | 0.0000 ± 0.0000 |
| Not scored: removed at inelastic interactions (neutrons, gammas, binding; by difference at each interaction) | 11.7917 ± 0.0149 | 5.896% | 0.0000 ± 0.0000 |
| Not scored: carried out of the grid | 0.0114 ± 0.0002 | 0.006% | 0.0000 ± 0.0000 |
| Residual (beam minus all of the above) | 1.66e-08 (largest run 1.80e-07) | | |

Energy given to followed secondaries at birth, MeV per primary: protons 16.6214 ± 0.0125, deuterons 2.8891 ± 0.0028, alphas 1.4979 ± 0.0014.
Removed at inelastic interactions, by projectile: primary proton 11.4323 ± 0.0159, secondary proton 0.3182 ± 0.0020, deuteron 0.0408 ± 0.0003, alpha 0.0004 ± 0.0000.
Part of the scored energy that goes through the second scoring call of a step (delta electron, or what a particle has left under the cut after one), MeV per primary: primary proton 13.0066 ± 0.0015, secondary proton 0.5184 ± 0.0008, deuteron 0.0494 ± 0.0001, alpha 0.0001 ± 0.0000.

**Share of deposited energy by particle type against depth** (all radii; R80 of the energy profile = 260.36 mm, peak bin 257-258 mm)

| Depth, mm | MeV per primary in the band | Primary | Secondary proton | Deuteron | Alpha | Nuclear, on the spot |
|---|---|---|---|---|---|---|
| 0-26 | 12.9371 ± 0.0020 | 90.827 ± 0.015% | 5.874 ± 0.012% | 0.940 ± 0.002% | 1.493 ± 0.004% | 0.866 ± 0.001% |
| 26-52 | 13.7631 ± 0.0022 | 87.043 ± 0.015% | 9.237 ± 0.013% | 1.552 ± 0.005% | 1.386 ± 0.003% | 0.783 ± 0.001% |
| 52-78 | 14.4324 ± 0.0035 | 84.934 ± 0.023% | 10.996 ± 0.022% | 2.094 ± 0.005% | 1.262 ± 0.004% | 0.714 ± 0.001% |
| 78-104 | 15.1017 ± 0.0034 | 83.579 ± 0.021% | 11.973 ± 0.021% | 2.663 ± 0.005% | 1.141 ± 0.004% | 0.645 ± 0.001% |
| 104-130 | 15.7767 ± 0.0035 | 83.140 ± 0.021% | 12.315 ± 0.017% | 2.957 ± 0.005% | 1.011 ± 0.003% | 0.578 ± 0.001% |
| 130-156 | 16.4777 ± 0.0028 | 83.867 ± 0.017% | 12.167 ± 0.013% | 2.537 ± 0.005% | 0.900 ± 0.003% | 0.529 ± 0.001% |
| 156-182 | 17.4139 ± 0.0031 | 85.415 ± 0.019% | 11.328 ± 0.015% | 1.993 ± 0.003% | 0.774 ± 0.004% | 0.490 ± 0.001% |
| 182-208 | 18.9089 ± 0.0046 | 87.900 ± 0.024% | 9.649 ± 0.020% | 1.393 ± 0.003% | 0.613 ± 0.002% | 0.445 ± 0.001% |
| 208-234 | 22.0591 ± 0.0036 | 91.307 ± 0.011% | 7.049 ± 0.010% | 0.788 ± 0.001% | 0.473 ± 0.001% | 0.383 ± 0.001% |
| 234-255 | 26.1262 ± 0.0060 | 95.785 ± 0.005% | 3.378 ± 0.004% | 0.247 ± 0.001% | 0.330 ± 0.001% | 0.260 ± 0.000% |
| 255-261 | 11.9031 ± 0.0025 | 98.911 ± 0.003% | 0.896 ± 0.003% | 0.013 ± 0.000% | 0.077 ± 0.001% | 0.103 ± 0.000% |
| 261-266 | 3.2090 ± 0.0020 | 99.574 ± 0.004% | 0.368 ± 0.003% | 0.001 ± 0.000% | 0.017 ± 0.000% | 0.040 ± 0.000% |
| 266-291 | 0.0873 ± 0.0003 | 99.811 ± 0.013% | 0.170 ± 0.012% | 0.000 ± 0.000% | 0.004 ± 0.001% | 0.014 ± 0.001% |

**Share by particle type against distance from the beam axis, depth 128-133 mm (mid-range)**

| Radius, mm | Share of the slab's energy in this ring | Primary | Secondary proton | Deuteron | Alpha | Nuclear, on the spot |
|---|---|---|---|---|---|---|
| 0-5 | 0.551463 ± 0.000219 | 93.89 ± 0.04% | 3.67 ± 0.02% | 0.79 ± 0.00% | 1.05 ± 0.01% | 0.59 ± 0.00% |
| 5-10 | 0.304649 ± 0.000134 | 89.27 ± 0.04% | 7.39 ± 0.03% | 1.74 ± 0.01% | 1.02 ± 0.01% | 0.58 ± 0.00% |
| 10-15 | 0.040240 ± 0.000144 | 53.62 ± 0.18% | 35.38 ± 0.16% | 9.77 ± 0.07% | 0.78 ± 0.04% | 0.46 ± 0.01% |
| 15-20 | 0.021046 ± 0.000069 | 30.13 ± 0.13% | 53.13 ± 0.12% | 15.82 ± 0.06% | 0.56 ± 0.02% | 0.37 ± 0.02% |
| 20-30 | 0.029667 ± 0.000098 | 23.39 ± 0.08% | 57.94 ± 0.08% | 17.82 ± 0.09% | 0.51 ± 0.02% | 0.34 ± 0.01% |
| 30-50 | 0.032675 ± 0.000069 | 17.33 ± 0.09% | 65.79 ± 0.16% | 16.24 ± 0.08% | 0.36 ± 0.03% | 0.28 ± 0.01% |
| 50-100 | 0.018744 ± 0.000127 | 14.64 ± 0.15% | 81.77 ± 0.19% | 2.98 ± 0.06% | 0.34 ± 0.03% | 0.28 ± 0.02% |
| 100 and beyond | 0.001516 ± 0.000039 | 2.77 ± 0.20% | 96.24 ± 0.30% | 0.41 ± 0.08% | 0.32 ± 0.12% | 0.25 ± 0.05% |

Whole grid: primary 88.877 ± 0.008%, secondary proton 8.357 ± 0.007%, deuteron 1.474 ± 0.001%, alpha 0.795 ± 0.001%, nuclear on the spot 0.496 ± 0.000%.

**Particle steps per primary** (one lane of one call of `hadron_step`)

| Particle | Nuclear on | Nuclear off |
|---|---|---|
| primary proton | 387.973 ± 0.043 | 446.234 ± 0.033 |
| secondary proton | 14.924 ± 0.014 | 0.000 ± 0.000 |
| deuteron | 8.674 ± 0.009 | 0.000 ± 0.000 |
| alpha | 2.050 ± 0.002 | 0.000 ± 0.000 |
| all | 413.620 ± 0.033 | 446.234 ± 0.033 |

On over off, all particles: 0.9269. Secondaries are 6.20% of the steps with nuclear on.
Calls of `hadron_step` (16 lanes each) per primary: on 25.854 ± 0.002, off 27.892 ± 0.002; mean lanes busy per call: on 15.998, off 15.999.

## layered 150 MeV

10 runs with nuclear on and 10 with nuclear off, 1000000 primaries each, 8 threads.

**Controls**

- nuclear off: largest of 86 nuclear counters and sums over 10 runs = 0; nuclear on, smallest inelastic count in a run = 159814
- independent sums, largest difference over 20 runs: family sums 0; pops 0; ends 0; steps 0; open families 0; anomalous lanes 0; families vs engine 0; family histogram 0
- on-the-spot nuclear energy, six parts summed where they arise against the total summed from the return value: 2.36e-11 MeV per primary; depth-radius tallies against the scored totals: 1.99e-11 MeV per primary
- census scored 143.99187 MeV per primary; engine Energy grid 143.99192; difference -0.00005 (-0.0000%)

**Nuclear interactions per primary** (calls of `Compute_Nuclear_interaction`; count = events simulated, weighted = sum of the projectile's weight)

| Projectile | Elastic on hydrogen | Elastic on a heavier nucleus | Inelastic | No interaction | Inelastic, weighted |
|---|---|---|---|---|---|
| primary proton | 0.03858 ± 0.00005 | 0.25467 ± 0.00009 | 0.16025 ± 0.00009 | 0.00022 ± 0.00000 | 0.16025 ± 0.00009 |
| secondary proton | 0.00123 ± 0.00001 | 0.01630 ± 0.00004 | 0.00330 ± 0.00002 | 0.00003 ± 0.00000 | 0.00505 ± 0.00003 |
| deuteron | 0.00067 ± 0.00001 | 0.00831 ± 0.00003 | 0.00193 ± 0.00001 | 0.00001 ± 0.00000 | 0.00057 ± 0.00000 |
| alpha | 0.00001 ± 0.00000 | 0.00022 ± 0.00000 | 0.00002 ± 0.00000 | 0.00000 ± 0.00000 | 0.00001 ± 0.00000 |
| all | 0.04050 ± 0.00006 | 0.27950 ± 0.00009 | 0.16550 ± 0.00009 | 0.00026 ± 0.00000 | |

Elastic, both kinds, all projectiles: 0.31999 ± 0.00010. Inelastic, all projectiles: 0.16550 ± 0.00009.

**Secondaries followed per primary**

| Type | Followed (count) | Sum of weights | Mean weight | Share born in generation 1 / 2 / 3 / 4+ |
|---|---|---|---|---|
| p | 0.20130 ± 0.00011 | 0.29877 ± 0.00017 | 1.4842 | 0.9652 / 0.0343 / 0.00047 / 0.000003 |
| d | 0.15950 ± 0.00009 | 0.04074 ± 0.00002 | 0.2554 | 0.9702 / 0.0295 / 0.00035 / 0.000004 |
| a | 0.15584 ± 0.00010 | 0.12236 ± 0.00007 | 0.7851 | 0.9682 / 0.0314 / 0.00042 / 0.000004 |

Of the secondary protons, 0.04005 ± 0.00006 per primary are recoil protons of elastic scattering on hydrogen. All types together: 0.51664 ± 0.00027 per primary.

**Family of one primary** (10000000 families). Size = secondaries followed, the primary not counted.

| Size | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10+ | max seen |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Families | 8029419 | 356679 | 179480 | 1363222 | 29949 | 9008 | 30746 | 759 | 220 | 498 | 20 | 12 |
| Share | 8.03e-01 | 3.57e-02 | 1.79e-02 | 1.36e-01 | 2.99e-03 | 9.01e-04 | 3.07e-03 | 7.59e-05 | 2.20e-05 | 4.98e-05 | 2.00e-06 | |

| Deepest generation in the family | 0 | 1 | 2 | 3 | 4 | 5 | 6+ | max seen |
|---|---|---|---|---|---|---|---|---|
| Families | 8029419 | 1901099 | 68528 | 947 | 7 | 0 | 0 | 4 |

| Most members alive at once (waiting or in flight, primary included) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8+ | max seen |
|---|---|---|---|---|---|---|---|---|---|
| Families | 8029419 | 361009 | 178467 | 1411561 | 18413 | 1080 | 48 | 3 | 8 |

Most inelastic interactions in one family: 4; most elastic: 6.

**Buffer `HadronToSimulate[150]`** (one per thread; primaries wait in it too, 16 are generated at a time)

- Largest number waiting at once: 25 of 150 (nuclear off: 16). Highest slot written: 24. Pushes to slot 150 or beyond: 0.
- Largest number of secondaries waiting at once (buffer minus waiting primaries): 12.
- Secondaries waiting, sampled after every vector step: none 0.8547 of steps; 0.99 quantile = 3, 0.999 quantile = 4, 0.9999 quantile = 6, 0.999999 quantile = 8.
- Buffer depth after a vector step, share of steps: ≥16: 1.41e-02, ≥18: 1.09e-03, ≥20: 4.52e-05, ≥24: 2.46e-08, ≥28: 0.00e+00, ≥32: 0.00e+00.

**Secondaries at birth**

| Type | Mean energy, MeV | Quantiles 10% / 50% / 90% / 99%, MeV | Max, MeV | Energy at which the range in water is 1 mm, MeV | Share with range in water under 1 mm | Share whose track was under 1 mm | Share that ended within 1 mm of birth | Median track, mm |
|---|---|---|---|---|---|---|---|---|
| p | 26.201 ± 0.022 | 2.45 / 13.80 / 71.34 / 122.11 | 149.6 | 8.93 | 0.3805 ± 0.0001 | 0.3722 ± 0.0001 | 0.3723 ± 0.0001 | 2.34 |
| d | 30.031 ± 0.023 | 2.57 / 13.99 / 86.05 / 119.03 | 138.2 | 12.12 | 0.4664 ± 0.0003 | 0.4521 ± 0.0003 | 0.4524 ± 0.0003 | 1.43 |
| a | 6.923 ± 0.007 | 1.27 / 4.77 / 13.98 / 41.87 | 126.5 | 35.70 | 0.9866 ± 0.0001 | 0.9805 ± 0.0001 | 0.9806 ± 0.0001 | 0.05 |

How secondaries ended (share of each type): primary proton: stopped 0.8397, inelastic 0.1602, left the grid 0.00001; secondary proton: stopped 0.9828, inelastic 0.0164, left the grid 0.00082; deuteron: stopped 0.9876, inelastic 0.0121, left the grid 0.00025; alpha: stopped 0.9999, inelastic 0.0001, left the grid 0.00002.

**Energy per primary, MeV**

| Where it goes | Nuclear on | Share of beam | Nuclear off |
|---|---|---|---|
| Beam energy at generation | 149.99942 ± 0.00000 | 100% | 149.99942 ± 0.00000 |
| Scored by primary protons | 133.5595 ± 0.0090 | 89.040% | 149.9994 ± 0.0000 |
| Scored by secondary protons | 7.6529 ± 0.0073 | 5.102% | 0.0000 ± 0.0000 |
| Scored by deuterons | 1.3124 ± 0.0012 | 0.875% | 0.0000 ± 0.0000 |
| Scored by alphas | 0.8557 ± 0.0006 | 0.570% | 0.0000 ± 0.0000 |
| Scored on the spot at a nuclear interaction | 0.5706 ± 0.0003 | 0.380% | 0.0000 ± 0.0000 |
|   of which: inelastic, "recoils" fraction | 0.4928 ± 0.0002 | 0.329% | 0.0000 ± 0.0000 |
|   of which: elastic, recoil of the struck nucleus | 0.0737 ± 0.0001 | 0.049% | 0.0000 ± 0.0000 |
|   of which: secondaries under the energy cut | 0.0041 ± 0.0000 | 0.003% | 0.0000 ± 0.0000 |
| Not scored: removed at inelastic interactions (neutrons, gammas, binding; by difference at each interaction) | 6.0421 ± 0.0084 | 4.028% | 0.0000 ± 0.0000 |
| Not scored: carried out of the grid | 0.0063 ± 0.0002 | 0.004% | 0.0000 ± 0.0000 |
| Residual (beam minus all of the above) | 1.89e-08 (largest run 9.08e-08) | | |

Energy given to followed secondaries at birth, MeV per primary: protons 7.9386 ± 0.0084, deuterons 1.3468 ± 0.0012, alphas 0.8562 ± 0.0006.
Removed at inelastic interactions, by projectile: primary proton 5.9264 ± 0.0081, secondary proton 0.1028 ± 0.0009, deuteron 0.0128 ± 0.0001, alpha 0.0002 ± 0.0000.
Part of the scored energy that goes through the second scoring call of a step (delta electron, or what a particle has left under the cut after one), MeV per primary: primary proton 8.6415 ± 0.0006, secondary proton 0.1758 ± 0.0004, deuteron 0.0125 ± 0.0000, alpha 0.0000 ± 0.0000.

**Share of deposited energy by particle type against depth** (all radii; R80 of the energy profile = 206.20 mm, peak bin 204-205 mm)

| Depth, mm | MeV per primary in the band | Primary | Secondary proton | Deuteron | Alpha | Nuclear, on the spot |
|---|---|---|---|---|---|---|
| 0-21 | 12.4399 ± 0.0025 | 93.390 ± 0.020% | 4.213 ± 0.015% | 0.658 ± 0.002% | 1.106 ± 0.004% | 0.632 ± 0.002% |
| 21-41 | 13.1556 ± 0.0012 | 90.558 ± 0.011% | 6.646 ± 0.010% | 1.226 ± 0.003% | 1.001 ± 0.002% | 0.569 ± 0.001% |
| 41-62 | 17.3782 ± 0.0038 | 88.854 ± 0.021% | 7.867 ± 0.018% | 1.855 ± 0.003% | 0.898 ± 0.003% | 0.525 ± 0.001% |
| 62-82 | 3.7501 ± 0.0009 | 88.703 ± 0.024% | 7.970 ± 0.020% | 2.006 ± 0.005% | 0.826 ± 0.004% | 0.495 ± 0.002% |
| 82-103 | 4.0127 ± 0.0008 | 88.801 ± 0.016% | 7.993 ± 0.015% | 1.916 ± 0.006% | 0.800 ± 0.003% | 0.491 ± 0.002% |
| 103-124 | 6.3515 ± 0.0010 | 89.154 ± 0.011% | 7.907 ± 0.012% | 1.735 ± 0.005% | 0.730 ± 0.003% | 0.474 ± 0.002% |
| 124-144 | 12.7359 ± 0.0029 | 89.931 ± 0.016% | 7.599 ± 0.015% | 1.399 ± 0.003% | 0.621 ± 0.002% | 0.450 ± 0.001% |
| 144-165 | 13.0208 ± 0.0025 | 91.191 ± 0.017% | 6.860 ± 0.014% | 1.017 ± 0.003% | 0.512 ± 0.003% | 0.419 ± 0.001% |
| 165-186 | 21.4842 ± 0.0034 | 93.252 ± 0.011% | 5.343 ± 0.011% | 0.609 ± 0.001% | 0.444 ± 0.002% | 0.351 ± 0.001% |
| 186-201 | 22.2607 ± 0.0020 | 96.397 ± 0.007% | 2.849 ± 0.006% | 0.188 ± 0.000% | 0.316 ± 0.001% | 0.250 ± 0.000% |
| 201-207 | 15.2080 ± 0.0018 | 99.065 ± 0.002% | 0.774 ± 0.002% | 0.008 ± 0.000% | 0.061 ± 0.000% | 0.092 ± 0.000% |
| 207-212 | 2.1527 ± 0.0009 | 99.768 ± 0.002% | 0.206 ± 0.001% | 0.000 ± 0.000% | 0.005 ± 0.000% | 0.021 ± 0.000% |
| 212-237 | 0.0008 ± 0.0000 | 99.806 ± 0.134% | 0.193 ± 0.134% | 0.000 ± 0.000% | 0.000 ± 0.000% | 0.000 ± 0.000% |

By layer:

| Layer, depth in mm | MeV per primary in the layer | Primary | Secondary proton | Deuteron | Alpha | Nuclear, on the spot |
|---|---|---|---|---|---|---|
| water 0-40 | 24.51456 ± 0.00339 | 92.041 ± 0.016% | 5.375 ± 0.013% | 0.927 ± 0.002% | 1.056 ± 0.002% | 0.601 ± 0.001% |
| bone 40-50 | 11.06439 ± 0.00268 | 89.000 ± 0.022% | 7.802 ± 0.018% | 1.705 ± 0.003% | 0.953 ± 0.004% | 0.539 ± 0.001% |
| water 50-60 | 7.02367 ± 0.00146 | 88.734 ± 0.021% | 7.907 ± 0.019% | 2.021 ± 0.004% | 0.829 ± 0.004% | 0.510 ± 0.001% |
| lung 60-120 | 11.43975 ± 0.00175 | 88.833 ± 0.015% | 7.964 ± 0.013% | 1.916 ± 0.005% | 0.798 ± 0.003% | 0.488 ± 0.001% |
| water 120-140 | 15.77797 ± 0.00362 | 89.806 ± 0.016% | 7.654 ± 0.015% | 1.451 ± 0.003% | 0.635 ± 0.002% | 0.454 ± 0.001% |
| air 140-150 | 0.00884 ± 0.00001 | 90.567 ± 0.087% | 7.170 ± 0.039% | 1.176 ± 0.008% | 0.574 ± 0.028% | 0.513 ± 0.048% |
| water 150-350 | 74.12184 ± 0.00734 | 95.217 ± 0.006% | 3.774 ± 0.006% | 0.413 ± 0.001% | 0.326 ± 0.001% | 0.270 ± 0.000% |

**Share by particle type against distance from the beam axis, depth 101-106 mm (mid-range)**

| Radius, mm | Share of the slab's energy in this ring | Primary | Secondary proton | Deuteron | Alpha | Nuclear, on the spot |
|---|---|---|---|---|---|---|
| 0-5 | 0.570309 ± 0.000178 | 96.96 ± 0.03% | 1.38 ± 0.01% | 0.34 ± 0.00% | 0.81 ± 0.01% | 0.51 ± 0.00% |
| 5-10 | 0.305231 ± 0.000148 | 94.48 ± 0.04% | 3.31 ± 0.02% | 0.86 ± 0.01% | 0.84 ± 0.02% | 0.50 ± 0.01% |
| 10-15 | 0.034945 ± 0.000098 | 69.03 ± 0.19% | 22.78 ± 0.16% | 6.92 ± 0.05% | 0.83 ± 0.06% | 0.45 ± 0.02% |
| 15-20 | 0.017393 ± 0.000038 | 44.54 ± 0.09% | 40.96 ± 0.12% | 13.41 ± 0.07% | 0.69 ± 0.06% | 0.40 ± 0.03% |
| 20-30 | 0.024305 ± 0.000118 | 30.73 ± 0.15% | 52.01 ± 0.22% | 16.50 ± 0.10% | 0.48 ± 0.05% | 0.29 ± 0.02% |
| 30-50 | 0.029952 ± 0.000166 | 20.57 ± 0.11% | 65.31 ± 0.15% | 13.48 ± 0.11% | 0.37 ± 0.04% | 0.26 ± 0.02% |
| 50-100 | 0.016498 ± 0.000080 | 12.64 ± 0.18% | 79.90 ± 0.20% | 7.07 ± 0.12% | 0.21 ± 0.04% | 0.18 ± 0.02% |
| 100 and beyond | 0.001366 ± 0.000042 | 5.33 ± 0.58% | 93.55 ± 0.59% | 1.01 ± 0.17% | 0.01 ± 0.01% | 0.09 ± 0.04% |

Whole grid: primary 92.781 ± 0.005%, secondary proton 5.316 ± 0.005%, deuteron 0.912 ± 0.001%, alpha 0.594 ± 0.000%, nuclear on the spot 0.396 ± 0.000%.

**Particle steps per primary** (one lane of one call of `hadron_step`)

| Particle | Nuclear on | Nuclear off |
|---|---|---|
| primary proton | 310.653 ± 0.033 | 338.512 ± 0.033 |
| secondary proton | 8.204 ± 0.012 | 0.000 ± 0.000 |
| deuteron | 5.087 ± 0.006 | 0.000 ± 0.000 |
| alpha | 1.323 ± 0.000 | 0.000 ± 0.000 |
| all | 325.267 ± 0.027 | 338.512 ± 0.033 |

On over off, all particles: 0.9609. Secondaries are 4.49% of the steps with nuclear on.
Calls of `hadron_step` (16 lanes each) per primary: on 20.332 ± 0.002, off 21.159 ± 0.002; mean lanes busy per call: on 15.998, off 15.998.
