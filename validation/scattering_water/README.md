# Beam width in water: the engine as it is, the trial angle draw of #244, and Moliere theory

**Result.** In water the trial draw widens the centre of a pencil beam by 9 to 12% at 1 cm, 1.3 to 2% at 5 cm, 0.8% at 10 cm and 0.2 to 0.6%
at the Bragg peak. It is not limited to the first centimetres. A 5 x 5 cm field hardly notices: penumbra +0.2 to +0.3% (0.02 mm), central axis
within 0.3%. **The draw is the smallest of three faults, and they partly cancel:**

1. **The formula has no term for thickness.** With its one constant, 18.3 MeV, it is 15 to 17% wider than Moliere theory at 1 cm of water, 7 to 9%
   at 5 cm and 2 to 5% at the peak. No single constant can match: 15.8 MeV would fit at 1 cm, 16.9 at 5 cm, 17.4 to 17.9 at the peak.
2. **A step moves the proton straight and turns it at the end,** so the sideways shift made inside a step is lost (read in `src/compute_hadron.c`,
   where the random hinge only chooses where the energy goes, and seen as step dependence; not proved by a separate test). This narrows the beam in both builds: the trial build is still 10% under the
   formula at 1 cm and 2% at 5 cm, and it still widens by 7.8% at 1 cm when the step limit is quartered. So the trial removes the step
   dependence only where the width is an angle times a distance (behind the range shifter); in water half of it stays.
3. **The shape of the draw** (#244): a further 9 to 12% at 1 cm in the unchanged engine.

Net, against Moliere theory in water: the engine as it is is 5 to 6% too narrow at 1 cm, 1 to 2% too wide at 2 cm, and 3 to 5% too wide from
3 cm to the peak. With the trial draw it is 3 to 8% too wide from 1 cm to the peak. No engine code is changed; the trial is `trial_draw_244.patch`.

## Method
- Ideal pencil beam (no size, no energy spread), 100, 150, 200 MeV, into water with 2 mm depth voxels. Two builds of commit bf6501b2: as it is, and
  with `theta = s*sqrt(-log(u))` in the three files. 4 seeds of 2 million protons for each run; ± is the standard error over seeds.
- Width: Gaussian fit to the energy map of a depth voxel, with `fit_map` of `../scattering_verbeek2021` ("profile" fit, as in #244; the fit within
  2.5 sigma is in the CSV files). The pixel size follows the width (`water_engine.py`). Depth is the middle of the voxel.
- **rs**: lucite range shifter of 40 mm WET (3.40 cm) in the engine's own range-shifter code, 10 cm before the water (the engine has no scattering
  in that air). **ti**: 2 cm water, 1 cm titanium (4.54 g/cm3), water.
- **Reference** (`reference.py`), put through the same voxel and fit as the engine: Moliere theory with Fano's correction and Hanson's width for
  water, its growth with thickness used as scattering power in the Fermi-Eyges integrals; for the two stacks Gottschalk's "differential Moliere"
  power (dM). B. Gottschalk, arXiv:1804.00022 (Eq. 10-19, 24), arXiv:0908.1413 = Med. Phys. 37, 352 (Eq. 23, 25, 39, 40), arXiv:1204.4470 (Eq. 21-23, 54-56).

## The reference was checked first (`check_reference.py`, `reference_checks.csv`)
| Check against published numbers | Result |
|---|---|
| Scattering lengths, Gottschalk 2010 Table 2; dM and Moliere angles, his Table 4 (aluminium, 7 thicknesses) | 0.08%; within 0.4% |
| Moliere/Fano/Hanson of Verbeek et al. 2021 (their LOOKUP values): 18 lucite and 14 aluminium slabs | +0.39% (0.18 to 0.91), +0.25% |
| The same slabs, against their measurements | lucite +0.4% (-3.8 to +3.6), aluminium +0.6% |
| Thin targets, his Table 1 (B = 4.5): water, copper, lead; then beryllium, air | B within 1.2%; +5.8%, +3.0% |

(a) Fano's term and the thick-slab integral come from Gottschalk et al. 1993, which I could not open. I wrote them from memory; a first version
missed Table 1 by 35% and was replaced. Table 1 (water, copper, lead) fixed the form, so only the other rows test it. (b) dM is 2.3 to 3.6% above
Moliere in water and 3.2% above it in lucite (within 1% for the titanium slab). Read the dM columns with that in mind.

## Water (profile fit; `widths_water.csv`)
| MeV | Depth cm | As is mm | Trial mm | Trial / as is | As is / Moliere | Trial / Moliere | Formula / Moliere |
|---|---|---|---|---|---|---|---|
| 100 | 1.1 | 0.0630 | 0.0687 | +9.06 ± 0.12% | -4.9% | +3.7% | +14.7% |
| 100 | 7.7 (peak) | 1.696 | 1.706 | +0.60 ± 0.18% | +2.8% | +3.4% | +5.1% |
| 150 | 1.1 | 0.0417 | 0.0461 | +10.53 ± 0.08% | -5.6% | +4.4% | +16.1% |
| 150 | 5.1 | 0.5195 | 0.5276 | +1.56 ± 0.11% | +4.9% | +6.5% | +8.6% |
| 150 | 10.1 | 1.576 | 1.588 | +0.77 ± 0.11% | +4.5% | +5.3% | +5.5% |
| 150 | 15.7 (peak) | 3.442 | 3.459 | +0.48 ± 0.13% | +3.5% | +4.0% | +3.4% |
| 200 | 1.1 | 0.0313 | 0.0350 | +12.01 ± 0.11% | -6.4% | +4.8% | +17.0% |
| 200 | 25.7 (peak) | 5.613 | 5.626 | +0.24 ± 0.04% | +4.4% | +4.6% | +2.3% |

Fitted within 2.5 sigma, the draw's effect is about half (150 MeV: +4.95% at 1.1 cm, +1.03% at 5.1 cm, +0.26% at the peak): "as is" is not Gaussian.

## Range shifter and titanium (`widths_rs.csv`, `widths_ti.csv`, `slab_angles.csv`)
| | Depth in water | Trial / as is at 100, 150, 200 MeV | As is / dM, 150 MeV | Trial / dM, 150 MeV |
|---|---|---|---|---|
| Range shifter | surface | +1.35, +1.71, +1.72% (± 0.1) | +1.6% | +3.3% |
| Range shifter | peak | +1.36, +0.86, +0.36% | +2.1% | +2.9% |
| Titanium | first voxel behind | +1.15, +1.94, +1.65% (± 0.1) | -2.5% | -0.6% |
| Titanium | peak | +0.82, +0.82, +0.44% | -4.1% | -3.3% |

Angle behind the slab alone, formula against Moliere: range shifter +5.7, +7.0, +7.7% (100, 150, 200 MeV); titanium -3.1, -1.9, -1.2%.

## Step limit 0.05 cm in place of 0.2 cm, 150 MeV (`widths_steps.csv`)
| | Water 1.1 cm | Water 5.1 cm | Water peak | Range shifter, surface | Behind titanium |
|---|---|---|---|---|---|
| As is | +16.0% | +2.8% | +1.1% | +1.3% | +3.5% |
| Trial | +7.8% | +1.5% | +0.7% | 0.0% | +2.2% |

## Field 5 x 5 cm, 150 MeV, spots of 4 mm, 20 million protons x 4 seeds (`field.csv`)
| | Penumbra 80-20 at 5.5 cm, as is | Trial / as is, mean over depth: direct, fitted | Central axis: largest difference; at the peak |
|---|---|---|---|
| Water | 7.18 mm | +0.29%, +0.19% | +0.24 ± 0.10%; +0.09 ± 0.06% |
| Range shifter | 9.03 mm | +0.17%, +0.20% | -0.22 ± 0.20%; -0.09 ± 0.09% |
| Titanium (error of a mean: about 0.05 to 0.1%) | 7.34 mm | +0.16%, -0.01% | +0.27 ± 0.17%; +0.14 ± 0.08% |

## For #183: see `RING_183.md`
Energy 20 to 50 mm from the axis at 150 MeV: water 3.352 ± 0.005 MeV per proton, titanium 2.461 ± 0.009; the trial draw changes neither clearly.
The engine's central width in water is 5 to 7.5% above Cora's Geant4 and evaluation; Cora used this setup, so that part is shared, not independent.

## What each number would also fit (the trap)
- **"As is" is near Moliere at 2 cm.** That is where a formula 13% too wide meets steps 10% too narrow. It is not evidence that either is right.
- **The trial is further from Moliere in water and behind the range shifter.** That is what a correct draw under a too-wide formula gives. It is no
  evidence against the draw. It does mean the draw alone makes water and range-shifter spots 1 to 2% wider than now, away from every reference here.
- **Behind titanium the trial is closer to dM.** The formula is too narrow there, so anything that widens looks better. And "Formula / Moliere"
  is a calculation, good to the 0.4% of the checks plus Moliere's own accuracy (1% claimed; a few percent against measurements).

## What is not shown
- Central fits only: tails (#183) are not tested. No measurement in water was used. Below 0.7 cm fault 2 and the fit set the width (CSV only).
- Trial build without nuclear interactions against the formula: -1.4% at 10 cm and at the peak (`widths_nuclear.csv`), not explained.
- The aperture code (`compute_aperture.c`) is patched and never run. Only 2 mm depth voxels; a real CT also has side faces that end steps.

## Files and how to repeat
Build `MCsquare_arm64`, copy it to `work/MCsquare_asis`; apply the patch, build, copy to `work/MCsquare_trial`; restore the sources. Then, one at a
time, with `uv run --no-project --with numpy --with scipy python` (8 threads): `run_widths.py WORK water rs ti steps nuclear`, `run_field.py WORK
20000000`, `run_ring.py WORK`, `slab_angles.py`, `check_reference.py`, `summarise.py`. `work/` (1.5 GB, git-ignored) and `MCsquare_arm64` can go.

Credit: MCsquare by Kevin Souris and colleagues, UCLouvain (Apache 2.0). Measurements and LOOKUP values: Verbeek et al., Med. Phys. 48, 3186
(2021), CC BY 4.0. Theory and check tables: B. Gottschalk, as cited above.
