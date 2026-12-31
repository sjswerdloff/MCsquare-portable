# Beam width in water: the engine as it is, the trial angle draw of #244, and Moliere theory

**Result.** In water the trial draw widens the centre of a pencil beam by 9 to 12% at 1 cm, 1.3 to 2% at 5 cm, 0.8% at 10 cm and 0.2 to 0.6%
at the Bragg peak. It is not limited to the first centimetres. A 5 x 5 cm field hardly notices: penumbra +0.2 to +0.3% (0.02 mm), central axis
within 0.3%. **The draw is one of three faults, and they partly cancel:**

1. **The formula has no term for thickness.** With its one constant, 18.3 MeV, it is 12 to 14% wider than Moliere theory at 1 cm of water and 5 to
   7% at 5 cm. At the peak it is about right (-0.4 to +2.2%). No single constant can match: 16.1 to 16.4 MeV would fit at 1 cm, 17.1 to 17.5
   at 5 cm, 17.9 to 18.4 at the peak.
2. **A step moves the proton straight and turns it at the end,** so the sideways shift made inside a step is lost (read in `src/compute_hadron.c`,
   where the random hinge only chooses where the energy goes, and seen as step dependence; not proved by a separate test). This narrows the
   beam in both builds: the trial build is still 10% under the formula at 1 cm and 2% at 5 cm, and it still widens by 7.8% at 1 cm when the step
   limit is quartered. The trial removes the step dependence only behind the range shifter; in water half of it stays.
3. **The shape of the draw** (#244): a further 9 to 12% at 1 cm in the unchanged engine. With the fit within 2.5 sigma it is about half
   (150 MeV: +4.95% at 1.1 cm, +1.03% at 5.1 cm, +0.26% at the peak), because the unchanged draw is not Gaussian.

Net, against Moliere theory in water: the engine as it is is 7 to 9% too narrow at 1 cm, 1% too narrow at 2 cm, and 0 to 3% too wide from 3 cm
to the peak. With the trial draw it is 1 to 2% too wide at 1 cm, about 3 to 5% from 2 to 10 cm, and 0.6 to 1.9% at the peak. No engine code is
changed; the trial is `trial_draw_244.patch`. **Corrected after the review of PR #252:** every water percentage against Moliere is new (see below).

## Method
- Ideal pencil beam (no size, no energy spread), 100, 150, 200 MeV, into water with 2 mm depth voxels. Two builds of commit bf6501b2: as it is, and
  with `theta = s*sqrt(-log(u))` in the three files. 4 seeds of 2 million protons for each run; ± is the standard error over seeds.
- Width: Gaussian fit to the energy map of a depth voxel, with `fit_map` of `../scattering_verbeek2021` ("profile" fit, as in #244; the fit within
  2.5 sigma is in the CSV files). The pixel size follows the width (`water_engine.py`). Depth is the middle of the voxel.
- **rs**: lucite range shifter, 40 mm WET, in the engine's own code, 10 cm before the water (no scattering in that air). **ti**: 2 cm water, 1 cm titanium, water.

## The reference (`reference.py`, `check_reference.py`, `reference_checks.csv`)
Moliere theory with Fano's correction, for water and both stacks. A deflection at depth t moves the proton by angle x (z - t) at depth z, so the
position follows Moliere's law too, with each layer weighted by (z - t)^2 and the logarithm taken once for the whole thickness. Its real shape
goes through the same voxel and fit as the engine's map (`moliere_mm`; `moliere_hanson_mm` is a Gaussian of Hanson's width, 0.6% narrower).

| Check (formulas: B. Gottschalk, arXiv:1804.00022 Eq. 10-24; arXiv:0908.1413 for dM) | Result |
|---|---|
| Angles: Gottschalk 2010 Table 4 (aluminium); Verbeek et al. 2021 LOOKUP values, 18 lucite and 14 aluminium slabs | within 0.4%; +0.39%, +0.25% |
| Thin targets, Gottschalk 2010 Table 1 (B = 4.5): water, copper, lead; then beryllium, air | B within 1.2%; +5.8%, +3.0% |
| **Width**, known answers: even slab; Gaussian law against the Fermi-Eyges integral; Gaussian shape through the fit | 0.00%; 0.00%; -0.01% |
| **Width** against Cyril's direct calculation from the single-scattering law (8 points, 100 to 200 MeV, 1.1 cm to the peak) | +0.01 to +0.14% |

- **The error that was here:** the first version took the growth of Hanson's angle squared as a local scattering power. That returns the right
  angle and a width 2.3 to 2.7% too small. All checks were of angles, so none saw it. Cyril found it with an independent calculation. The two
  calculations use the same Moliere and Fano inputs: they test each other's integration, not the theory.
- Fano's term comes from Gottschalk et al. 1993, which I could not open; I wrote it from memory and fixed its form with Table 1 (water, copper,
  lead). Cyril worked out the hydrogen term from the exact atom and found it right (10.67 against 10.63).
- **Open:** Fano's constant for carbon, aluminium and titanium is 5.8 here. For carbon and aluminium 5.0 fits the LOOKUP values better (lucite
  +0.12%, aluminium +0.02%), but no source for it was found, so it is not changed. It would lower the range shifter's angle by about 0.3%. Water
  has none of these elements.
- **dM** (Gottschalk's "differential Moliere" power) is within -0.5 to +1.2% of Moliere for the width in water, and up to 2% above it behind the
  range shifter. For the ANGLE behind lucite slabs it is 3.2% above Verbeek's LOOKUP values; that check is of angles and stands.

## Water (profile fit; `widths_water.csv`)
| MeV | Depth cm | As is mm | Trial mm | Trial / as is | As is / Moliere | Trial / Moliere | Formula / Moliere | Constant that fits |
|---|---|---|---|---|---|---|---|---|
| 100 | 1.1 | 0.0630 | 0.0687 | +9.06 ± 0.12% | -7.3% | +1.1% | +11.8% | 16.4 MeV |
| 100 | 7.7 (peak) | 1.696 | 1.706 | +0.60 ± 0.18% | 0.0% | +0.6% | +2.2% | 17.9 |
| 150 | 1.1 | 0.0417 | 0.0461 | +10.53 ± 0.08% | -8.0% | +1.7% | +13.1% | 16.2 |
| 150 | 5.1 | 0.5195 | 0.5276 | +1.56 ± 0.11% | +2.5% | +4.1% | +6.0% | 17.3 |
| 150 | 10.1 | 1.576 | 1.588 | +0.77 ± 0.11% | +2.1% | +2.8% | +3.0% | 17.8 |
| 150 | 15.7 (peak) | 3.442 | 3.459 | +0.48 ± 0.13% | +0.8% | +1.2% | +0.7% | 18.2 |
| 200 | 1.1 | 0.0313 | 0.0350 | +12.01 ± 0.11% | -8.8% | +2.1% | +14.0% | 16.1 |
| 200 | 25.7 (peak) | 5.613 | 5.626 | +0.24 ± 0.04% | +1.7% | +1.9% | -0.4% | 18.4 |

## Range shifter and titanium at 100, 150, 200 MeV (`widths_rs.csv`, `widths_ti.csv`, `slab_angles.csv`)
| | Depth in water | Trial / as is | As is / Moliere | Trial / Moliere | Formula / Moliere |
|---|---|---|---|---|---|
| Range shifter | surface | +1.35, +1.71, +1.72% (± 0.1) | +2.3, +3.4, +3.6% | +3.7, +5.2, +5.4% | +5.0, +6.2, +7.0% |
| Range shifter | peak | +1.36, +0.86, +0.36% | +1.6, +2.1, +2.3% | +3.0, +3.0, +2.6% | +4.3, +2.2, +0.4% |
| Titanium | first voxel behind | +1.15, +1.94, +1.65% (± 0.1) | -3.1, -2.9, -2.4% | -2.0, -1.1, -0.8% | +0.3, +2.2, +3.1% |
| Titanium | peak | +0.82, +0.82, +0.44% | -4.9, -4.2, -1.6% | -4.1, -3.4, -1.1% | -3.8, -3.4, -3.3% |
| Angle behind the slab alone | | | | | range shifter +5.7, +7.0, +7.7%; titanium -3.1, -1.9, -1.2% |

## Step limit 0.05 cm in place of 0.2 cm, 150 MeV (`widths_steps.csv`): the width grows by (as is / trial)
Water 1.1 cm +16.0 / +7.8%, 5.1 cm +2.8 / +1.5%, peak +1.1 / +0.7%. Range shifter, surface +1.3 / 0.0%. Behind titanium +3.5 / +2.2%.

## Field 5 x 5 cm, 150 MeV, spots of 4 mm, 20 million protons x 4 seeds (`field.csv`)
| | Penumbra 80-20 at 5.5 cm, as is | Trial / as is, mean over depth: direct, fitted | Central axis: largest difference; at the peak |
|---|---|---|---|
| Water | 7.18 mm | +0.29%, +0.19% | +0.24 ± 0.10%; +0.09 ± 0.06% |
| Range shifter | 9.03 mm | +0.17%, +0.20% | -0.22 ± 0.20%; -0.09 ± 0.09% |
| Titanium (error of a mean: about 0.05 to 0.1%) | 7.34 mm | +0.16%, -0.01% | +0.27 ± 0.17%; +0.14 ± 0.08% |

For #183, `RING_183.md` has the energy 20 to 50 mm from the axis (water 3.352 ± 0.005 MeV per proton, titanium 2.461 ± 0.009) and Cora's widths.

## What each number would also fit (the trap)
- **"As is" is near Moliere at 2 cm.** That is where a formula 10% too wide meets steps and a draw that narrow by 10%. It is not evidence that
  either is right. The same holds, more weakly, for its 0 to 3% from 3 cm to the peak.
- **The trial is closer to Moliere at 1 cm, and further from it from 2 cm on and behind the range shifter.** Further is what a correct draw under
  a too-wide formula gives; it is no evidence against the draw. But the draw alone makes those spots 1 to 2% wider than now, where the engine is
  already above Moliere, and above Cora's Geant4 and evaluation, which lie 3 to 7% below Moliere. Behind titanium the trial is closer: the
  engine is 2 to 5% too narrow there, so anything that widens looks better.

## What is not shown
- The references are calculations: Moliere theory is claimed good to 1% and is a few percent from single measurements. None was measured in water.
- Central fits only: tails (#183) are not tested. Below 0.7 cm fault 2 and the fit set the width (CSV only).
- Trial build without nuclear interactions against the formula: -1.4% at 10 cm and at the peak (`widths_nuclear.csv`), not explained.
- The aperture code (`compute_aperture.c`) is patched and never run. Only 2 mm depth voxels; a real CT also has side faces that end steps.

## Files and how to repeat
Build `MCsquare_arm64`, copy it to `work/MCsquare_asis`; apply the patch, build, copy to `work/MCsquare_trial`; restore the sources. Then, one at a
time, with `uv run --no-project --with numpy --with scipy python` (8 threads): `run_widths.py WORK water rs ti steps nuclear`, `run_field.py WORK
20000000`, `run_ring.py WORK`, `slab_angles.py`, `check_reference.py`, `summarise.py`. `NO_ENGINE=1` redoes the tables from finished runs. `work/`
(1.5 GB) can go. Credit: MCsquare, Kevin Souris and colleagues, UCLouvain (Apache 2.0); Verbeek et al., Med. Phys. 48, 3186 (2021), CC BY 4.0;
B. Gottschalk, as cited. This work: connor-227743e6; cyril-9137f1ee for the width check (`cyril_width_check.csv`) and the hydrogen term;
cora-2f1e43dc for the evaluation and the Geant4 runs it is compared with.
