# Multiple scattering behind lucite and aluminium, against measurements

**Result.** Behind lucite the engine scatters protons 4.2% too widely on average (2.4 to 5.7%, 18 slabs). Behind aluminium it scatters them
2.3% too little (from 6.0% too little to 0.9% too much, 14 slabs). There are two causes, and they are separate:

1. **The formula depends too simply on the material.** Integrated by hand, the engine's formula is 5.7% too wide for lucite and
   0.4% too narrow for aluminium. Its constant, 18.3 MeV, is one number for all materials.
2. **The steps are too coarse for the way each step is drawn,** which makes the centre of the beam too narrow: by 3.5% behind 1.5 cm of
   lucite at 100 MeV, and 6 to 7% behind 0.7 cm of aluminium. Most of it is the shape of the angle drawn in each step (issue #244). A smaller part is
   that each step uses the energy at its start.

The deviation in lucite changes little with depth. TOPAS, in the paper, is 3.1% off on average for lucite: about 6% too narrow in the thinnest slabs
and right in the thickest. No engine code was changed for this. Issue #183 is the reason for the comparison: behind titanium the engine puts too
little energy far from the axis.

## Sources and credit

- **Measurements, and the TOPAS values:** Nico Verbeek, Jörg Wulff, Martin Janson, Christian Bäumer, Sameera Zahid, Beate Timmermann and Lorenzo
  Brualla, "Experiments and Monte Carlo simulations on multiple Coulomb scattering of protons", *Medical Physics* 48, 3186 (2021),
  https://doi.org/10.1002/mp.14860. © 2021 The Authors, published by Wiley Periodicals LLC on behalf of the American Association of Physicists in
  Medicine. Licence CC BY 4.0, https://creativecommons.org/licenses/by/4.0/. `paper_cases.csv` holds numbers copied from their Tables I
  (thicknesses), A1 (aluminium) and C1 (lucite), put into one file. Their brass table was not used.
- **The engine:** MCsquare, by Kevin Souris and colleagues at UCLouvain, Apache 2.0 licence; this repository at
  c6ef70da0a8f5f4f723818c67624ede35de0bd70.

## Method

A pencil beam of 100, 160 or 220 MeV without width or spread goes through a slab. The central angle is found as the paper defines it: a
Gaussian fit at a plane 81 cm from the slab's front face, and the distance to the virtual point source. Nuclear interactions are on, as they are part
of the measurement. 2 million protons for each run, four seeds for each slab; errors are standard errors over the seeds, 0.03 to 0.26%. The slab stands
in almost no air, as the paper removes the air by calculation. For lucite the runs were repeated in ordinary air, by the experiment's own
recipe: that adds 0.1 to 0.6%.

| File | What it does |
|---|---|
| `run_all.py` | All slabs and controls, 3.6 hours on an M1 Max with 6 threads: `results.csv`, `controls.csv` |
| `run_fine_steps.py` | Eight cases with finer steps, 40 minutes, after `run_all.py`: `fine_steps.csv` |
| `step_recipe.py` | The engine's step recipe without the engine, about 15 minutes: `step_recipe.csv` |
| `engine.py`, `extract.py`, `formula.py` | Used by the others: one engine run, the fit, the formula integrated by hand |

Build the engine first (`make MCsquare_arm64` in the root). Then, in this folder:

    uv run --no-project --with numpy --with scipy python run_all.py WORK_FOLDER

## Results

± after a measured angle is the paper's standard uncertainty; after an engine angle, the statistical error. Percentages are against the measurement.

### Lucite

| MeV | Slab cm | t_rho | Measured mrad | TOPAS mrad | Engine mrad | Engine / measured |
|---|---|---|---|---|---|---|
| 100 | 1.50 | 0.23 | 14.3 ± 0.4 (±2.8%) | 13.46 (-5.9%) | 14.72 ± 0.02 | **+2.9%** |
| 100 | 2.50 | 0.38 | 19.3 ± 0.3 (±1.6%) | 18.79 (-2.7%) | 20.37 ± 0.03 | **+5.5%** |
| 100 | 3.00 | 0.45 | 22.1 ± 0.4 (±1.8%) | 21.44 (-3.0%) | 23.08 ± 0.02 | **+4.4%** |
| 100 | 4.00 | 0.60 | 27.4 ± 0.4 (±1.5%) | 27.07 (-1.2%) | 28.90 ± 0.03 | **+5.5%** |
| 100 | 5.00 | 0.75 | 34.1 ± 0.4 (±1.2%) | 34.09 (-0.0%) | 36.04 ± 0.06 | **+5.7%** |
| 160 | 2.16 | 0.14 | 10.9 ± 0.3 (±2.8%) | 10.12 (-7.2%) | 11.16 ± 0.02 | **+2.4%** |
| 160 | 3.00 | 0.20 | 12.9 ± 0.3 (±2.3%) | 12.28 (-4.8%) | 13.47 ± 0.02 | **+4.4%** |
| 160 | 4.44 | 0.29 | 16.6 ± 0.3 (±1.8%) | 15.66 (-5.7%) | 17.00 ± 0.02 | **+2.4%** |
| 160 | 5.00 | 0.33 | 17.6 ± 0.3 (±1.7%) | 16.94 (-3.8%) | 18.32 ± 0.03 | **+4.1%** |
| 160 | 6.00 | 0.39 | 19.7 ± 0.3 (±1.5%) | 19.20 (-2.5%) | 20.64 ± 0.04 | **+4.8%** |
| 160 | 6.42 | 0.42 | 21.0 ± 0.3 (±1.4%) | 20.13 (-4.1%) | 21.60 ± 0.02 | **+2.9%** |
| 160 | 9.00 | 0.59 | 26.6 ± 0.3 (±1.1%) | 26.29 (-1.2%) | 27.81 ± 0.03 | **+4.5%** |
| 160 | 12.00 | 0.79 | 35.6 ± 0.4 (±1.1%) | 35.68 (+0.2%) | 37.38 ± 0.03 | **+5.0%** |
| 220 | 3.00 | 0.11 | 9.4 ± 0.3 (±3.2%) | 8.85 (-5.8%) | 9.80 ± 0.01 | **+4.2%** |
| 220 | 5.00 | 0.19 | 12.5 ± 0.3 (±2.4%) | 11.96 (-4.4%) | 13.01 ± 0.01 | **+4.1%** |
| 220 | 10.00 | 0.38 | 19.0 ± 0.3 (±1.6%) | 18.58 (-2.2%) | 19.82 ± 0.04 | **+4.3%** |
| 220 | 15.00 | 0.57 | 25.6 ± 0.3 (±1.2%) | 25.28 (-1.2%) | 26.56 ± 0.02 | **+3.7%** |
| 220 | 20.00 | 0.76 | 33.7 ± 0.4 (±1.2%) | 33.75 (+0.1%) | 35.10 ± 0.04 | **+4.2%** |

### Aluminium

| MeV | Slab cm | t_rho | Measured mrad | TOPAS mrad | Engine mrad | Engine / measured |
|---|---|---|---|---|---|---|
| 100 | 0.70 | 0.19 | 19.9 ± 0.6 (±3.0%) | 18.95 (-4.8%) | 18.99 ± 0.03 | **-4.6%** |
| 100 | 1.50 | 0.40 | 31.7 ± 0.6 (±1.9%) | 31.14 (-1.8%) | 31.03 ± 0.03 | **-2.1%** |
| 100 | 2.50 | 0.67 | 47.0 ± 0.7 (±1.5%) | 47.77 (+1.6%) | 46.90 ± 0.03 | **-0.2%** |
| 100 | 3.00 | 0.81 | 57.7 ± 0.9 (±1.6%) | 59.53 (+3.2%) | 58.24 ± 0.05 | **+0.9%** |
| 160 | 0.70 | 0.08 | 12.4 ± 0.4 (±3.2%) | 11.58 (-6.7%) | 11.66 ± 0.01 | **-6.0%** |
| 160 | 1.50 | 0.18 | 18.9 ± 0.4 (±2.1%) | 18.06 (-4.5%) | 18.34 ± 0.02 | **-3.0%** |
| 160 | 3.50 | 0.42 | 31.7 ± 0.4 (±1.3%) | 31.27 (-1.4%) | 31.05 ± 0.04 | **-2.0%** |
| 160 | 5.00 | 0.59 | 41.4 ± 0.4 (±1.0%) | 41.59 (+0.5%) | 40.80 ± 0.04 | **-1.4%** |
| 160 | 6.00 | 0.71 | 49.0 ± 0.5 (±1.0%) | 49.92 (+1.9%) | 48.56 ± 0.05 | **-0.9%** |
| 220 | 1.50 | 0.10 | 13.8 ± 0.3 (±2.2%) | 13.02 (-5.6%) | 13.31 ± 0.02 | **-3.5%** |
| 220 | 3.00 | 0.21 | 20.4 ± 0.3 (±1.5%) | 19.57 (-4.0%) | 19.75 ± 0.01 | **-3.2%** |
| 220 | 6.00 | 0.41 | 31.3 ± 0.4 (±1.3%) | 30.86 (-1.4%) | 30.49 ± 0.08 | **-2.6%** |
| 220 | 9.00 | 0.62 | 42.6 ± 0.4 (±0.9%) | 42.98 (+0.9%) | 41.73 ± 0.02 | **-2.0%** |
| 220 | 11.00 | 0.76 | 52.2 ± 0.4 (±0.8%) | 53.38 (+2.2%) | 51.58 ± 0.05 | **-1.2%** |

## Controls

| Control | Result |
|---|---|
| Protons drawn with a known angle, through the same pixels and fits | found within 0.07% |
| Beam without a slab | 0.2 to 0.4 mrad, from the thin scoring sheets, against angles of 9 to 58 mrad; it is subtracted |
| Other pixel size, depth of voxels, planes; nuclear interactions off | at most 0.44%, within about 2.5 standard errors |
| Gaussian fitted only within 2, or within 3 sigma | lucite up to 0.4% and 2.1% wider; aluminium up to 1.3% and 5.1% wider |
| **Finer steps than the default 2 mm** | **wider by up to 3.3% in lucite and 5.2% in aluminium** |

The last one should not matter, and it does. It is cause 2.

## Cause 1: one constant for all materials

The engine turns a proton by an angle of width 18.3 MeV / (p v) x sqrt(step / radiation length) in each step. A formula of this kind depends on
the material only through the radiation length. Against the measurements it is about 6% apart between lucite and aluminium. The aluminium in the
experiment was an alloy with 4.5% magnesium; the paper gives 0.1% for that. The radiation lengths in the engine's files are the usual ones
(40.55 and 24.01 g/cm2).

The paper's own theory values say the same. They are Moliere/Fano/Hanson angles (`mfh_mrad` in `paper_cases.csv`), a theory without a constant tuned
to one material, and they don't share the experiment's errors. Averages over the 18 and 14 slabs:

| | Engine / measured | Engine / theory | Formula / measured | Formula / theory |
|---|---|---|---|---|
| Lucite | +4.2% | +4.2% | +5.7% | +5.8% |
| Aluminium | -2.3% | -2.6% | -0.4% | -0.6% |

A source comment says that 18.3 MeV was "tuned by Sheng Huang at UPenn facility (October 2016)", and lists other values: 16.5 MeV to match Geant4
and 20.3 MeV to match PENELOPE (`src/include/compute_EM_interaction.h`). We don't know against which material 18.3 was tuned.

**What this means for tissue isn't measured here.** Lucite is nearest to soft tissue, but it is not water, and water needs its own comparison.

## Cause 2: the steps

**Shape.** In each step the engine draws the space angle from a normal distribution and the azimuth evenly. Its mean square is right, but its shape is
not: too many protons stay close to their direction, and too many turn far. A two-dimensional normal deflection would be right after any number of
steps. After many steps the difference is gone; behind a thin slab there are few steps (17 in 1.5 cm of lucite, 10 in 0.7 cm of aluminium).

**Energy.** Each step uses the proton's energy at its start. The proton is slower at the end, so the mean square itself comes out a little too small.
This matters where the proton loses energy fast: behind slabs near the end of the range.

`step_recipe.py` simulates only the steps, without the engine, and gives the two parts separately. Finer steps in the engine, and what the two parts
predict for the same change:

| Slab | Step limit | Engine: 2 mm, finer (mrad) | Engine: change | Shape | Energy | Left over | Finer / measured |
|---|---|---|---|---|---|---|---|
| Lucite 100 MeV 1.5 cm | 0.5 mm | 14.72, 15.07 | +2.4 ± 0.2% | +2.2% | +0.4% | -0.3 ± 0.2% | +5.4% |
| Lucite 100 MeV 1.5 cm | 0.2 mm | 14.72, 15.20 | +3.3 ± 0.2% | +2.9% | +0.6% | -0.3 ± 0.2% | +6.3% |
| Lucite 100 MeV 5 cm | 0.5 mm | 36.04, 36.51 | +1.3 ± 0.2% | +0.5% | +1.0% | -0.2 ± 0.2% | +7.1% |
| Lucite 160 MeV 2.16 cm | 0.5 mm | 11.16, 11.34 | +1.6 ± 0.2% | +2.0% | +0.2% | -0.6 ± 0.3% | +4.0% |
| Lucite 160 MeV 5 cm | 0.5 mm | 18.32, 18.49 | +0.9 ± 0.2% | +0.7% | +0.3% | -0.0 ± 0.2% | +5.0% |
| Lucite 220 MeV 3 cm | 0.5 mm | 9.80, 9.93 | +1.4 ± 0.3% | +1.3% | +0.1% | -0.0 ± 0.3% | +5.7% |
| Lucite 220 MeV 20 cm | 0.5 mm | 35.10, 35.18 | +0.2 ± 0.2% | -0.1% | +0.3% | +0.1 ± 0.3% | +4.4% |
| Aluminium 160 MeV 0.7 cm | 0.5 mm | 11.66, 12.26 | +5.2 ± 0.3% | +4.6% | +0.3% | +0.3 ± 0.3% | -1.1% |

Together the two parts explain the change to about the statistical errors; the largest remainder is 0.6 ± 0.3%. In the thin slabs nearly all of it is the shape. Behind 5 cm of
lucite at 100 MeV the energy is the larger part. With two-dimensional normal deflections the simulated shape error is at most 0.13% in all cases.

**Correcting the shape alone makes lucite worse,** because causes 1 and 2 partly cancel there. The formula by itself is 5.7% too wide, against 4.2% for the
engine as it is. For aluminium the same correction brings the engine closer to the measurements.

## Limits

- **The centre of the beam only.** The angle is a fit to the central part. Rare large angles, which #183 is about, are not tested here.
- **TOPAS is not a neutral judge here:** against the same measurements it is 7% too narrow to 0.2% too wide for lucite.
- The points share the experiment's systematic error, so their average is less certain than 18 independent points would be. The paper gives
  1.8% as its average uncertainty, for all sources together.
- **Beam energy.** The runs use exactly 100, 160 and 220 MeV. The paper used the beam's actual mean energy and doesn't print it. By the formula, a beam
  1 MeV lower scatters 1.1 to 2.6% more at 100 MeV, and 0.4 to 1.5% more at 160 and 220 MeV. That can't explain the 6% between lucite and
  aluminium, because both were measured with the same beams.
- The paper had no other measurements to compare its lucite angles with.
- **Range.** The engine's range in lucite is 1.0 to 1.2% shorter than the paper's; in aluminium it agrees within 0.12%. The composition and density of lucite are the
  paper's, but the stopping powers are the weighted sum of those of H, C and O, not those of the compound with I = 74 eV. With stopping powers
  1.07% lower, the formula's angle falls by less than 0.1% behind the thinnest slabs and by 0.7 to 0.8% behind the thickest: a small part of the 4.2%.
- **Compared with the formula,** the simulated steps are 0.7 to 0.8% narrower than the engine behind the thickest lucite slabs tested. The simulation leaves
  out energy straggling, nuclear interactions and the detector signal; which of them it is was not examined.
- **Narrow voxels across the beam.** In an almost empty gap, a run with 3 mm voxels took 333 s in place of 18 s, and its widths changed. The likely cause, read in the
  code and not proved: a proton with a small sideways direction can fail to cross a voxel face in single precision. The phantom here has one voxel
  across the beam to avoid it.
