# Census of nuclear secondaries in the C engine

What proton nuclear interactions produce in MCsquare-portable, measured by counters added to the C. This is a
measurement of the C as it is. It proposes nothing for a GPU version.

- **Engine:** main `fbf564c7f011566f2a198439f5e5d5ff556dc016` plus the counters in `census_on_fbf564c7.patch`, built with
  `-DNUCLEAR_CENSUS` (clang, libomp, `-O3 -mcpu=native`, Mac Studio). Line numbers below are those of `fbf564c7`. The
  counters are not in the engine on main. Several faults have been fixed since; see "Defects and oddities".
- **Cases:** the `gpu-mc-step1` phantoms, 1 mm voxels, one pencil of sigma 3 mm, no energy spread: water at 100, 150
  and 200 MeV, and layered (water, bone, lung, air) at 150 MeV.
- **Runs:** per case, 10 seeds (101 to 110) of 1e6 primaries with nuclear on and the same with nuclear off, 8 threads.
  Default settings: energy cut 0.5 MeV for every particle type, secondary protons, deuterons and alphas all followed,
  prompt gammas and LET off.
- **Uncertainty:** "x ± y" is the mean over the 10 seeds and its standard error. It is statistical only. The largest
  relative standard error on a per-primary count in the summary table is 0.14%.
- **Maxima** are the largest value seen in 1e7 primaries per case. They are not bounds.
- Every table for every case, with depth and radial tables in full, is in [`results.md`](results.md), written by
  `analyse.py`. The numbers below are copied from it.

## How the C handles secondaries (read from the source, then counted)

- Each thread has one buffer, `Hadron_buffer HadronToSimulate[150]` (`compute_simulation.c:409`), and one vector of 16
  lanes (`VLENGTH`). The last particle put in the buffer is the first taken out (`compute_simulation.c:428-430`).
- Primaries wait in the same buffer. When it is empty and a lane is free, 16 primaries are put in it at once
  (`compute_simulation.c:433-441`, `compute_beam_model.c:752`).
- A nuclear interaction appends its secondaries to the buffer at `compute_nuclear_interaction.c:272` (recoil proton of
  elastic scattering on hydrogen), `:464` (proton), `:595` (deuteron) and `:723` (alpha).
- **Nothing checks the buffer for overflow**, at any of those four lines or at `compute_beam_model.c:752`. The slot at
  the current count is also written before the engine decides whether to keep the particle
  (`compute_nuclear_interaction.c:247-270`, `:347-389`, `:476-518`, `:607-649`), so the slot one past the last kept
  particle is written at every interaction that could make a secondary.
- One inelastic interaction makes at most one proton, one deuteron and one alpha. Each is one followed particle that
  carries a weight: the projectile's weight times the tabulated multiplicity. The projectile is removed
  (`compute_nuclear_interaction.c:148`, `:210`).
- Elastic scattering on hydrogen makes one recoil proton with the projectile's weight. Elastic scattering on a
  heavier nucleus makes no particle; the recoil energy is scored on the spot.
- A secondary born under the energy cut is not followed; its energy times its weight is scored on the spot.
- A followed secondary of any type can itself have nuclear interactions (see defect 1).

Because of the weights, "secondaries per primary" has two meanings. **Count** is the number of particles the engine
follows, which is what occupies the buffer and the lanes. **Sum of weights** is the number of physical particles they
stand for.

## Controls on the counters

All passed, in every one of the 80 runs (`analyse.py` exits non-zero otherwise).

- **Ordinary build unchanged.** ("This branch" is `fbf564c7` with the patch.) 150 MeV, water, nuclear on, 1e5 primaries, seed 7, 1 thread: `Dose.raw` has sha256
  `49a03c5b10d5f4fe33f503d2acec17f2a34f38f2e5e6904a23233fdb6ae6eb76` from main `fbf564c7`, from this branch built
  without the switch, and from this branch built with it. The counters draw no random numbers.
- **Nuclear off gives exactly zero** in all 86 nuclear counters and sums, in all 40 nuclear-off runs. The same counters
  with nuclear on: at least 88 847 inelastic interactions per run.
- **Independent sums agree exactly:** interactions and secondaries summed per family against the same events counted
  globally; particles taken from the buffer against primaries plus secondaries put in; particles ended against
  particles taken; steps by type against all steps; no family left with a live member; no lane freed by a route the
  counters did not see.
- **On-the-spot nuclear energy**, summed in six parts where each arises, against the total summed from the function's
  return value: within 4e-11 MeV per primary.
- **Scored energy against the engine's own grid.** The counters' total of scored energy against the sum of the
  engine's `Energy.raw`, same run (seed 201, 1e6 primaries): 97.69318 against 97.69318 (water 100), 144.07474 against
  144.07474 (water 150), 188.27754 against 188.27755 (water 200), 143.99187 against 143.99192 MeV per primary
  (layered). The grid is single precision.

## Check against the data tables

Added on 30 December 2026. `expected_from_tables.py` works out what one primary proton must do in water from the
engine's cross sections and stopping powers alone, with no steps and no random numbers. It neglects straggling and the
energy an oxygen nucleus takes away in an elastic collision.

| Per primary proton | On hydrogen | Oxygen, elastic | Inelastic | Path, cm | Hard ionisations | Nuclear off: path, cm | Nuclear off: hard ionisations |
|---|---|---|---|---|---|---|---|
| 100 MeV, tables | 0.02878 | 0.23468 | 0.08941 | 7.380 | 53.01 | 7.753 | 55.53 |
| 100 MeV, C over tables | 1.000 | 0.971 | 0.998 | | | | |
| 150 MeV, tables | 0.04074 | 0.25739 | 0.15827 | 14.492 | 93.75 | 15.845 | 102.93 |
| 150 MeV, C over tables | 0.998 | 0.976 | 0.998 | | | | |
| 200 MeV, tables | 0.05210 | 0.26057 | 0.23719 | 22.649 | 129.82 | 26.072 | 151.48 |
| 200 MeV, C over tables | 0.998 | 0.977 | 0.999 | | | | |

- **Hydrogen and inelastic: the C agrees within 0.25%.** It is lower all six times, by up to 2.2 standard errors of the census.
- **Elastic on oxygen: the C is 2 to 3% low, and most of that is issue #154, item 2.** The engine's table of totals has an
  empty row at 7 MeV, so its total climbs in a straight line from zero there to its value at 8 MeV. The script repeats the
  calculation with that handling ("tables as the engine"):

  | C over tables, oxygen elastic | 100 MeV | 150 MeV | 200 MeV |
  |---|---|---|---|
  | tables | 0.971 | 0.976 | 0.977 |
  | tables as the engine | 0.997 | 0.997 | 0.996 |

- **What is left, 0.3 to 0.4% on oxygen elastic and up to 0.2% on the others, is unexplained.** The two approximations are
  candidates; neither was tested.
- The census doesn't count path length or hard ionisations, so those columns are not checked against the C here.

## Summary, per primary

| | Water 100 MeV | Water 150 MeV | Water 200 MeV | Layered 150 MeV |
|---|---|---|---|---|
| Elastic interactions | 0.26839 ± 0.00021 | 0.31677 ± 0.00011 | 0.34839 ± 0.00021 | 0.31999 ± 0.00010 |
| of which on hydrogen | 0.02959 ± 0.00004 | 0.04275 ± 0.00007 | 0.05595 ± 0.00008 | 0.04050 ± 0.00006 |
| Inelastic interactions | 0.09090 ± 0.00011 | 0.16317 ± 0.00023 | 0.24812 ± 0.00016 | 0.16550 ± 0.00009 |
| of which by the primary | 0.08920 ± 0.00010 | 0.15796 ± 0.00022 | 0.23684 ± 0.00016 | 0.16025 ± 0.00009 |
| Secondary protons followed | 0.11789 ± 0.00010 | 0.20133 ± 0.00019 | 0.29739 ± 0.00020 | 0.20130 ± 0.00011 |
| Deuterons followed | 0.08695 ± 0.00010 | 0.15722 ± 0.00021 | 0.23968 ± 0.00017 | 0.15950 ± 0.00009 |
| Alphas followed | 0.08517 ± 0.00010 | 0.15347 ± 0.00022 | 0.23450 ± 0.00016 | 0.15584 ± 0.00010 |
| All secondaries followed | 0.29001 ± 0.00030 | 0.51202 ± 0.00060 | 0.77157 ± 0.00052 | 0.51664 ± 0.00027 |
| Sum of weights, p / d / alpha | 0.1467 / 0.0168 / 0.0621 | 0.2930 / 0.0404 / 0.1210 | 0.4866 / 0.0750 / 0.1923 | 0.2988 / 0.0407 / 0.1224 |
| Primaries with no secondary | 88.30% | 80.33% | 71.45% | 80.29% |
| Primaries with exactly 3 | 7.62% | 13.41% | 19.94% | 13.63% |
| Primaries with 7 or more | 2.7e-5 | 1.5e-4 | 4.8e-4 | 1.5e-4 |
| Largest family seen (secondaries) | 10 | 12 | 13 | 12 |
| Deepest generation seen | 3 | 4 | 4 | 4 |
| Most members of one family alive at once | 8 | 9 | 8 | 8 |
| Buffer: most waiting at once, of 150 | 24 | 24 | 25 | 25 |
| Buffer: most secondaries waiting at once | 11 | 11 | 12 | 12 |
| Steps, nuclear on | 146.479 ± 0.005 | 272.653 ± 0.015 | 413.620 ± 0.033 | 325.267 ± 0.027 |
| Steps, nuclear off | 148.139 ± 0.006 | 283.791 ± 0.012 | 446.234 ± 0.033 | 338.512 ± 0.033 |
| Steps, on over off | 0.9888 | 0.9608 | 0.9269 | 0.9609 |
| Share of steps taken by secondaries | 3.17% | 4.49% | 6.20% | 4.49% |

Interactions are calls of `Compute_Nuclear_interaction` that end in that outcome, for every projectile type. A further
0.00026 per primary, at every energy, select a nuclear interaction and return without one
(`compute_nuclear_interaction.c:219`).

## 1. Interactions, secondaries and families (water, 150 MeV)

| Projectile | Elastic on hydrogen | Elastic on a heavier nucleus | Inelastic |
|---|---|---|---|
| Primary proton | 0.04065 ± 0.00007 | 0.25110 ± 0.00010 | 0.15796 ± 0.00022 |
| Secondary proton | 0.00137 ± 0.00001 | 0.01526 ± 0.00004 | 0.00333 ± 0.00002 |
| Deuteron | 0.00072 ± 0.00001 | 0.00748 ± 0.00002 | 0.00186 ± 0.00001 |
| Alpha | 0.00001 ± 0.00000 | 0.00018 ± 0.00001 | 0.00001 ± 0.00000 |

| Secondary | Followed | Sum of weights | Mean weight | Born in generation 1 / 2 / 3 / 4 |
|---|---|---|---|---|
| Proton | 0.20133 ± 0.00019 | 0.29295 ± 0.00026 | 1.455 | 0.9645 / 0.0350 / 0.00050 / 0.000003 |
| Deuteron | 0.15722 ± 0.00021 | 0.04042 ± 0.00005 | 0.257 | 0.9699 / 0.0297 / 0.00037 / 0.000001 |
| Alpha | 0.15347 ± 0.00022 | 0.12095 ± 0.00016 | 0.788 | 0.9679 / 0.0316 / 0.00044 / 0.000001 |

Of the secondary protons, 0.04229 ± 0.00007 per primary are recoil protons of elastic scattering on hydrogen; the rest
come from inelastic interactions. An inelastic interaction puts a proton in the buffer 97.5% of the time, a deuteron
96.4% and an alpha 94.1% (otherwise it is born under the energy cut, or the table gives none), which is why family sizes cluster at 3, 6 and 9.
Elastic scattering on hydrogen keeps its recoil proton 98.9% of the time.

Family size (secondaries followed; the primary is not counted), 1e7 primaries:

| Size | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 to 12 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Water 100 | 8830227 | 273374 | 109618 | 762047 | 12086 | 3367 | 9007 | 163 | 38 | 72 | 1 |
| Water 150 | 8032934 | 374187 | 179376 | 1341205 | 32056 | 8849 | 29850 | 830 | 203 | 482 | 28 |
| Water 200 | 7145106 | 458868 | 250404 | 1994495 | 62670 | 18015 | 65643 | 2428 | 640 | 1597 | 134 (to 13) |
| Layered 150 | 8029419 | 356679 | 179480 | 1363222 | 29949 | 9008 | 30746 | 759 | 220 | 498 | 20 |

Deepest generation in the family (0 = no secondary):

| Generation | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| Water 100 | 8830227 | 1145153 | 24444 | 176 | 0 |
| Water 150 | 8032934 | 1896301 | 69753 | 1006 | 6 |
| Water 200 | 7145106 | 2709211 | 142460 | 3189 | 34 |
| Layered 150 | 8029419 | 1901099 | 68528 | 947 | 7 |

Most members of one family alive at the same moment, waiting or in flight, primary included (water 150): 1 in 8032934
families, 2 in 379174, 3 in 177954, 4 in 1390246, 5 in 18374, 6 in 1264, 7 in 53, 9 in 1. The most inelastic
interactions in one family was 4 and the most elastic 7.

## 2. The buffer

Size 150 per thread, no overflow check (see above). Figures are per thread, with 16 lanes and 16 primaries generated
at a time, and would differ with another vector width.

| | Water 100 | Water 150 | Water 200 | Layered 150 |
|---|---|---|---|---|
| Most waiting at once, nuclear on | 24 | 24 | 25 | 25 |
| Most waiting at once, nuclear off | 16 | 16 | 16 | 16 |
| Highest slot written by a kept secondary | 23 | 23 | 24 | 24 |
| Most secondaries waiting at once | 11 | 11 | 12 | 12 |
| Share of vector steps with no secondary waiting | 87.76% | 84.36% | 81.26% | 85.47% |
| Secondaries waiting, quantile 0.99 / 0.999 / 0.9999 / 0.999999 | 3 / 4 / 6 / 8 | 3 / 4 / 6 / 8 | 3 / 5 / 6 / 9 | 3 / 4 / 6 / 8 |
| Share of vector steps with 20 or more waiting | 4.5e-5 | 6.2e-5 | 7.8e-5 | 4.5e-5 |
| Pushes to slot 150 or beyond | 0 | 0 | 0 | 0 |

"Waiting" is sampled after every call of `hadron_step`; the maximum is also taken right after primaries are generated.
The runs came within 125 slots of the end of the buffer. Up to 16 of the waiting particles are primaries.

## 3. Secondaries at birth

Range is given two ways. **Range in water** is the CSDA range computed from the birth energy with the engine's own
stopping-power table for water (`Materials/Water/G4_Stop_Pow.dat`), scaled by mass over charge squared for deuterons
and alphas; it is 1 mm at 8.93 MeV for a proton, 12.12 MeV for a deuteron and 35.70 MeV for an alpha. **Track** is the
path the engine actually followed, summed over its steps. The two agree in water, which checks one against the other;
in layered they differ because of the lung and air.

| | Water 100 | Water 150 | Water 200 | Layered 150 |
|---|---|---|---|---|
| Proton: mean energy, MeV | 19.457 ± 0.017 | 26.646 ± 0.023 | 33.959 ± 0.017 | 26.201 ± 0.022 |
| Proton: 10% / 50% / 90% / 99% / max, MeV | 2.4 / 12.1 / 48.9 / 80.9 / 99.9 | 2.5 / 14.1 / 72.6 / 122.0 / 149.7 | 2.6 / 15.8 / 97.9 / 163.3 / 199.7 | 2.5 / 13.8 / 71.3 / 122.1 / 149.6 |
| Proton: range in water under 1 mm | 40.77 ± 0.05% | 37.42 ± 0.04% | 35.22 ± 0.03% | 38.05 ± 0.01% |
| Proton: track under 1 mm | 40.88 ± 0.05% | 37.53 ± 0.04% | 35.32 ± 0.03% | 37.22 ± 0.01% |
| Proton: median track, mm | 1.71 | 2.25 | 2.74 | 2.34 |
| Deuteron: mean energy, MeV | 22.869 ± 0.019 | 29.953 ± 0.020 | 35.313 ± 0.026 | 30.031 ± 0.023 |
| Deuteron: 10% / 50% / 90% / 99% / max, MeV | 2.8 / 15.1 / 56.0 / 74.5 / 87.2 | 2.6 / 13.8 / 86.2 / 119.1 / 138.3 | 2.4 / 12.7 / 112.7 / 163.8 / 184.9 | 2.6 / 14.0 / 86.1 / 119.0 / 138.2 |
| Deuteron: range in water under 1 mm | 44.41 ± 0.05% | 46.87 ± 0.03% | 48.79 ± 0.04% | 46.64 ± 0.03% |
| Deuteron: track under 1 mm | 44.28 ± 0.05% | 46.72 ± 0.03% | 48.61 ± 0.04% | 45.21 ± 0.03% |
| Deuteron: median track, mm | 1.49 | 1.28 | 1.10 | 1.43 |
| Alpha: mean energy, MeV | 5.955 ± 0.008 | 6.857 ± 0.006 | 7.680 ± 0.003 | 6.923 ± 0.007 |
| Alpha: 10% / 50% / 90% / 99% / max, MeV | 1.2 / 4.2 / 12.2 / 32.1 / 84.0 | 1.3 / 4.7 / 14.0 / 40.9 / 126.4 | 1.3 / 5.1 / 15.6 / 47.4 / 174.2 | 1.3 / 4.8 / 14.0 / 41.9 / 126.5 |
| Alpha: range in water under 1 mm | 99.26 ± 0.01% | 98.71 ± 0.01% | 98.42 ± 0.01% | 98.66 ± 0.01% |
| Alpha: track under 1 mm | 99.24 ± 0.01% | 98.68 ± 0.01% | 98.39 ± 0.01% | 98.05 ± 0.01% |
| Alpha: median track, mm | 0.04 | 0.04 | 0.05 | 0.05 |

Energies are per followed particle, not weighted. Weighted spectra in 0.25 MeV bins and track and displacement
histograms (0.05 mm and 1 mm bins) are in each run's `census.json`. The share that ended within 1 mm of the birth
point, in a straight line, is within 0.03 percentage points of the track share in every case.

How followed secondaries ended (water 150): protons 98.27% stopped, 1.65% inelastic interaction, 0.076% left the grid;
deuterons 98.79%, 1.19%, 0.023%; alphas 99.99%, 0.01%, 0.002%.

## 4. Energy budget per primary, MeV

| Where the energy goes | Water 100 | Water 150 | Water 200 | Layered 150 |
|---|---|---|---|---|
| Beam energy at generation | 99.99922 | 149.99942 | 199.99952 | 149.99942 |
| Scored by primary protons | 93.7432 ± 0.0064 | 133.7096 ± 0.0153 | 167.2636 ± 0.0209 | 133.5595 ± 0.0090 |
| Scored by secondary protons | 2.8491 ± 0.0037 | 7.6485 ± 0.0072 | 15.7271 ± 0.0129 | 7.6529 ± 0.0073 |
| Scored by deuterons | 0.4233 ± 0.0008 | 1.3033 ± 0.0021 | 2.7746 ± 0.0026 | 1.3124 ± 0.0012 |
| Scored by alphas | 0.3759 ± 0.0007 | 0.8438 ± 0.0011 | 1.4969 ± 0.0015 | 0.8557 ± 0.0006 |
| Scored on the spot at a nuclear interaction | 0.2988 ± 0.0003 | 0.5696 ± 0.0007 | 0.9341 ± 0.0005 | 0.5706 ± 0.0003 |
| Not scored: removed at inelastic interactions | 2.3049 ± 0.0033 | 5.9191 ± 0.0102 | 11.7917 ± 0.0149 | 6.0421 ± 0.0084 |
| Not scored: carried out of the grid | 0.0040 ± 0.0001 | 0.0055 ± 0.0002 | 0.0114 ± 0.0002 | 0.0063 ± 0.0002 |
| **Residual**, largest of the 10 runs | 3.1e-8 | 9.9e-8 | 1.8e-7 | 9.1e-8 |

As shares of the beam energy:

| | Water 100 | Water 150 | Water 200 | Layered 150 |
|---|---|---|---|---|
| Primary protons | 93.744% | 89.140% | 83.632% | 89.040% |
| Secondary protons | 2.849% | 5.099% | 7.864% | 5.102% |
| Deuterons | 0.423% | 0.869% | 1.387% | 0.875% |
| Alphas | 0.376% | 0.563% | 0.748% | 0.570% |
| On the spot | 0.299% | 0.380% | 0.467% | 0.380% |
| Not scored, inelastic | 2.305% | 3.946% | 5.896% | 4.028% |
| Not scored, left the grid | 0.004% | 0.004% | 0.006% | 0.004% |

- **What the residual tests.** The energy removed at an inelastic interaction is taken by difference at that
  interaction: projectile energy, minus what is scored on the spot, minus weight times energy of each secondary kept.
  The engine has no neutron or gamma to count. So the residual does not test that term. It tests that no energy is lost
  or scored anywhere else without a counter seeing it, and it is at the level of rounding.
- "Primary protons" includes a primary after it has scattered elastically.
- The on-the-spot energy at 150 MeV in water is 0.4929 from the inelastic "recoils" fraction, 0.0727 from the recoil of
  the nucleus in elastic scattering and 0.0039 from secondaries born under the energy cut.
- With nuclear off the primaries score the whole beam energy (149.9994 at 150 MeV); nothing leaves the grid.
- The beam energy at generation is 0.5 to 0.8 keV under the nominal energy at all three energies. Not investigated.

## 5. Share of deposited energy by particle type

Shares are of the energy deposited in the band, all radii. Depth is from the entry face.

**Water, 150 MeV, against depth** (R80 of the energy profile 158.21 mm):

| Depth, mm | MeV per primary | Primary | Secondary proton | Deuteron | Alpha | On the spot |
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
| 164-189 | 0.0008 ± 0.0000 | 99.948 ± 0.051% | 0.051 ± 0.051% | 0 | 0 | 0 |

**Water, 150 MeV, against distance from the beam axis at mid-range** (depth 77-82 mm):

| Radius, mm | Share of the slab's energy | Primary | Secondary proton | Deuteron | Alpha | On the spot |
|---|---|---|---|---|---|---|
| 0-5 | 0.641885 ± 0.000171 | 95.23 ± 0.02% | 2.85 ± 0.01% | 0.67 ± 0.00% | 0.76 ± 0.01% | 0.50 ± 0.00% |
| 5-10 | 0.279133 ± 0.000132 | 90.17 ± 0.04% | 6.74 ± 0.03% | 1.85 ± 0.01% | 0.75 ± 0.01% | 0.49 ± 0.00% |
| 10-15 | 0.031086 ± 0.000133 | 49.97 ± 0.11% | 37.50 ± 0.13% | 11.67 ± 0.05% | 0.50 ± 0.02% | 0.36 ± 0.01% |
| 15-20 | 0.015959 ± 0.000059 | 31.20 ± 0.13% | 52.61 ± 0.15% | 15.48 ± 0.09% | 0.43 ± 0.03% | 0.29 ± 0.01% |
| 20-30 | 0.017760 ± 0.000082 | 24.86 ± 0.14% | 63.70 ± 0.18% | 10.86 ± 0.15% | 0.33 ± 0.02% | 0.25 ± 0.01% |
| 30-50 | 0.011810 ± 0.000098 | 20.77 ± 0.22% | 77.03 ± 0.24% | 1.73 ± 0.05% | 0.24 ± 0.02% | 0.23 ± 0.01% |
| 50-100 | 0.002352 ± 0.000039 | 6.53 ± 0.35% | 92.84 ± 0.34% | 0.19 ± 0.05% | 0.25 ± 0.08% | 0.20 ± 0.03% |
| 100 and beyond | 0.000017 ± 0.000003 | 54.78 ± 10.42% | 45.22 ± 10.42% | 0 | 0 | 0 |

- Radius is from the axis through the centre of the grid (the beam axis in these cases) to the voxel centre, in 1 mm
  rings.
- The energy beyond 10 mm from the axis is 3.0% of the slab's at 100 MeV, 7.9% at 150 MeV and 14.4% at 200 MeV.
  Beyond 15 mm most of it is from secondaries at every energy.
- Over the whole grid at 150 MeV in water: primary 92.806 ± 0.007%, secondary proton 5.309 ± 0.005%, deuteron
  0.905 ± 0.001%, alpha 0.586 ± 0.001%, on the spot 0.395 ± 0.000% of the deposited energy.

**Other cases, whole grid, share of deposited energy:**

| | Water 100 | Water 200 | Layered 150 |
|---|---|---|---|
| Primary | 95.959 ± 0.005% | 88.877 ± 0.008% | 92.781 ± 0.005% |
| Secondary proton | 2.916 ± 0.004% | 8.357 ± 0.007% | 5.316 ± 0.005% |
| Deuteron | 0.433 ± 0.001% | 1.474 ± 0.001% | 0.912 ± 0.001% |
| Alpha | 0.385 ± 0.001% | 0.795 ± 0.001% | 0.594 ± 0.000% |
| On the spot | 0.306 ± 0.000% | 0.496 ± 0.000% | 0.396 ± 0.000% |

- The largest share from secondary protons in a depth band is 4.43% at 100 MeV (31-39 mm), 8.00% at 150 MeV
  (63-79 mm) and 12.32% at 200 MeV (104-130 mm); from deuterons 1.01%, 1.93% and 2.96% in nearly the same bands.
- The alpha and on-the-spot shares are largest at the entry face and fall with depth at every energy.
- In the last 6 mm before R80 the primary share is 98.9% to 99.1% at every energy.
- **Layered, by layer:** secondary proton share 5.38% in the first water (0-40 mm), 7.80% in bone, 7.91% in water
  50-60, 7.96% in lung, 7.65% in water 120-140, 7.17% in air and 3.77% in the last water (150-350 mm). Deuterons 0.93%,
  1.71%, 2.02%, 1.92%, 1.45%, 1.18%, 0.41%.

## 6. Extra work: steps per primary

One step is one busy lane in one call of `hadron_step`.

| Particle | Water 100, on / off | Water 150, on / off | Water 200, on / off | Layered 150, on / off |
|---|---|---|---|---|
| Primary proton | 141.835 / 148.139 | 260.407 / 283.791 | 387.973 / 446.234 | 310.653 / 338.512 |
| Secondary proton | 2.478 / 0 | 6.868 / 0 | 14.924 / 0 | 8.204 / 0 |
| Deuteron | 1.477 / 0 | 4.084 / 0 | 8.674 / 0 | 5.087 / 0 |
| Alpha | 0.688 / 0 | 1.293 / 0 | 2.050 / 0 | 1.323 / 0 |
| All | 146.479 / 148.139 | 272.653 / 283.791 | 413.620 / 446.234 | 325.267 / 338.512 |

- Standard errors are at most 0.043 steps (in `results.md`).
- **Nuclear on takes fewer steps than nuclear off** at every energy, because a primary removed by an inelastic
  interaction stops stepping and its secondaries take fewer steps than it would have.
- Steps per followed secondary at 150 MeV in water: proton 34.1, deuteron 26.0, alpha 8.4.
- Calls of `hadron_step` per primary at 150 MeV in water: 17.042 on, 17.738 off; 15.999 of 16 lanes busy on average in
  both.
- The cost of one step, and of sampling an interaction, was not timed.

## Defects and oddities in the C

As found at `fbf564c7`. What has happened since is added in brackets.

1. **Deuterons and alphas go through the proton nuclear model.** `get_interaction_type`
   (`compute_EM_interaction.c:168-183`) and `total_Nuclear_cross_section` (`compute_nuclear_interaction.c:37-94`)
   use the particle's kinetic energy and never its type, and `hadron_step` (`compute_hadron.c:389-390`) calls
   `Compute_Nuclear_interaction` for any followed particle. A deuteron or alpha is then treated as a proton of the
   same kinetic energy: scattered with proton kinematics, or removed and replaced by secondaries drawn from the proton
   tables. Measured at 150 MeV in water, per primary: 0.00186 deuteron inelastic interactions (1.19% of followed
   deuterons end that way), 0.00820 deuteron elastic, 0.00020 alpha interactions of any kind; 0.0124 ± 0.0002 MeV per
   primary is removed unscored by deuteron inelastic interactions (0.008% of the beam energy; 0.0408 MeV, 0.020%, at
   200 MeV). The effect on dose was not isolated, because that needs the engine changed. Whether upstream intends
   this was not checked. (Issue #146, open.)
2. **No overflow check on `HadronToSimulate[150]`** (`compute_simulation.c:409`; writes at
   `compute_nuclear_interaction.c:247-272`, `:347-464`, `:476-595`, `:607-723` and `compute_beam_model.c:752`).
   Latent: the most seen was 25 waiting in 4e7 primaries, so no run here wrote outside it. The primary generator can
   hold up to 1024 particles of its own when a range shifter or aperture makes secondaries
   (`compute_beam_model.c:679`) and copies them into the 150 with no check; neither device is in these cases, so that
   path was read, not run. (Issue #130, open.)
3. **Read, not measured:** the last angular bin of elastic scattering on a nucleus mixes 175.5 and 177.5 degrees
   (`compute_nuclear_interaction.c:300`), unlike the other bins. (Issue #152, fixed.)

## Not measured

- The `halfbone` phantom, other energies, energy spread, more than one spot, a range shifter or an aperture.
- Where secondaries are born (depth and radius) and their directions.
- Event-by-event spread of the energy removed at an inelastic interaction; only its mean is here. With weighted
  secondaries the engine does not conserve energy in a single interaction.
- Time: cost per step, per interaction, and nuclear on against off.
- The buffer with another vector width, or in the double-precision build (8 lanes).
- Prompt gammas and LET scoring (both off).
- Any comparison with another code or with measurement. The cross sections and spectra are the engine's tables as they
  are.

## Reproduce

In a folder `census/` inside the `gpu-mc-step1` folder on the Studio (`~/ai/shared/gpu-mc-step1/census/`), with
`fbf564c7`'s `src/` copied to `build_base/src`, and the same with `census_on_fbf564c7.patch` applied to `build_branch/src`:

```
./build.sh build_base/src ./MCsquare_base
./build.sh build_branch/src ./MCsquare_off
./build.sh build_branch/src ./MCsquare_on -DNUCLEAR_CENSUS
for b in base off on; do ./run.sh ./MCsquare_$b water 150 100000 7 1 True ident_$b; done
shasum -a 256 runs/ident_*/Dose.raw        # the three must be equal
./campaign.sh                              # 84 runs, about 8 minutes on 8 threads
python analyse.py runs .. results          # needs numpy; exits non-zero if a control fails
```

- Each census run writes `census.json` (every counter and histogram) and `census_profiles.f64` (energy by type, depth
  and radius) into its output folder. They are kept in `census/runs/` on the Studio, 124 MB in all.
- The `Dose.raw` and `Energy.raw` grids of the three identity runs and the four grid-check runs were removed after
  `results.md` was written. Run again without them, `analyse.py` reports the grid check as already done.
- In the patch, the counters are in `src/census.c` and `src/include/census.h`; the hooks are the `CENSUS(...)` lines in
  `compute_simulation.c`, `compute_hadron.c` and `compute_nuclear_interaction.c`. Without `-DNUCLEAR_CENSUS` they
  expand to nothing.
