# Copper above 150 MeV and titanium: the engine's nuclear data against TOPAS/Geant4

30 December 2026. Issues #165 and #170. Engine: main `4940385`, built on the Mac Studio. OpenTOPAS 4.3.0, Geant4 11.3.2.
The plan, [`PLAN.md`](PLAN.md), was committed (`f233f60`) before any result was read. Every number below is copied from
[`results.md`](results.md), which `analyse.py` writes. ± is a standard error. Nothing in the engine was changed.
MCsquare is the work of Kevin Souris and colleagues at UCLouvain.

## The answers

**A. Copper: keep the straight line, not the held value. Neither is right.**

- Behind 20 mm of brass at 200 MeV, the energy in the ring 20 to 50 mm from the axis is, per primary: line
  12.530 ± 0.011 MeV, hold 16.065 ± 0.007, TOPAS (Binary cascade) 11.795 ± 0.015, TOPAS (Bertini) 12.998 ± 0.016.
  Line is 6.2% above Binary cascade and 3.6% below Bertini; hold is 36.2% and 23.6% above. The two candidates
  differ by 3.53 MeV, which is 3 times the spread between the two Geant4 lists (1.20) and far above the statistical
  error (0.02). By the plan's rule: **line**.
- Peak height: line 3.6% below TOPAS, hold 5.7% below. Total dose behind the slab does not separate them.
- Geant4's own cross sections say why, and say that the line is only right by accident near 190 MeV. Scattering on
  copper by more than 7.5 degrees, in barn (nuclear and Coulomb together in Geant4):

  | MeV | 100 | 130 | 150 | 170 | 200 | 225 | 250 |
  |---|---|---|---|---|---|---|---|
  | Geant4 | 1.039 ± 0.007 | 0.592 ± 0.006 | 0.413 ± 0.005 | 0.288 ± 0.004 | 0.192 ± 0.003 | 0.150 ± 0.003 | 0.115 ± 0.003 |
  | Engine, line | 2.670 | 1.420 | 0.919 | 0.610 | 0.148 | 0 | 0 |
  | Engine, hold | 2.670 | 1.420 | 0.919 | 0.919 | 0.919 | 0.919 | 0.919 |

  The line is twice Geant4 at 150 to 170 MeV and nothing from 209.5 MeV, where Geant4 still has 0.39 to 0.41 barn of
  nuclear elastic scattering. Hold is 3 to 8 times Geant4 above 170 MeV.
- **The fault is in copper's table itself, at every energy.** Its listed cross section is 4.0 to 5.4 times the sum
  of its own angular table from 5 degrees (50 to 150 MeV). For oxygen, calcium and iron that ratio is 1.04 to 1.16.
  The engine draws every angle from that table, so copper scatters 2.2 to 2.6 times as often beyond 7.5 degrees as
  Geant4 does, also below 150 MeV. Copper's inelastic cross section is fine: within 3% of Geant4 from 100 to 250 MeV.

**B. Titanium: calcium's inelastic cross section scaled by (A_Ti/A_Ca)^(2/3) = 1.126.**

- Largest error against Geant4's titanium, 100 to 250 MeV: calcium scaled 3.4%; calcium as it is 14.2% (always low);
  iron as it is, per unit mass, 21.9%; iron scaled 28.3%. The two iron choices are good to 7% up to 170 MeV and go
  wrong above, because ICRU's iron rises and nothing else does.
- **Geant4 has no titanium data.** Its titanium is calcium and iron scaled by A^(2/3) (read in its source and
  rebuilt to 0.00%). So the test above is partly circular. What stands on its own: (1) Geant4's values for calcium,
  iron and copper divided by A^(2/3) agree within 4% of each other at each energy, so the scaling holds across
  titanium's neighbours; (2) the one measurement found for titanium, 0.674 ± 0.019 barn at 99.9 MeV: calcium scaled
  gives 0.656 (0.9 standard errors low), iron as it is 0.622 (2.7 low), calcium as it is 0.583 (4.8 low).
- **Iron's rise is not in Geant4 and not in the measurement.** From 150 to 250 MeV ICRU's iron goes up by 1.288,
  Geant4's by 0.987. Measured at 230 MeV: 0.683 ± 0.012 and 0.685 ± 0.013 barn; Geant4 0.689; ICRU's file 0.812,
  19% high. This also touches pure iron, and the alloy as it is today.
- Elastic: every choice is 18 to 45% below Geant4's titanium, but the two sides do not count the same thing
  (below). From 5 degrees, calcium's table gives 0.238 barn at 150 MeV and Geant4's titanium 0.360 ± 0.004.

## Three things found on the way

1. **Brass's stopping power table is 4 to 9% too low.** `Materials/Brass/G4_Stop_Pow.dat` against the mass-weighted
   sum of the engine's own copper and lead tables: 0.956 at 100 MeV, 0.918 at 200, 0.908 at 250. Behind the slab the
   engine's R80 is 178.60 mm and TOPAS's 171.12 mm: **7.5 mm longer**. With the summed table in a what-if copy
   (4 seeds) the engine gives 170.34 mm, the total dose behind the slab comes within 0.4% of TOPAS (from 3.3%), and
   the ring is 1.0% above TOPAS for line and 27.5% for hold. The answer to A does not change.
2. **Water alone, the engine deposits 1.5% more energy than TOPAS** between 20 and 220 mm depth at 200 MeV (0.9%
   more when TOPAS's neutrons and gammas are counted). The plan's limit was 1%. The cause was not found here.
3. **Counting Geant4's steps by process name overcounts.** With its default "integral approach" a step can end on a
   nuclear process with no interaction. My first thin-target count was up to 44% high for elastic. Corrected by
   switching that option off; the first data are kept.

## What was measured, read and inferred

**Measured**
- Slab and water cases, 200 MeV, pencil of sigma 3 mm, 1 mm grid. Engine: 10 seeds of 1e6 primaries per arm, 4
  threads. TOPAS: 8 seeds of 500000 histories for each list on the slab, 4 for water and for the run without
  nuclear elastic scattering. TOPAS scored without neutrons, gammas and their descendants, as the engine has none.
- Geant4's cross sections per atom for O, Al, Ca, Ti, Fe, Cu, Pb, asked from its process store, both lists (they are
  identical: both use the Barashenkov-Glauber-Gribov set), and by thin target: 1e7 protons on 0.2 g/cm2 at each of
  35 points, counting first nuclear events and protons leaving beyond 2.5 to 20 degrees.
- Without nuclear elastic scattering TOPAS's ring falls from 11.79 to 7.39 MeV: 37% of it is nuclear elastic.

**Read**
- The engine draws elastic angles from 5 degrees up and never below (`compute_nuclear_interaction.c`), so the listed
  value acts as "scattering by 5 degrees or more". Geant4's `hadElastic` is nuclear scattering at all angles;
  Coulomb scattering is in its electromagnetic processes. That is why the comparison above is made beyond an angle.
- Published values: 14 rows of the EXFOR library for Ca, Ti, Fe, Cu between 90 and 260 MeV
  (`data/exfor_p_non_90_260MeV.txt`, results section 5). I opened the tables published by IAEA-NDS
  (github.com/IAEA-NDS/exfortables_py, commit `f9c2d73`, CC-BY-SA-4.0), **not the original papers**. First author,
  year, EXFOR entry and reference as those tables give them: P. Kirkby 1966 (O0340; J,CJP,44,1847), P. U. Renberg
  1972 (O0213; J,NP/A,183,81), A. Johansson 1961 (D0533; J,AF,19,527), R. Goloskie 1962 (C1211; J,NP,29,474),
  J. M. Cassels 1954 (O1947; J,PPS/A,67,125, no error given). An agent's web search before that found no value it
  could open. Geant4 over measured, copper: 0.94 to 1.03 at seven points. No measured elastic data were looked for.

**Inferred**
- Line agrees with TOPAS in the ring because its two errors partly offset in this case: too much scattering between
  150 and 190 MeV, too little above. Another energy or thickness need not come out the same.
- Copper's listed elastic values probably include scattering below 5 degrees that the other elements' files leave
  out (Coulomb). I did not find what cut-off was used.

## Controls

| Control | Result |
|---|---|
| Thin target against direct values, 70 comparisons | root mean square of z 1.10, mean +0.40; one point at 3.0 standard errors (Ca, 200 MeV, inelastic), where the plan allowed none beyond 3 |
| The same, first attempt | failed: z up to 60 (kept in `data/geant4_xs_first.txt`) |
| Geant4 against ICRU, inelastic, O at seven energies and Cu at 100 to 150 MeV | within 8.5%; limit 10% |
| Copper foil of half the thickness, 200 MeV | same cross sections within errors, Coulomb beyond 5 degrees included |
| Water, total energy, engine / TOPAS | 1.0152: **outside the 1% limit** |
| Water, ring, engine - TOPAS | +0.069 ± 0.018 MeV (1.5%), 50 times smaller than the difference between the candidates |
| Hold - line here against the laptop's `../copper_elastic` | ring +28.21 ± 0.10% of line here, +28.21 ± 0.09% there; peak -2.22 and -2.23% |
| Water, hold against line (no copper) | equal: T +0.0004 ± 0.0002 MeV; not bit for bit, the runs use 4 threads |
| Reduction given the wrong axis order | refuses (6% of the energy near the axis) |
| The check for a campaign process, with a process started in a folder called `campaign9` | reports it, then clears |

## Departures from the plan

- **Water control 1 failed (1.5% against 1%), and the slab comparison is shown all the same.** The plan said to stop
  until it was understood. I show it because the difference to be decided is 28% of the ring and the water
  difference is 1.5%; the reader should weigh it knowing this.
- The water block is shorter than the range, so R80 in water could not be read.
- **Added after the range mismatch was seen:** the two engine arms with brass's stopping power summed from copper
  and lead (a what-if copy of `Materials/` on the Studio). 4 seeds, not 10.
- **Runs stopped early.** At 16:43 the check found `campaign2_work/mutate_campaign2.py -j 4` running on the Studio
  and stopped both batches between runs. Not restarted. Lost: the TOPAS arm with electromagnetic option 4 (0 of 4
  runs) and seeds 205 to 210 of the what-if arms. Everything the decision rule needs was complete.
- Added after results were seen: the tables beyond 7.5 and 12.5 degrees, and the four choices against the
  titanium measurement.

## Not checked, and what I am unsure of

- One energy, one thickness, one pencil. No edge, no aperture device, no Ti-6Al-4V run through the engine.
- How much the ring depends on Geant4's Coulomb scattering model (the option 4 arm was not run). The two nuclear
  lists differ by 10% in the ring, most in the first 100 mm behind the slab. Their cross sections are the same, so
  the yardstick measures what comes out of an interaction, not how often one happens.
- Geant4 is a model here, not a measurement. Its copper and iron inelastic values agree with the measurements found
  within 7%; its elastic values were not compared with any measurement.
- Angles: Geant4's are in the laboratory, the engine's in the centre of mass (2% apart for copper).
- Why brass's stopping power table is low, and whether upstream MCsquare has the same file.
- The cause of the 1.5% in water. Lead's elastic table (direct values only, no thin target).
- EXFOR rows are as tabulated by IAEA-NDS; Renberg's two rows per energy are both listed, and I did not find out
  what distinguishes them.
- The what-if arms have 4 seeds; their standard errors are less sure than the others'.

## What I would do next (not done; for review)

1. Keep the line for now. Copper's elastic table is issue #177: its listed values against its own angles, and
   no data above 150 MeV. A table rebuilt to Geant4's values beyond 5 degrees would be the candidate to test.
2. `Materials/Brass/G4_Stop_Pow.dat` moves the range behind brass by millimetres. Five more materials, Ti-6Al-4V among them, have
   the same fault in their files: issue #176.
3. Titanium: calcium's tables with the inelastic value times 1.126, the alloy's two labels corrected in the same
   change, then the rod in water against TOPAS (#170). The alloy's
   stopping power (#176) has to be corrected first, or the rod will show that instead.
4. Iron's inelastic table above 170 MeV is in issue #177 too.

## Reproduce

On the Studio, in `~/ai/shared/gpu-mc-step1/topas_metals/` (all outputs are kept there; nothing else was touched):
copy this folder's files there and a `git archive` of main as `tree/`. Then `build_xs.sh`, `batch_xs.sh`,
`build_engines.sh tree`, `batch_engine.sh tree 201 210`, `batch_topas.sh`, `mk_brass_sp.py tree/Materials materials_sp`,
`batch_engine.sh tree 201 210 "$PWD/materials_sp" SP`, `collect.py slab_profiles.npz`. Everything runs at nice 19,
on 20 threads at most; under half an hour in all. Here: `python3 -I exfor_rows.py <downloaded tables> data/exfor_p_non_90_260MeV.txt`
and `uv run --no-project --with numpy python analyse.py`.
