# Why is the engine's proton LET above TOPAS with nuclear interactions on? Plan, written before any result was read

30 December 2026. The gap (section 7 of `../REPORT.md`, protons only, 150 MeV, water, TOPAS lookup scorer at a 0.01 mm step
limit): axis at 20.5 mm 0.801(6) against 0.747(11); ring 10-20 mm at 100.5 mm 2.191(5) against 1.98(4); ring 20-40 mm at
140.5 mm 3.110(5) against 2.80(9) keV/um. Over the whole cross-section the two agree within 2%.

## One instrument for both codes

Neither code's LET scorer is used as the reference. Both codes are reduced to the same quantity, per region and depth:

**W(E): the energy protons lose while they have kinetic energy E**, for primary and for secondary protons separately.
The dose-averaged LET is then sum W(E) S(E) / sum W(E) with one stopping power S for both codes (NIST PSTAR below 2 MeV,
the engine's Geant4 table above; `../pstar_water_g4.txt`, `G4_Stop_Pow.dat`). This is "true" below: it does not depend on step length.

- **Engine:** a diagnostic build (`let_gap_diag.h`, `diag.patch`; nothing in `src/` changes) records W for every proton step
  the LET scorer is given, and beside it exactly what the engine adds to its numerator and denominator. Primaries: a run with
  `Simulate_Secondary_Protons False`. Secondaries: the default run minus that one.
- **TOPAS:** proton fluence (track length) binned by the energy at the start of the step, primary and secondary by TOPAS's
  generation filter. A step that starts at E with step limit s runs min(s, range) and ends at a known energy (continuous
  slowing down), so the track length in an energy bin gives the number of steps, the energy each loses and the energies it is
  lost at. From the same numbers the lookup scorer's own answer is rebuilt (every step read at its starting energy).
- Regions are those of `../reduce_c.py` (four axis columns; rings 0-2-5-10-20-40 mm), in 10 mm slabs of depth: 20-30, 100-110, 140-150 mm.

Checks of the instrument, each of which can fail:
1. diagnostic build against plain build: `Dose.raw` and `LET.raw` byte-identical at 1 thread, seed 7; seed 8 must differ.
2. engine NUM / DEN from the tally against the LET the engine writes (same regions, earlier runs): must agree.
3. TOPAS lookup rebuilt from fluence against TOPAS's own `ProtonLET` lookup on the whole cross-section, at both step limits.
4. TOPAS "true", nuclear off, at 0.1 mm and at 0.01 mm against each other and against "own: true" of `../REPORT.md` (0.573 at
   20.5 mm, 10.655 at R80). If the two step limits disagree, the reconstruction is wrong and nothing below can be trusted.

## Tests, and what each outcome rules out

| # | Candidate | Measurement | If ... | then ... |
|---|---|---|---|---|
| a | statistics | the gap again, new seeds, 1e6 TOPAS histories at 0.1 mm (fluence tally) and 1.6e5 at 0.01 mm, standard error from 4 seeds | the engine and TOPAS "true" agree within 2 standard errors in all three regions, and so do engine and TOPAS lookup at 0.01 mm | the gap was noise; stop |
| | | | TOPAS lookup at 0.01 mm reproduces 0.747 / 1.98 / 2.80 and stays below the engine by more than 3 standard errors | the gap is real; go on |
| b | TOPAS lookup scorer reads a step at its starting energy | TOPAS "true" minus TOPAS lookup, same tracks, at 0.1 and 0.01 mm | TOPAS "true" equals the engine | the whole gap is the scorer; the engine and the nuclear models are cleared |
| | | | TOPAS "true" equals TOPAS lookup at 0.01 mm (within errors) | the scorer is cleared; b explains nothing |
| | | | in between | b explains (true - lookup) / (engine - lookup); the rest goes to c, d, e |
| c | secondary proton spectra, yields, angles | W(E) of secondaries, energy per primary and LET, primaries and secondaries separately, engine against TOPAS, per region | primaries agree and secondaries differ in energy share or spectrum | the remainder is the nuclear model (or d, e: see below) |
| | | | primaries alone differ (LET or energy in the region) | not nuclear secondaries: scattering model (beam width) or the engine's scoring of primaries; look there |
| | | | both agree but the engine's own NUM / DEN is above its own "true" | the engine's stopping-power table (0.5 MeV rows) at track ends: an engine inaccuracy, already listed as item 1 of section 7 |
| d | cut-offs and local deposit | (i) secondary protons TOPAS makes below 0.5 MeV (origin count by energy): their share of the LET numerator; (ii) the engine's "true" against its NUM / DEN | (i) is below 1% of the numerator | E_Cut_Pro is cleared (its sign is in any case the wrong one: it lowers the engine) |
| | secondary electrons | both tallies are unrestricted and weight by the proton's whole electronic loss, so electrons cannot enter; the nuclear-off agreement before the peak (section 7) already shows it | | not run again |
| e | recoil protons, denominator | energy per primary lost by secondary protons in each region, engine against TOPAS (the denominators themselves); TOPAS secondaries include hydrogen recoils from elastic scattering and protons knocked on by neutrons, the engine has no neutrons | the secondary energy differs by the amount that explains the LET difference at equal secondary LET | yield or denominator; cannot be told from c without a run that switches elastic scattering off (only if time allows) |
| yardstick | nuclear models differ among themselves | TOPAS "true" with QGSP_BERT_HP against QGSP_BIC_HP, same tally | the engine lies within the spread of the two (or its distance from Binary is no larger than Bertini's) | ordinary model difference |
| | | | the engine is several times further from both than they are from each other | not explained by model choice; suspect the engine's nuclear data or sampling |

One fault of the first comparison is avoided by construction: there the region LET was the voxel LET averaged with each
voxel's total energy as weight, and a TOPAS voxel with energy but no proton step counts as LET 0. Here every region is a ratio of sums.
