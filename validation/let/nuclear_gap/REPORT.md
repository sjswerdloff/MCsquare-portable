# Why the engine's proton LET is above TOPAS with nuclear interactions on

30 December 2026. Engine: this branch at `e0a2829f` (the LET fix), built on the Studio. OpenTOPAS 4.3.0, Geant4 11.3.2.
The engine runs were made before #153 (slow deuterons and alphas) and #155 (own mass in scattering and energy loss, last elastic
bin) and were not repeated.
150 MeV, one pencil (sigma 3 mm), water, protons only (`LET_Protons_Only`), StopPow. One energy and one phantom: a careful
check, not a formal study. The plan, with what each outcome would rule out, is `PLAN.md`; it was committed (`5ddbaab`) before
any result was read. All tables are in `results.md` (written by `analyse_gap.py`); the numbers below are copied from it.
Brackets: standard error of the mean over seeds, in units of the last digit. LET in keV/um.

## Answer

**The gap is real, and most of it in the rings is TOPAS's lookup scorer, not the engine.** The scorer gives every step the
stopping power of its starting energy; a proton's last step then reads low, and with a 0.01 mm step limit it still does: the
last step then starts at up to 0.5 MeV, where the stopping power is 41 keV/um, while the mean over the last 0.5 MeV is 60. Slow secondary
protons end everywhere in the plateau, so the plateau reads low wherever they matter.

**No engine error was found that explains the gap.** The engine's own table (0.5 MeV rows) adds 0.3% or less here. What is
left after the scorer has either sign, depending on region and depth. In the rings it is of the size by which two Geant4 nuclear
models differ from each other, so a difference between nuclear models is enough to account for it. On the axis near the entrance a remainder of 4% (three
standard errors) is larger than that, and its cause was **not separated**.

Two gaps are given, both against the same TOPAS lookup at 0.01 mm. The **recorded gap** uses the LET the engine recorded (its own
numerator / denominator). The **common-scale gap** uses the engine's LET rebuilt from W, on the same energy bins as TOPAS's; only this
one splits into the three parts to its right. The difference between the two is what the rebuilding costs, and no part explains it.

| region, depth | recorded gap | recorded - rebuilt | common-scale gap | TOPAS scorer | engine's table (at most) | left over (engine - TOPAS, both "true") | yardstick: Bertini - Binary cascade |
|---|---|---|---|---|---|---|---|
| axis, 20-30 mm | +0.052(8) | +0.002(0) | +0.050(8) | +0.018(1) | +0.002(0) | +0.031(9) | -0.001(11) |
| ring 10-20 mm, 100-110 mm | +0.180(16) | +0.009(0) | +0.171(16) | +0.094(2) | +0.007(0) | +0.070(17) | +0.037(17) |
| ring 20-40 mm, 140-150 mm | +0.192(16) | +0.017(0) | +0.174(16) | +0.145(2) | +0.011(0) | +0.018(18) | +0.129(13) |
| whole cross-section, 20-30 mm | +0.002(2) | +0.002(0) | -0.000(2) | +0.033(0) | +0.002(0) | -0.036(3) | +0.003(4) |
| whole cross-section, 100-110 mm | -0.024(3) | +0.001(0) | -0.025(3) | +0.036(0) | +0.002(0) | -0.064(3) | +0.034(5) |

| region, depth | recorded gap / TOPAS lookup | scorer / recorded gap | scorer / common-scale gap | table / common-scale gap | left over / common-scale gap |
|---|---|---|---|---|---|
| axis, 20-30 mm | 7% | 35% | 36% | 4% | 62% |
| ring 10-20 mm, 100-110 mm | 9% | 52% | 55% | 4% | 41% |
| ring 20-40 mm, 140-150 mm | 6% | 76% | 83% | 6% | 10% |

- **Rings:** in the 20-40 mm ring what is left over is not separated from zero. In the 10-20 mm ring it is +0.070(17), four
  standard errors, on the same side of Binary cascade as Bertini (+0.037(17)), and the engine is not above Bertini itself (2.147(2)
  against 2.162(2)). That is consistent with an ordinary model difference.
- **Axis, 20-30 mm:** the scorer explains about a third. The rest, +0.031(9), is 4% of the LET and three standard errors, and the
  two Geant4 lists agree with each other there (-0.001(11); TOPAS "true" is 0.763(9), 0.764(1) and 0.764(11) in its three arms, the
  engine 0.794(2)). By the plan's rule this is not explained by the choice of nuclear model within Geant4. It sits in the
  secondary protons: on the axis the engine's lose 19 to 26% more energy below 10 MeV than either list's (table below), with
  the same share of the energy. Whether that is the engine's nuclear data (ICRU 63) against Geant4's cascades or something in
  how the engine samples them was not separated; the one sampling candidate found (below) moves it the wrong way.
- **Whole cross-section:** the agreement "within 2%" of `../REPORT.md` was two opposite effects cancelling. With the true LET
  on both sides the engine is 1.5 to 5% **below** TOPAS, largely because TOPAS has more low-energy protons from elastic
  scattering (hydrogen recoils, and protons knocked on by neutrons, which the engine does not transport); the scorer's deficit hid it.
- The sign is not uniform: in both rings at 20-30 mm the engine is below TOPAS (by 12 and 15% in "true"; `results.md`). The three places quoted
  in `../REPORT.md` are places where it happens to be above.

The slabs are 10 mm deep, not the single 1 mm depths of `../REPORT.md`; the LET in the outer ring rises quickly with depth near
140 mm, so the values differ from those quoted there. At those 1 mm depths the engine's tally gives 0.780(5), 2.187(4), 3.094(9), against
0.801(6), 2.191(5), 3.110(5) there (a region ratio of sums here, a voxel-weighted mean there).

## The instrument, and its checks

Neither code's LET scorer is the reference. Both are reduced to W(E), the energy protons lose while they have kinetic energy E,
per region, depth and energy bin (30 logarithmic bins a decade), primaries and secondaries apart; then one stopping power
(NIST PSTAR below 2 MeV as carried by Geant4, the engine's Geant4 table above) gives:
"true" = sum W S / sum W, and "lookup" = what a scorer reads that gives a step the stopping power of its start.

- Engine: `let_gap_diag.h` + `diag.patch`, a tally compiled into a copy only. It records W and exactly what the engine adds
  to its LET numerator and denominator. Nothing in `src/` is changed by this study.
- TOPAS: proton fluence binned by the energy at the start of the step. A step that starts at E runs min(step limit, range) and
  ends at the energy the range gives, so track length per bin gives the steps, their losses and where in energy they lie.

| check (each could have failed) | result |
|---|---|
| diagnostic build against plain build, 1 thread, seed 7 | `Dose.raw` and `LET.raw` byte-identical; another seed differs (`diag_identity.log`) |
| tally's numerator / denominator against the LET the engine writes, nuclear off, 8 depths to beyond the peak, axis and whole | equal to 1e-5 (`check_diag_vs_engine.log`) |
| TOPAS's own ProtonLET lookup against the lookup rebuilt from fluence, whole cross-section | 0.01 mm arm: 0.894(11) against 0.893(11) at 20.5 mm, 9.499(11) against 9.519(11) at R80; 0.1 mm arm: 0.845(4) against 0.844(4), 7.749(7) against 7.782(7) |
| rebuilt "true", nuclear off, at R80: 0.01 mm arm, 0.1 mm arm, "own: true" of `../REPORT.md` | 10.634(9), 10.747(52), 10.655(6); at R80 - 3 mm: 5.004(13), 5.088(28), 4.976(8) |
| energy conservation of the rebuilt W, nuclear off (energy held below 0.5 MeV / 0.5 MeV; must be 1) | 1.007 at 0.01 mm; **1.038 at 0.1 mm** |
| zero-LET voxels in the first comparison (energy in TOPAS voxels with no proton step) | 0.3% or less; the first comparison's numbers are reproduced (`zero_voxels.log`) |

Two limits of the instrument, both measured:

1. **At a 0.1 mm step limit the TOPAS tally reads track ends 1 to 4% high.** A last step cut in two by a scoring boundary is
   counted partly twice. At 0.01 mm it is 0.7% or less. So the TOPAS "true" values used for the gap are from the 0.01 mm arm
   (9 seeds, 660000 histories); the 0.1 mm arms (1e6 histories each) are used only for differences between lists run the same way.
2. **The energy bins are 8% wide**, and primaries at one depth sit at one energy inside a bin. Both codes' plateau values on
   the binned scale are off by the same amount (nuclear off, 20.5 mm: engine 0.565, TOPAS 0.566, where both scorers give 0.573;
   100.5 mm: 0.826 and 0.827 against 0.821). Differences between columns of one table are not affected; absolute values are, by up to 1.4%.

## The candidates

**(a) Statistics: ruled out.** With new seeds and a ratio of sums over each region, the engine stays above TOPAS's lookup at 0.01 mm by 6 standard errors or more in all three places, on either scale. On the common scale: axis, 20-30 mm: engine 0.796(2), TOPAS lookup at 0.01 mm 0.745(8), difference +0.050(8); ring 10-20 mm, 100-110 mm: engine 2.155(2), TOPAS lookup at 0.01 mm 1.983(16), difference +0.171(16); ring 20-40 mm, 140-150 mm: engine 3.589(0), TOPAS lookup at 0.01 mm 3.415(16), difference +0.174(16). As recorded, the engine's values are 0.797(2), 2.164(2) and 3.607(0).

**(b) TOPAS's lookup scorer: confirmed, the largest part in the rings.** Same tracks, same arm: "true" minus lookup at
0.01 mm is +0.018(1) on the axis, +0.094(2) and +0.145(2) in the two rings, and 0.033 to 0.036 over the whole cross-section, with standard
errors of 0.003 or less because the two are computed from the same steps. A second route gives the same: the engine's own
W read through the same lookup rule drops by 0.021, 0.092 and 0.141 in the three places, and against that like-for-like number
the common-scale gap shrinks to +0.028(8), +0.071(16), +0.021(16). At 0.1 mm the scorer is worse (whole cross-section, 20-30 mm: lookup 0.859(2), true 0.961(3)).
TOPAS's default (step) scorer was not looked at again; `../REPORT.md` section 4 shows it is unusable in the plateau at small steps.

**(c) Secondary proton spectra and yields: they differ, and this is the remainder.** Energy lost by secondary protons per
primary, and where in proton energy it is lost (10 mm slab at 100-110 mm, whole cross-section; MeV x 1000):

| | engine | engine, what-if | TOPAS bic 0.01 | TOPAS bic 0.1 | TOPAS bert 0.1 | TOPAS noel 0.1 |
|---|---|---|---|---|---|---|
| all energies, MeV x 1000 | 484 | 499 | 641 | 645 | 816 | 517 |
| 0-0.5 MeV | 8.216(28) | 8.264(12) | 13.84(12) | 14.46(18) | 15.65(11) | 9.09(11) |
| 0.5-2 MeV | 23.562(83) | 24.174(36) | 34.25(31) | 34.83(46) | 37.80(26) | 25.53(34) |
| 2-10 MeV | 97.23(36) | 101.98(21) | 128.9(17) | 127.7(15) | 142.5(11) | 103.25(87) |
| 10-50 MeV | 265.40(52) | 268.2(11) | 346.1(47) | 349.0(37) | 440.6(25) | 289.7(12) |
| 50-200 MeV | 89.11(93) | 96.6(15) | 117.6(17) | 119.1(12) | 179.6(16) | 89.4(11) |
| **axis, 20-30 mm:** below 10 MeV | 4.69 | 5.24 | 3.93 | 3.96 | 3.91 | 3.71 |

"Secondary" is not the same set in the two codes: the engine's run without secondary protons still transports hydrogen
recoils (see below), so they count as primaries there, while TOPAS counts them as secondaries. TOPAS without elastic
scattering ("noel") is the like-for-like column for the engine's secondaries: protons from inelastic interactions.
Against it the engine's inelastic secondary energy is within 10% at 20-30 and 100-110 mm and 17% above at 140-150 mm, while Bertini is 9 to 43% above Binary cascade (`results.md`).

**(d) Cut-offs and local deposit: small, and of the wrong sign.** TOPAS makes 0.007 to 0.010 secondary protons per primary
and cm below the engine's `E_Cut_Pro` (0.5 MeV); all of them are elastic recoils (none without elastic scattering). Taking
them out lowers TOPAS's true LET over the whole cross-section by 0.3 to 0.7%. The engine leaves such protons out of the LET, so this
makes the engine lower, not higher. Secondary electrons cannot enter: both tallies are unrestricted and weight by the proton's
whole loss, and the codes agree with nuclear off.

**(e) Elastic recoil protons and the denominator: a real difference between the codes, not separated further.** Removing hadron
elastic scattering from TOPAS changes the whole-cross-section LET from 0.961(3) to 0.869(6) (20-30 mm) and from 1.269(4) to
1.135(3) (100-110 mm): elastic recoils carry about a tenth of the LET there. The engine has hydrogen recoils above 0.5 MeV
from primaries above 10 MeV, isotropic in the centre of mass (`compute_nuclear_interaction.c:227-274`), and no neutrons. Which
part of the 1.5 to 5% whole-cross-section deficit is recoils from protons and which from neutrons was **not separated**.

**Yardstick.** QGSP_BERT_HP in place of QGSP_BIC_HP, everything else the same (0.1 mm, 1e6 histories each, same tally): the last
column of the first table, and over the whole cross-section +0.003(4), +0.034(5), +0.060(1) at the three depths. The engine
differs from Binary cascade by about as much, with the other sign.

## The engine: what was found

1. **No error in the LET scoring.** The tally reproduces the engine's LET to 1e-5, the engine's own numerator differs from "true" by
   1.1% or less in the regions and depths of `results.md`. Its 0.5 MeV table between 0.5 and 2 MeV (item 1 of section 7 of `../REPORT.md`)
   is up to 0.5% of that; the rest comes from rebuilding the LET from energy bins and wasn't separated further.

2. **A candidate defect in how a secondary's energy is drawn; measured, and not the cause of the gap.**
   `Compute_Nuclear_Inelastic_proton`, `src/compute_nuclear_interaction.c:358-381` (the same construction for deuterons at 494, alphas at
   625 and prompt gammas at 757). The data file lists the emission spectrum at equally spaced energies E_0 = 0 ... E_n. The code
   adds the listed values up (`:358-370`), draws on the total (`:374`), finds the interval i..i+1 (`Binary_Search`, `:375`) and places
   the energy linearly inside it (`:377-381`). The chance of the interval E_i..E_i+1 is therefore the listed value at its upper
   end. A few lines later the same rows are treated as points and interpolated between (the angular table, `:430-441`), and the
   angles are treated as points with bins centred on them (`data_nuclear.c:381-383`). Read as points, the interval's chance is
   the area under the curve; the engine's rule is that spectrum moved down by half a grid step (incident energy / 80).
   Minimal demonstration, from the table alone (`secondary_energy_sampling.py`, oxygen):

   | incident, MeV | protons in the first interval: engine | area under the curve | mean proton energy, MeV: engine | area |
   |---|---|---|---|---|
   | 50 | 0.064 | 0.032 | 15.52 | 16.14 |
   | 100 | 0.136 | 0.068 | 24.69 | 25.94 |
   | 150 | 0.196 | 0.098 | 34.38 | 36.26 |

   **Settled afterwards (`icru_energy_convention.py`): a listed energy is the centre of its bin, and neither column above is the
   right spectrum.** The public ENDF/B-VIII.0 evaluation comes from the same calculations. Binned on the table's grid, it fits
   the table within 2 to 7% with centred bins, and within 13 to 23% with either edge. The table also leaves out the protons
   below half a grid step, about 5% of them. The engine's shift and that omission nearly cancel in the mean energy: at 150 MeV
   in oxygen the evaluation gives 34.2 to 34.3 MeV, the engine 34.4, centred bins alone 36.3. So the rule must not be changed
   by itself. What is left is the shape: the engine has 20% of the protons in the first interval, and the evaluation 16%.

   Before that was known, the worth of the "area" rule to the LET was measured with a
   what-if build (`whatif_area.patch`, protons only, a copy on the Studio): the true LET changes by +0.012(3) on the axis at 20-30 mm, -0.005(5) and +0.071(1) in the two ring places, +0.019(1) and +0.006(1) over the whole cross-section (20-30 and 100-110 mm). It moves the engine
   towards TOPAS over the whole cross-section and away from it on the axis; it does not explain the gap. It would change the
   dose (secondary protons carry 5% more energy at 150 MeV, which is now known to be wrong). Not fixed.

3. **`Simulate_Secondary_Protons False` does not stop hydrogen recoil protons.** `Compute_Elastic_PP`
   (`compute_nuclear_interaction.c:227-274`) never reads the switch; `:389` (inelastic) does. Seen in the run: with the switch
   off, protons still lose 0.011(0) MeV per primary in the 20-40 mm ring at 20-30 mm with a LET of 4.827(42) keV/um, which
   primaries cannot have there. Default runs are not affected. Not fixed.

4. Noticed while reading, unrelated to LET: `compute_nuclear_interaction.c:300`, the last angular bin of nuclear elastic
   scattering started at `cos(175.5 deg)` where the table's bin (`data_nuclear.c:144`) starts at 177.5. Fixed since, in #155.

## Not checked, and what I am unsure of

- One energy, one phantom, one voxel size; no layered phantom, no spread-out peak. Depths beyond 150 mm in the rings.
- Upstream MCsquare was not compared for item 2 or 3.
- The dose effect of item 2. Deuterons and alphas (the same sampling lines) were not touched in the what-if.
- Neutron-made protons against hydrogen recoils in TOPAS (e): one run without elastic scattering removes both.
- The TOPAS "true" tally rests on continuous slowing down for the end of a step; its support is the nuclear-off agreement with
  "own: true" at 0.01 mm and energy conservation to 0.7%. A scorer written into TOPAS that reads each step's two energies would be the
  independent tally; it was not built.
- The cause of the axis remainder (+0.031(9)). It is three standard errors with 9 TOPAS seeds of unequal size, and the 0.1 mm arm agrees; I take it as real but have not found where it comes from.
- Standard errors are from 4 seeds (engine, 0.1 mm arms) and 9 seeds of unequal size (0.01 mm arm); the nuclear-off arms have 2 seeds.
- INCL was not run: this TOPAS build offers no INCL hadron module in its modular list (only the ion one).

## Departures from the plan

- The 0.01 mm arm became the main TOPAS arm and got five more seeds of 100000, after the energy-conservation check showed the
  tally reading track ends high at 0.1 mm. The plan had the 0.1 mm arm as the main one.
- Added after the first results: TOPAS without elastic scattering ("noel"), and the what-if build of the engine.
- Check 2 of the plan was made against the engine's own output files of the same run (nuclear off), not against earlier runs.

## Reproduce

On the Studio, in `~/ai/shared/gpu-mc-step1/let_nuclear_gap/` (reduced results kept there: `topas/*.npz`, `c/*.bin`, logs):
copy this folder's files there; `build_diag.sh <checkout>`, `diag_identity.sh`, `batch_c_gap.sh`, `batch_topas_gap.sh`,
`batch_topas_gap2.sh`, `build_whatif.sh`, `batch_c_whatif.sh`, `check_diag_vs_engine.py . 1`, `zero_voxels.py ../let`,
`analyse_gap.py . > results.md`. TOPAS on 6 threads and the engine on 1, all at nice 19. Nothing outside that folder was changed.
