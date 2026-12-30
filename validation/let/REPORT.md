# Dose-averaged LET written by MCsquare-portable, read from the code and compared with TOPAS

29 December 2026. Engine: main `fbf564c7` built on the Studio (`~/ai/shared/gpu-mc-step1/engine/MCsquare_arm64`). OpenTOPAS 4.3.0, Geant4 11.3.2.
A careful check, not a formal study: one energy (150 MeV), one pencil (sigma 3 mm), 1 mm voxels, synthetic phantoms, 4 seeds an arm.
All tables are in `results.md` (written by `analyse.py`); the numbers below are copied from it. Brackets are the standard error of the
mean over 4 seeds, in units of the last digit. LET is in keV/um.

## Verdict

**Right only for some uses.** With `LET_Calculation_Method StopPow`, in water, nuclear off, the C gives the unrestricted
dose-averaged LET of the protons to within 0.5% from the entrance to 10 mm before R80. From about 5 mm before R80 onwards it is too
low, by 19% at R80, because the step in which a proton stops is never given to the LET scorer. Outside water it is not the
quantity RBE models take: it is the stopping power of the medium times the voxel's density. With nuclear interactions on it
includes deuterons and alphas, which TOPAS's ProtonLET does not, and that doubles the entrance value.

**Sections 1 to 6 describe the engine before the fix (`fbf564c7`). Section 7 is the fix and the same comparison after it. Section 8
(30 December) is the LET of slow deuterons, alphas and protons, issue #147: what the two errors were worth, and their fix. Section 9 is
the LET of several 4D phases or fractions (defect 6), issue #148.**

## 1. What the C computes

`LET_Scoring` (`src/compute_scoring.c:255-269`) adds, once per step and per particle, to the voxel holding a random point of the step:

- numerator, DepositedEnergy (`:261`): `M * dE * dE / step`; StopPow (`:264`): `M * dE * stop_pow`
- denominator (`:267`): `M * dE`

`dE` is the continuous loss of the step plus the energy of a hard collision (a delta electron above `Te_Min`, left where it is made) at
the end of it (`src/compute_hadron.c:407`). The output is numerator / (denominator x 1e7) (`compute_scoring.c:337`): eV/cm to keV/um.

- **stop_pow** (`compute_hadron.c:96-100`): voxel density x charge^2 x the material's tabulated total mass stopping power at T/mass
  (`compute_EM_interaction.c:28`), at the start of the step. For StopPow it is then averaged with the same at the energy after the
  step's losses (`compute_hadron.c:366-372`). It is the unrestricted stopping power: nothing is subtracted for hard collisions.
- **Density and units:** the density stays in. The result is the linear stopping power in the medium at the voxel's density, in keV/um.
  It is not divided by density and it is not a stopping power in water.
- **Particles:** every transported particle: primaries, and secondary protons, deuterons and alphas when their switches are on. Left
  out, although their energy is in the dose: recoil nuclei (`compute_nuclear_interaction.c:144`, `:206`, `:326`), and secondaries
  made below `E_Cut_Pro` or with their switch off (`:270`, `:388-389`, `:517-518`, `:648-649`). These are scored as energy by
  `compute_hadron.c:420-421` only.
- **At the cut-off:** when the continuous loss would take a particle to `E_Cut_Pro` (0.5 MeV) or below, all its remaining energy is
  deposited as dose and the particle is marked finished (`compute_hadron.c:291-294`). A finished particle skips the block that calls
  `LET_Scoring` (`:385`). So that step, the whole remaining energy, is in neither numerator nor denominator. With
  the default step rule this is 0.598 MeV per proton on average (measured in the copy of section 4), the part of the track with the
  highest LET (mean stopping power over the last 0.5 MeV: 60 keV/um, from NIST PSTAR). A particle taken below the cut-off by a hard collision
  instead is scored (`:402-407`).
- **Table:** one row every 0.5 MeV (`define.h:37`), read by linear interpolation; the first row of `G4_Stop_Pow.dat` is 0 at 0 MeV.

### Defects and omissions found

| # | Where | What | Effect |
|---|---|---|---|
| 1 | `compute_hadron.c:291-294` with `:385` | the stopping step is not LET-scored (both methods) | measured: -1.7% at R80 - 5 mm, -9% at R80 - 3 mm, -17% at R80 - 1 mm, -19% at R80, -23% at R80 + 3 mm (section 4) |
| 2 | `compute_hadron.c:99`, `:370` | density left in the LET | measured: lung 0.182 where the value per unit density is 0.700; bone 1.033 against 0.558; air 0.001 against 0.737 |
| 3 | `compute_scoring.c:261` | DepositedEnergy depends on step length: `dE` includes the hard collision that ends a step whose length is drawn at random (`compute_hadron.c:175`) | measured: +65% at the entrance (0.944(13) against 0.573), with visible seed scatter; -1.6% at R80 relative to StopPow |
| 4 | `compute_hadron.c:389-398` | a step that ends in a nuclear interaction is not LET-scored | not isolated |
| 5 | `compute_scoring.c:126` | `index > Nbr_voxels` should be `>=`: a point exactly on the far z face with x and y index 0 writes one past the end of both LET arrays | not exercised here; read only |
| 6 | `compute_simulation.c:198` | over 4D phases and fractions the LET maps are averaged by phase and fraction weight, not by dose | read only here; run and fixed in section 9 |

No double counting was found: `LET_Scoring` has one call site and each step reaches it at most once.

## 2. What TOPAS's ProtonLET computes (`scoring/TsScoreProtonLET.cc`, OpenTOPAS 4.3.0 source)

- Protons only, primary and secondary (`:145`). Dose-averaged by default: weight = energy deposited in the step plus the kinetic
  energy of the electrons the step produced (`:171`, `:190`), so the weight is the proton's whole electronic loss.
- Default: LET of the step = that energy / step length (`:182`). With `UsePreStepLookup`: Geant4's unrestricted electronic stopping
  power in the step's material at the energy at the start of the step (`:180`).
- Divided by the material's density (`:195`); unit MeV/mm/(g/cm3). It is the medium's mass stopping power, not water's.
- Default mode only: a step is dropped from numerator and denominator if its LET per density is 100 keV/um or more (`:77`, `:194`);
  secondary electrons are not added below 0.1 g/cm3 (`:99`).

**Matching definitions.** C StopPow corresponds to ProtonLET with `UsePreStepLookup` ("TOPAS lookup"); C DepositedEnergy corresponds to
the default ("TOPAS step"). Both codes are unrestricted. They cannot be matched in three places: density (the C must be divided by
it), particles (the C adds deuterons and alphas), and the end of the track (the C drops the last step; TOPAS keeps it but gives the
whole of it one stopping power, so its answer depends on its step limit: section 4).

## 3. Runs

`batch_all.sh`: C 1e7 primaries a seed; TOPAS 1e6 histories a seed, 0.1 mm step limit, option 0 electromagnetics, nuclear on =
the frozen list of `validation/topas/make_run.sh`. Same phantoms, beam and materials as `gpu-mc-step1/README.md`. The C's voxel LET
is averaged over a region with the voxel's energy as weight; TOPAS's cross-section value is its own scorer on one 400 x 400 mm bin
per mm. R80 differs between the codes by 0.18 mm, so the peak region is compared at depths relative to each arm's own R80.

### Water, nuclear off, whole cross-section

| depth | C StopPow | C DepositedEnergy | TOPAS lookup | TOPAS step | own: true | own: as C StopPow |
|---|---|---|---|---|---|---|
| 20.5 mm | 0.573(0) | 0.944(13) | 0.573(0) | 1.197(1) | 0.573(0) | 0.573(0) |
| 100.5 mm | 0.821(0) | 1.069(12) | 0.820(0) | 1.221(0) | 0.821(0) | 0.821(0) |
| 145.5 mm | 1.599(0) | 1.667(2) | 1.593(0) | 1.713(0) | 1.599(0) | 1.599(0) |
| R80 - 5 | 2.810(0) | 2.801(0) | 2.814(1) | 2.907(1) | 2.859(4) | 2.811(3) |
| R80 - 1 | 7.250(0) | 7.133(0) | 6.793(0) | 8.176(0) | 8.723(7) | 7.257(6) |
| R80 | 8.606(1) | 8.464(1) | 7.929(1) | 9.839(2) | 10.655(6) | 8.613(4) |
| R80 + 3 | 11.890(5) | 11.697(5) | 10.558(7) | 13.943(11) | 15.45(2) | 11.859(14) |

On the axis (four 1 mm columns) the picture is the same: at R80, C StopPow 8.521(6), TOPAS lookup 7.856(16), TOPAS step 9.73(2),
own true 10.507(19). The agreement of C StopPow and TOPAS lookup in the plateau is agreement of scorer arithmetic and units: both
read Geant4's stopping powers. The same pipeline shows disagreement wherever the code reading predicts one.

TOPAS's default scorer is not a reference in the plateau at this step limit: 1.197 against 0.573, and 2.78(15) with its cap removed.

### Water, nuclear on

| | C StopPow, default (p, d, alpha) | C StopPow, deuterons and alphas not transported | TOPAS lookup |
|---|---|---|---|
| cross-section, 20.5 mm | 1.648(6) | 0.820(1) | 0.835(1) |
| cross-section, 100.5 mm | 1.601(1) | 1.092(1) | 1.129(2) |
| cross-section, R80 | 8.474(1) | 8.462(2) | 7.752(2) |
| axis, 20.5 mm | 1.586(19) | 0.730(3) | 0.687(9) |
| axis, 100.5 mm | 1.426(18) | 0.931(4) | 0.931(10) |
| ring 10-20 mm, 20.5 mm | 3.08(3) | 2.678(11) | 2.91(5) |
| ring 10-20 mm, 100.5 mm | 2.628(12) | 1.909(5) | 1.860(11) |
| ring 20-40 mm, 100.5 mm | 3.20(2) | 2.840(5) | 2.878(19) |
| ring 20-40 mm, 140.5 mm | 3.005(12) | 2.748(6) | 2.495(10) |

With only protons reaching the scorer, the C is within 4% of TOPAS lookup over the cross-section up to 5 mm before R80, and within
about 10% on the axis and in the rings out to 40 mm at 20.5, 100.5 and 140.5 mm (largest differences: +6% on the axis at 20.5 mm, -8% in the 10-20 mm ring at 20.5 mm,
+10% in the 20-40 mm ring at 140.5 mm; these are larger than the statistical errors). The middle column is a diagnostic: it moves
the deuterons' and alphas' energy to where they are made, which changes the dose slightly. The default C is about twice TOPAS at
the entrance because it counts deuterons and alphas. Which is wanted depends on what the RBE model was fitted with; not looked up here.

### Layered (bone, lung, air), nuclear off, whole cross-section

| depth | material | C StopPow | C StopPow / density | TOPAS lookup |
|---|---|---|---|---|
| 45.5 mm | bone 1.85 | 1.033(0) | 0.558(0) | 0.559(0) |
| 90.5 mm | lung 0.26 | 0.182(0) | 0.700(0) | 0.700(0) |
| 145.5 mm | air 0.0012 | 0.001(0) | 0.737(0) | 0.738(0) |
| 180.5 mm | water | 1.165(0) | 1.165(0) | 1.163(0) |
| R80 | water | 8.596(0) | 8.596(0) | 7.918(2) |

Divided by density the C equals TOPAS to 0.2% in every layer. The peak, in water behind the layers, repeats the water case.

## 4. Independent check, and what decides the peak region

`own_letd.py` copies the readable transport `gpu-mc-step1/reference.py` (the engine's formulas in numpy; so it shares the engine's
transport, not its scorer) and tallies LET from first principles: a proton going from energy a to b adds the integral of the
stopping power from b to a, to rest, with NIST PSTAR below 2 MeV. That is "own: true". The same run also tallies what
`LET_Scoring` would add as read in section 1 ("own: as C"). 2e5 protons a seed.

- "own: as C StopPow" reproduces the engine everywhere (R80: 8.613(4) against 8.606(1)): the reading of the code is right.
- "own: true" is higher from R80 - 5 mm on. The difference is defect 1.

Two follow-up runs (`batch_more.sh`), each of which could have contradicted this:

| at R80, cross-section | LET |
|---|---|
| own: true | 10.655(6) |
| C StopPow, `E_Cut_Pro` 0.5 (default) | 8.606(1) |
| C StopPow, `E_Cut_Pro` 0.1 | 9.316(1) |
| own: as C StopPow, cut-off 0.1 | 9.324(8) |
| TOPAS lookup, 0.1 mm step limit | 7.929(1) |
| TOPAS lookup, 0.01 mm step limit | 9.756(17) |
| TOPAS step, 0.1 mm step limit | 9.839(2) |
| TOPAS step, 0.01 mm step limit | 10.560(20) |

- Lowering the engine's cut-off moves it as the copy predicts, but not all the way: the engine's table below 0.5 MeV is a straight
  line to zero, about a third of the real stopping power there.
- TOPAS's own answer near the peak moves by 23% (lookup) with its step limit, towards "own: true". With 0.01 mm steps its default
  scorer is within 1% of "own: true" at R80 - 1 and R80 (8.743(11) against 8.723(7); 10.560(20) against 10.655(6)) and 2% low
  at R80 + 2. In the plateau the same scorer is then worse (3.466(1) against 0.573).

So near the peak there is no single TOPAS number to agree with: at the 0.1 mm step limit used for the dose validation, TOPAS lookup
is 8% below the C and TOPAS step 14% above it at R80. The value both converge on with fine steps is the one "own: true" gives, and the
C is 19% below that at R80.

## 5. Which method for RBE

**StopPow.** It is the defined quantity wherever protons are not stopping, has almost no statistical noise, and by construction does not
depend on step length. DepositedEnergy is biased by an amount that depends on step length (defect 3) and should not be used. Before StopPow
is used for a variable-RBE model, three things have to be dealt with, none of which is done here:

1. divide by density, or better score the stopping power of water at the particle's energy (defect 2);
2. decide which particles the model's LET means, and match it (the default counts deuterons and alphas);
3. score the stopping step (defect 1), which needs a mean stopping power for the end of the track that the 0.5 MeV table cannot give.
   Until then the LET is 9-23% low between R80 - 3 mm and R80 + 3 mm, where variable RBE matters most.

## 6. Not tested

Other energies, spread-out peaks, fields; voxel sizes other than 1 mm; the engine's other compile options (random hinge, Fippel);
`Independent_scoring_grid`; real CT with the clinical HU conversion; the effect of defects 4, 5 and 6; whether "own: true" would
change with a different transport (it shares the engine's formulas; its support from another code is the 0.01 mm TOPAS run only);
TOPAS with another electromagnetic option; nuclear on in the layered phantom; LET of deuterons and alphas against any reference;
any RBE model. Upstream MCsquare was not compared. Statistical errors are from 4 seeds only.

## 7. The fix, and the comparison after it

Source commits `48261183`, `304b4565` and `47c28400` on this branch; results in `3a2e5a2c`. Only the LET changed; `src/compute_hadron.c`, `src/compute_scoring.c`, `src/data_config.c`.

**What changed (StopPow)**

- **Stopping step (defect 1).** A particle that stops, by its continuous loss or by a hard collision, adds all the energy it had at
  the start of the step, with the integral of its stopping power from that energy down to rest (`LET_Track_End`,
  `compute_scoring.c`). Below 2 MeV per nucleon the integral is NIST PSTAR's for protons in water (the 60 values Geant4 11.3.2
  carries, in the code with the citation), times charge^2 and mass number for other particles at the same energy per nucleon,
  times the voxel's density and the tables' medium / water stopping-power ratio. This departs from the request in two places,
  for the physics. (a) The part of the step above the cut-off is not given 0.5 x (S(T0) + S(E_Cut_Pro)): for an alpha or a
  deuteron, or a low cut-off, S(E_Cut_Pro) lies in the first table row, which is a straight line to zero; the integral from the
  particle's whole energy covers both parts with one formula and no special case. (b) The medium / water ratio is taken at the
  particle's energy per nucleon but never below 0.5 MeV, the first table row that means anything, rather than at E_Cut_Pro.
  `E_Cut_Pro` above 2 MeV is refused with a message when LET is scored with StopPow, and so is `E_Cut_Pro` below 0.5 MeV: the
  fixed engine run with 0.1 MeV gave 9.855(1) at R80 against 10.657(10) from "own: true" with the same cut-off, 7.5% low,
  because the ordinary steps between 0.5 and 0.1 MeV then read the first table row. Not silently wrong, but not handled either.
- **Particle taken below the cut-off by an event.** By a hard collision: before, its whole step, remaining energy included, got the
  mean of S(T0) and a first-row value; now the same integral as above. By a nuclear (elastic) event: before, nothing; now the
  remaining energy is scored as an end of track. Secondaries born below the cut-off are still not in the LET.
- **Step ending in a nuclear interaction (defect 4).** Its continuous loss is scored with the step's mean stopping power.
  Measured by building the fixed engine without this one line: it lowers the LET by 0.3% between R80 - 3 mm and R80
  (10.578(2) against 10.614(2) at R80) and by 0.15% or less elsewhere.
- **`LET_In_Water`** (new, off by default): the stopping power of water at unit density at the particle's energy.
  **`LET_Protons_Only`** (new, off by default): only protons are scored; deuterons and alphas are still transported.
- **DepositedEnergy (defect 3)**: unchanged, also where the fixes above apply. Choosing it prints a warning; with `LET_In_Water` it
  is refused. StopPow was already the default; the config text now says what each setting gives.
- **Far-face index (defect 5)**: `>=` in `get_single_scoring_index`. The same class, not touched: `compute_scoring.c:111-112`
  (the vector version: `> Grid_end`, `v_index > Nbr_voxels`), `:120` (`> Grid_end` lets a point on a far face through; x exactly on
  the low face lands in the next row), `:156` and `:192` (`CT_ID > ct->Nbr_voxels`).

**The dose is unchanged.** `dose_identity.sh`, 1 thread, seed 7, 2e5 primaries, engine before against engine after: `Dose.raw` is
byte-identical in all 12 cases (water and layered; nuclear off and on; LET off, LET on, LET on with both options); a control with
another seed differs (`dose_identity.log`). The far-face change cannot reach the dose: `get_single_scoring_index` serves
only the LET and prompt-gamma scorers, and the dose uses the vector version. A LET or prompt-gamma deposit exactly on the far
face used to be written past the grid and is now dropped. `dose_identity.sh` needs the phantoms, tables and beam files of
`~/ai/shared/gpu-mc-step1` on the Studio and an engine built before and after the change; they are not in the repository.

**Tests** (`make test_let_track_end`, `make test_let_options`; in both CI files). `test_let_track_end` uses nothing new, so it
builds against the source before the fix, where 11 checks fail: the four stopping steps score 0.0000 MeV where 0.4 or 0.6 MeV is
expected (water 0.4 and 0.6 MeV, bone 0.4 MeV, alpha 0.4 MeV); of 300000 steps of a 150 MeV proton 215 gave the LET nothing and
none of the 133 that ended in an inelastic interaction was scored; the far-face point got index 1500 of 1500. After: stopping
steps 63.49, 56.17 (hand values 63.45, 56.13 keV/um), bone 93.93 (93.87), alpha 276.58 (276.6); 0 unscored steps, 133 of 133
scored at 0.53-0.56; index -1. Three further checks were added after an independent review found code whose removal no
test noticed: energy left on the spot by a nuclear interaction stays out of the LET; the rest of a proton that an elastic event
takes below the cut-off is in it; the part of a track end above 2 MeV per nucleon is counted. Each was seen to fail with its code
removed. One branch has no test: a hard electron collision that ends a proton, which did not occur in 1e6 protons. `test_let_options` cannot exist before the fix; each option is tested against the same case
with the option off.

### Water, nuclear off, whole cross-section, relative to each arm's own R80

| depth | C before | C after | own: true | TOPAS lookup 0.1 mm | TOPAS step 0.1 mm | TOPAS lookup 0.01 mm | TOPAS step 0.01 mm |
|---|---|---|---|---|---|---|---|
| R80 - 10 | 1.808(0) | 1.808(0) | 1.807(0) | 1.813(0) | 1.893(0) | 1.812(1) | 2.403(1) |
| R80 - 5 | 2.810(0) | 2.869(0) | 2.859(4) | 2.814(1) | 2.907(1) | 2.863(3) | 3.194(3) |
| R80 - 3 | 4.516(0) | 5.029(1) | 4.976(8) | 4.404(1) | 4.886(2) | 4.804(12) | 5.178(13) |
| R80 - 1 | 7.250(0) | 8.832(0) | 8.723(7) | 6.793(0) | 8.176(0) | 8.112(10) | 8.743(11) |
| R80 | 8.606(1) | 10.800(2) | 10.655(6) | 7.929(1) | 9.839(2) | 9.756(17) | 10.560(20) |
| R80 + 3 | 11.890(5) | 15.738(7) | 15.45(2) | 10.558(7) | 13.943(11) | 13.85(3) | 15.20(3) |

Before R80 - 10 mm nothing changed (0.573, 0.821, 1.599 at 20.5, 100.5, 145.5 mm in all of C before, C after, own and TOPAS lookup).
Layered, nuclear off, behind the layers: the same (R80: 8.596(0) before, 10.786(0) after, TOPAS lookup 0.1 mm 7.918(2)).

### Water, nuclear on, protons only (`LET_Protons_Only`), against ProtonLET

| | C after | TOPAS lookup 0.1 mm | TOPAS lookup 0.01 mm | TOPAS step 0.01 mm |
|---|---|---|---|---|
| cross-section, 20.5 mm | 0.910(1) | 0.835(1) | 0.892(8) | 3.671(8) |
| cross-section, 100.5 mm | 1.179(0) | 1.129(2) | 1.184(11) | 3.156(11) |
| cross-section, 145.5 mm | 1.925(1) | 1.839(1) | 1.911(6) | 2.677(5) |
| cross-section, R80 - 3 | 5.223(1) | 4.524(2) | 5.033(4) | 5.439(4) |
| cross-section, R80 | 10.557(2) | 7.752(2) | 9.514(19) | 10.30(2) |
| cross-section, R80 + 3 | 15.477(3) | 10.389(5) | 13.57(3) | 14.88(4) |
| axis, 20.5 mm | 0.801(6) | 0.687(9) | 0.747(11) | |
| ring 10-20 mm, 100.5 mm | 2.191(5) | 1.860(11) | 1.98(4) | |
| ring 20-40 mm, 140.5 mm | 3.110(5) | 2.495(10) | 2.80(9) | |

The 0.01 mm nuclear-on TOPAS runs are new (`batch_nuc_fine.sh`, 1e5 histories a seed); no nuclear-off TOPAS run was added.
With every particle scored (the default) the C gives 1.957(6) at 20.5 mm and 10.578(2) at R80; before, 1.648(6) and 8.474(1).

### Layered, nuclear off: `LET_In_Water`

| depth | material | C after | C after, `LET_In_Water` | TOPAS lookup (medium, per unit density) |
|---|---|---|---|---|
| 45.5 mm | bone 1.85 | 1.033(0) | 0.629(0) | 0.559(0) |
| 90.5 mm | lung 0.26 | 0.182(0) | 0.702(0) | 0.700(0) |
| 145.5 mm | air 0.0012 | 0.001(0) | 0.830(0) | 0.738(0) |
| water at 55.5, 130.5 mm | | 0.663(0), 0.777(0) | 0.663(0), 0.777(0) | 0.662(0), 0.777(0) |

TOPAS has no scorer for the LET in water in another material, so `LET_In_Water` has no outside reference here. Its values in
bone and air lie between the water values on either side, as the energy there requires; that is a consistency check only.

### Where it still disagrees, and why

1. **C after is 1.1% to 1.9% above "own: true" from R80 - 3 mm on** (10.800 against 10.655 at R80). Cause, measured before the
   fix: between 0.5 and 2 MeV the engine reads its 0.5 MeV table by straight lines, which lie above the real curve ("own: as C
   StopPow" 8.613 against "own: exact" 8.453 at R80, +1.9%). The same table moves the particles, so it is not touched here.
2. **Against TOPAS at its 0.1 mm step limit the C is now far above** (+36% on lookup, +10% on step at R80). That is TOPAS's
   step-limit dependence (section 4), not the C. At 0.01 mm: +11% on lookup, +2.3% on step, nuclear off; +11% and +2.5% nuclear on.
   TOPAS lookup still gives a whole last step the stopping power of its start, which is low; TOPAS step is the closer one there.
3. **Nuclear on, protons only, before the peak:** over the cross-section the C is within 2% of TOPAS lookup at 0.01 mm (about two
   standard errors of TOPAS). On the axis at 20.5 mm it is 7% higher, and in the rings beyond 10 mm about 11% higher (2.19 against
   1.98(4); 3.11 against 2.80(9)). Not explained: different nuclear models, or track ends TOPAS still undercounts, were not separated.
   **Separated since, in `nuclear_gap/REPORT.md`:** in the rings mostly TOPAS's lookup scorer at track ends,
   and what is left is of the size by which two Geant4 nuclear models differ. On the axis the scorer explains about a third; the
   rest, 4% of the LET, is unexplained. No engine error was found that explains it.
4. **Deuterons and alphas** have no reference: ProtonLET does not score them. Below 0.5 MeV per nucleon (a deuteron under
   1 MeV, an alpha under 2 MeV) their ordinary steps still read the first table row, which is too low; only their last step
   uses PSTAR. This is the same fault that makes a low cut-off wrong for protons, it is in the default configuration, and it
   is not fixed. The remedy is to take every step below 2 MeV per nucleon from the PSTAR integral (the difference of
   `LET_Track_End` at the two ends); not done here.
   **An alpha's last step is too high.** Its charge is taken as 2 to rest, as everywhere in the engine, but a slow alpha
   holds electrons. Mean stopping power to rest from 0.5 MeV: 2850 MeV cm2/g here, 1591 in NIST ASTAR (electronic, water),
   79% too high; from 0.4 MeV 2766 against 1457; from 2 MeV 2385 against 1906. So the two errors have opposite signs, and the
   net effect on the all-particle LET has not been measured. `LET_Protons_Only` is not affected by either.
   **Measured and fixed in section 9.**
5. **Not built or run:** the random-hinge and Fippel compile options; `Independent_scoring_grid`; E_Cut_Pro between 0.5 and
   2 MeV other than 0.5; real CT.

6. **The step in which a particle leaves the CT** is in the dose but not in the LET, as before the change (2e-6 of the proton
   energy at 150 MeV in water).

## 8. Slow deuterons, alphas and protons (issue #147)

30 December 2026. Before: `e0a2829f` (variant A). After: `5815dade` on `connor/let-slow-ions` (variant D).
Runs in `~/ai/shared/gpu-mc-step1/let_slow_ions/` on the Studio: 150 MeV, water (and layered), 1e7 primaries a seed, 4 seeds,
7 threads; tables in `results_slow_ions.md` there, written by `analyse_slow_ions.py`. Differences between variants are taken
seed by seed, so their errors are much smaller than those of the values.

### What the two errors were worth

Two more engines were built to take the errors apart. B: ordinary steps below 2 MeV per nucleon from the PSTAR integral, the
alpha still with charge 2 everywhere (error 1 alone repaired). C: the alpha's last step from ASTAR, ordinary steps as before
(error 2 alone repaired). Water, nuclear on, every particle scored, whole cross-section; change against A in percent:

| depth | A before | D after | B: error 1 repaired | C: error 2 repaired | D: the fix |
|---|---|---|---|---|---|
| 20.5 mm | 1.959(6) | 2.021(6) | +9.80(2) | -4.62(2) | +3.20(1) |
| 60.5 mm | 1.928(4) | 1.980(4) | +8.27(3) | -3.91(2) | +2.70(1) |
| 100.5 mm | 1.834(4) | 1.872(4) | +6.48(3) | -3.11(1) | +2.08(2) |
| 145.5 mm | 2.360(2) | 2.392(2) | +4.26(1) | -2.06(0) | +1.35(0) |
| R80 - 10 | 2.535(1) | 2.563(1) | +3.49(1) | -1.70(1) | +1.10(0) |
| R80 - 5 | 3.526(0) | 3.537(1) | +1.28(0) | -0.68(0) | +0.32(0) |
| R80 - 3 | 5.322(1) | 5.310(1) | +0.12(0) | -0.24(0) | -0.22(0) |
| R80 - 1 | 8.703(1) | 8.648(1) | -0.56(0) | -0.06(0) | -0.64(0) |
| R80 | 10.579(1) | 10.498(1) | -0.73(0) | -0.03(0) | -0.77(0) |
| R80 + 3 | 15.482(2) | 15.327(2) | -1.00(0) | -0.01(0) | -1.01(0) |

- **Error 1 (ordinary steps on the first table row) made the entrance LET 9% too low** (the inverse of +9.8%), falling to 4% at
  145.5 mm and nothing by R80 - 3 mm. **Error 2 (the alpha's last step) made it 4.6% too high** at the entrance, 2% at 145.5 mm.
  They did not cancel.
- D is not B plus C. Repairing error 1 with charge 2 (B) puts the alpha's ordinary steps below 2 MeV per nucleon on 4 x PSTAR,
  which is too high for the same reason as error 2. With ASTAR on those steps too, the fix as a whole raises the entrance LET by
  3.2%, and by 1.1% at R80 - 10 mm.
- From R80 - 3 mm on the change is a decrease, up to 1.0%. That part is the protons (next heading).
- On the axis the same pattern, slightly larger: +3.55(6)% at 20.5 mm, +1.48(4)% at 145.5 mm, -0.76(0)% at R80. In the rings
  beyond 10 mm, where secondary protons dominate, +0.2 to +1.1%.
- A reproduces the earlier runs of section 7 (1.957(6) at 20.5 mm and 10.578(2) at R80 there, 12 threads).

### The change

`LET_Step_Integral` (`src/compute_scoring.c`), called for every scored step that has an end below 2 MeV per nucleon
(`lane_let_step`, `src/compute_hadron.c`). The step adds the integral of the stopping power between the energy before it and
the energy after it (hard collision included, as that energy is in the step's denominator):

- **protons and deuterons:** NIST PSTAR (electronic, liquid water), the deuteron at the same energy per nucleon;
- **alphas:** NIST ASTAR (electronic, liquid water), 74 rows from 1 keV to 8 MeV, in `astar_water_nist.txt` as fetched on
  29 December 2026 from https://physics.nist.gov/cgi-bin/Star/ap_table.pl (material 276). Columns checked against the raw page:
  the header order is electronic, nuclear, total; electronic + nuclear equals total in all 121 rows; and the integral of
  1 / total from 1 to 8 MeV is 0.0072487 g/cm2 against 0.0072489 from the page's own CSDA range column. The file lacks the
  22.5 MeV row of the standard grid; nothing above 8 MeV is used.
- the last step of a track is the same integral down to zero (`LET_Track_End` now calls it), so the alpha's last step is
  ASTAR's too: 0.4 MeV alpha 145.67 keV/um, before 276.6.
- **other media:** water's integral x the voxel's density x the tables' medium / water stopping power, at the energy per
  nucleon the step starts with but not below 0.5 MeV: the rule the last step already had. **`LET_In_Water`:** water's integral.
  **`LET_Protons_Only`:** unchanged gate; a slow alpha's step is not scored, a slow proton's is.
- **DepositedEnergy:** untouched.

**The join.** A step that crosses 2 MeV per nucleon is split there: the part above is the mean of the ordinary table at its
two ends, as before, the part below is the integral. The tables do not meet exactly: for water at 2 MeV per nucleon the
ordinary table has 158.87 MeV cm2/g against PSTAR's 158.5 (-0.24%), and 4 x 158.87 = 635.5 against ASTAR's 630.1 at 8 MeV
(-0.85%). Nothing was scaled to hide this; a particle's LET steps down by that much as it passes 2 MeV per nucleon.

**Why not something else.** The proposal was kept. Considered: (a) repairing the engine's table instead: it also moves the
particles, so the dose would change. (b) An effective charge for the alpha (a formula) instead of ASTAR: a fit where the
measured table is at hand. (c) A higher top than 2 MeV per nucleon: at 2 MeV per nucleon the alpha's charge pick-up is already
negligible (ASTAR 630.1 against 4 x PSTAR 634.0, 0.6%), and the PSTAR copy in the code ends there.

**The dose is unchanged.** `dose_identity_slow_ions.sh`, 1 thread, seed 7, 2e5 primaries, A against D: `Dose.raw` is
byte-identical in all 12 cases (water and layered; nuclear off and on; LET off, on, on with both options); the control with
another seed differs (`dose_identity_slow_ions.log`). No random number is drawn by the new code. With 7 threads the engine is
not bit-reproducible (the depth-dose of A and D differs by up to 5e-5 at the same seed, 1e-3 between seeds), which is why
the proof uses 1 thread.

### Protons

A proton's ordinary steps between 0.5 and 2 MeV used straight lines between table rows, which lie above the real curve (3.8%
at 0.9 MeV). They now use PSTAR. Water, whole cross-section:

| depth | nuclear off: A | D | own: true | A / own - 1, % | D / own - 1, % | nuclear on, `LET_Protons_Only`: A | D | change, % |
|---|---|---|---|---|---|---|---|---|
| 20.5 mm | 0.573(0) | 0.573(0) | 0.573(0) | 0.00(0) | 0.00(0) | 0.910(1) | 0.907(1) | -0.31(1) |
| 100.5 mm | 0.821(0) | 0.821(0) | 0.821(0) | 0.00(0) | 0.00(0) | 1.182(1) | 1.179(1) | -0.24(0) |
| 145.5 mm | 1.599(0) | 1.599(0) | 1.599(0) | 0.02(0) | 0.02(0) | 1.925(0) | 1.922(0) | -0.14(0) |
| R80 - 5 | 2.869(0) | 2.867(0) | 2.859(4) | 0.36(13) | 0.28(13) | 3.324(0) | 3.317(0) | -0.22(0) |
| R80 - 3 | 5.029(1) | 5.010(1) | 4.976(8) | 1.08(17) | 0.69(17) | 5.223(1) | 5.201(1) | -0.42(0) |
| R80 - 1 | 8.831(0) | 8.770(0) | 8.723(7) | 1.25(8) | 0.54(8) | 8.668(1) | 8.608(1) | -0.69(0) |
| R80 | 10.799(1) | 10.712(1) | 10.655(6) | 1.35(6) | 0.53(6) | 10.559(1) | 10.475(1) | -0.80(0) |
| R80 + 3 | 15.740(5) | 15.579(5) | 15.452(25) | 1.86(16) | 0.82(16) | 15.479(2) | 15.322(2) | -1.01(0) |

The proton LET falls by 0.8% at R80 and 1.0% at R80 + 3 mm, and the excess over the independent tally (section 7, item 1) falls
from 1.1-1.9% to 0.5-0.8%. It is not gone. The likely remainder, not measured: steps between 2 and about 20 MeV, which
lose up to a quarter of the energy and are scored with the mean of the stopping power at their two ends, and the straight
lines of the table just above 2 MeV. With nuclear on, the entrance value of `LET_Protons_Only` falls by 0.3% (slow secondary protons).

### Layered phantom, nuclear on, every particle scored

Bone 40-50 mm, lung 60-120 mm, air 140-150 mm; whole cross-section; R80 206.20 mm.

| depth | material | A before | D after | change, % | `LET_In_Water`: A | D | change, % |
|---|---|---|---|---|---|---|---|
| 20.5 mm | water | 1.956(8) | 2.018(8) | +3.19(2) | 1.956(8) | 2.019(8) | +3.20(1) |
| 45.5 mm | bone 1.85 | 3.137(6) | 3.225(6) | +2.79(1) | 2.015(4) | 2.072(4) | +2.80(1) |
| 90.5 mm | lung 0.26 | 0.508(3) | 0.521(3) | +2.67(4) | 1.950(12) | 2.001(12) | +2.63(3) |
| 145.5 mm | air 0.0012 | 0.002(0) | 0.002(0) | +3.9(5) | 1.88(5) | 1.95(4) | +4.0(5) |
| 180.5 mm | water | 1.996(3) | 2.029(3) | +1.67(1) | 1.996(3) | 2.029(3) | +1.66(2) |
| R80 - 3 | water | 5.334(1) | 5.322(1) | -0.23(0) | 5.334(1) | 5.322(1) | -0.22(0) |
| R80 | water | 10.564(1) | 10.482(1) | -0.77(0) | 10.564(1) | 10.482(1) | -0.77(0) |
| R80 + 3 | water | 15.451(1) | 15.296(1) | -1.01(0) | 15.451(1) | 15.296(1) | -1.01(0) |

The change is the same size in bone, lung and air as in the water beside them, with and without `LET_In_Water`, and behind
the layers it repeats the water case. That is a consistency check: nothing outside says what the value in bone should be.

### Tests

`make test_let_slow_ions` (new, in both CI files): one step each of a 0.9 MeV deuteron, a 1.6 and a 5 MeV alpha and a 0.9 MeV
proton in water, a 1.6 MeV alpha in bone with and without `LET_In_Water`, and with `LET_Protons_Only`; and the join for a
proton and an alpha. Expected values come from NIST rows typed into the test, not from the engine's tables; tolerance 0.5%.
Each check was seen to fail with its code changed back or removed: ordinary steps on the old rule (6 checks fail: the
deuteron, both alphas, the proton, bone, `LET_In_Water`), no ASTAR (5, and the alpha of `test_let_track_end`), no part
above the join (3), no medium scaling (1, and the bone check of `test_let_track_end`), `LET_In_Water` ignored (1),
`LET_Protons_Only` ignored (1). `test_let_track_end` stated the old alpha rule (4 x 69.16 = 276.6 keV/um for 0.4 MeV); it now
expects ASTAR's 145.67, with the reason.

### Not checked, not done

- **No outside reference for deuterons and alphas.** The numbers above say what the tables give, not that the secondaries'
  spectra are right. The uncertainty NIST gives for ASTAR was not looked up.
- **Alphas in other media** use the proton medium / water ratio of the tables at 0.5 MeV per nucleon or above. A slow
  alpha's charge state depends on the medium; not examined.
- **One use of the new rule has no test:** the continuous loss of a slow step that ends in a nuclear interaction. In 5e6
  one-step trials of protons from 1 to 2.2 MeV there was no nuclear event (657 in 1e6 at 10.2 MeV, the control).
- A change that the tests do not notice: taking the medium / water ratio at the end of the step instead of the start.
- `E_Cut_Pro` below 0.5 MeV is still refused when LET is scored. The reason given (ordinary steps on the first row) no
  longer holds for the LET, but the transport would then use that row; not examined.
- Nuclear stopping (ASTAR: 0.3% of the total at 0.4 MeV, more below 0.1 MeV) is left out, as PSTAR's is for protons.
- Other energies, the random-hinge and Fippel compile options, `Independent_scoring_grid`, real CT: not run.

## 9. LET over 4D phases and fractions (defect 6, issue #148): confirmed by running, and fixed

30 December 2026, on `e0a2829f`. Scripts: `tests/test_let_phases.py`, `validation/let/phases_fractions.py`,
`phases_dynamic.py`, `phases_dose_identity.py`. Every run: 1 thread, seed 7, 24 x 100 x 24 voxels of 2 mm, 150 MeV pencil,
nuclear off unless said. One seed: the comparisons are between runs with identical transport, not statistical.

**Confirmed.** Two 4D phases with zero deformation fields: phase 1 water, phase 2 with 20 mm of bone in front, so its peak
is 14 mm shallower. Each phase is first written alone (4D without accumulation; the accumulated run transports each
phase with the same seed). On the axis, 50000 primaries a phase, LET in keV/um:

| depth | dose share ph 1 : ph 2 | LET ph 1 | LET ph 2 | right: sum(D x LET) / sum(D) | mean of the two maps | engine before | engine after |
|---|---|---|---|---|---|---|---|
| 141 mm | 0.34 : 0.66 | 1.375 | 7.995 | 5.772 | 4.685 | 4.685 | 5.773 |
| 145 mm | 0.68 : 0.32 | 1.548 | 12.725 | 5.112 | 7.137 | 7.137 | 5.111 |
| 149 mm | 0.99 : 0.01 | 1.844 | 13.025 | 1.977 | 7.435 | 7.435 | 1.977 |
| 157 mm (peak of ph 1) | 1 : 0 | 6.845 | 0 | 6.845 | 3.422 | 3.422 | 6.845 |

Before the fix the engine equals the mean of the two maps in every voxel (largest difference 0.000%) and is up to 3.5
times the right value; where one phase leaves nothing, as at the peak of phase 1, it is half. The same with two fractions
(`phases_fractions.py`: water with bone in front of one half, random setup shifts of 2 to 7 mm; before, up to 121% off)
and with dynamic delivery, where one phase carries 3/4 of the plan (`phases_dynamic.py`: before, up to 111% off).

**Every place where LET is combined** (line numbers of this commit)

| Where | What | Verdict |
|---|---|---|
| `compute_simulation.c:538-544` | threads: numerators added, denominators added | correct |
| `compute_scoring.c:452-458` (`Process_batch`) | batches: the same | correct |
| `compute_scoring.c:414`, `compute_LET_accumulation.c:28` | the one division, numerator / denominator | correct |
| `compute_simulation.c:193-209` before | 4D phases and fractions: finished maps added with weight 1 / (phases x fractions) | **wrong**, fixed |
| the same lines, 4D branch | the finished map of a phase interpolated to the reference phase (`Image_deformation`), also for the single phase of a 4D robustness scenario without accumulation | **wrong**, fixed |
| `compute_simulation_beamlet.c:222-238` before | the same two, for beamlets computed in parallel | **wrong**, fixed |
| `compute_scenario_simulation.c:372-442` | beams (`Export_Beam_dose`): one LET file a beam, never added | nothing combined |
| `compute_simulation_beamlet.c`, `data_sparse.c:514` | beamlets: one LET map a beamlet; `Merge_Sparse_Files` concatenates | nothing combined |
| `compute_scenario_simulation.c` | scenarios: one LET file a scenario | nothing combined |
| independent scoring grid | scored on that grid directly, no interpolation | nothing combined |

Whoever adds LET maps of beams, beamlets or scenarios outside the engine has the same rule to follow: weight by dose.

**The fix** (`src/compute_LET_accumulation.c`, new; called from the two files above). While phases or fractions are being
accumulated, `PostProcess_Scoring` leaves the numerator and the denominator undivided. Each run is added to two sums,
with the weight its dose gets (`normalization_factor` / simulated particles: equal for plain 4D and fractions, different
for dynamic delivery), and the sums are divided once after the last run. The weight is taken relative to the first run,
so that one phase or fraction alone has weight exactly 1.

**What is deformed in 4D: energy per mass, not energy.** A voxel of the reference phase is a piece of tissue. In another
phase that tissue is compressed or stretched, but its mass is the same; the energy it received is its mass times the
energy per mass where it was, and the mass drops out of the ratio. So numerator and denominator are each divided by the
density of the phase's voxel, then deformed with the dose's own interpolation, then summed. Deforming energy would count
a phase twice where the tissue is twice as dense. It is also what makes the LET weights equal to the weights of the
accumulated dose, which is deformed as energy per mass. Measured: in the bone slab of the case above (bone in one phase,
water in the other) the two choices differ by up to 10% in the LET, and the engine agrees with the dose-weighted one.
With the default LET (stopping power of the medium times the voxel's density, defect 2) the same tissue has a different
LET in each phase; the sum is still the dose-averaged mean of those. `LET_In_Water` removes that.

**After the fix**, largest difference from the right value over the voxels where each run left nothing or at least 1%
of the largest value: 4D 0.57% (8436 voxels); 4D with phase 2 displaced by 2.5 voxels, where the right value
interpolates dose and dose x LET before dividing, 0.37% (8086; interpolating the LET map instead is 13.6% away);
fractions 0.15% (3959); dynamic delivery 0.58% (5548; ignoring the plan weight is 40% away). These residues are not the
accumulation: the LET scorer puts a step's whole energy in one voxel, the dose puts the continuous loss in one voxel and
a hard collision's in another, so the written dose is not exactly the LET's weight (0.17% with 200000 primaries).
Voxels in which a run left only a trace (under 1%) are not compared for that reason; there it reaches 3%.

**Dose unchanged; single runs unchanged.** `phases_dose_identity.py`, engine before against after, nuclear on, 20000
primaries: Dose and Energy are byte-identical in all 12 modes (plain with LET off and on; 4D phase by phase; 4D
accumulated; the same with beamlets in parallel and one by one; random scenarios with 1 and 2 fractions; 2 fractions
with beamlets in parallel and one by one; 2 fractions in 4D with one phase a scenario and with accumulation). The LET is byte-identical wherever one run is written as it is: plain,
4D phase by phase, the nominal plan, and a random scenario of 1 fraction. Control: another seed gives a different dose.
One phase accumulated through a deformation field (a 4D robustness scenario without accumulation) is not byte-identical
and is not meant to be: before, its finished map was interpolated.

**Tests** (in both CI files). `make test_let_accumulation` (address and undefined-behaviour sanitizers): hand-worked
cases for fractions, weights, a displaced and compressed phase, a voxel of density 0, and byte-identity of a single run.
Eight mutants of the new file were built; each fails the test for its own reason (mean of the maps, energy not per mass,
weight ignored, wrong CT voxel on either grid, no density guard, never accumulated, deformed result not used).
`tests/test_let_phases.py run` and `validation/let/phases_dynamic.py` run the engine: both fail on the engine before the
fix; the first fails on an engine that deforms energy instead of energy per mass, the second on one that ignores the
plan weight.

**Memory.** The two sums are allocated with `calloc` only inside `if(Score_LET == 1)`, at the first phase of the first
fraction; the denominator sum is freed after the division and the numerator sum becomes the LET that `Free_Scoring`
frees. The engine built with the address and undefined-behaviour sanitizers ran 4D accumulated, both beamlet paths,
fractions, fractions with one beamlet, and both 4D robustness modes with no report from the new code (the only reports are the known float-to-int
casts at `compute_geometry.c:49-51`); a build that allocates one sum at half size is caught. macOS `leaks`: 2 leaks of
1104 bytes before and after (4D, beamlets), 1 of 1024 before and after (fractions); a build without the `free` shows 3.

**Not checked.** A real 4D CT with real deformation fields (only uniform displacements; compression only in the unit
test); velocity fields; an independent scoring grid that differs from the CT grid (the density is then read at the
centre of the scoring voxel); `DepositedEnergy`; more than 1 thread; Linux and Windows builds (CI will run the first);
`Dose_to_Water_conversion`, where the dose is weighted by energy per mass of water and the LET by that of the medium.

**Found on the way, not touched: beamlets with fractions (random scenarios) are broken for the dose too.** The
accumulation buffers are per call (`compute_simulation_beamlet.c:34-41`, uninitialised locals) or shared by all beamlets
(`compute_simulation.c:104-111`, statics), but a fraction is one call over all beamlets. With one spot it works because
the same stack slot or static is found again; the LET follows the same pattern and works the same way (byte-identical
dose, above). With two spots and two fractions, LET off, the sanitizer build stops with a heap use-after-free in the
energy accumulation in both paths (`compute_simulation.c:131`, `compute_simulation_beamlet.c:161`): a beamlet's second
fraction is added to another beamlet's buffer. This predates the LET work and needs its own issue.
Since then (issue #150) the engine refuses these combinations, and `phases_dose_identity.py` no longer runs beamlets in
parallel with 2 fractions, so it now has 11 modes.

**Also seen, not touched.** `compute_simulation_beamlet.c:448`: sparse LET files of beamlets are merged only if sparse
dose or energy output is also on. `Scoring_to_CT_index` (`compute_scoring.c:157`) lets `CT_ID == Nbr_voxels` through;
the new code clamps its own use.

## Reproduce

On the Studio, in `~/ai/shared/gpu-mc-step1/let/` (reduced results in `c/`, `topas/`, `own/`; TOPAS grids kept, 1.8 GB):
`extract_pstar.py`, then `batch_all.sh`, `batch_more.sh`; for section 7 build the engine in `fix/` (and `fix_no4/`), then
`dose_identity.sh`, `batch_fix.sh`, `batch_nuc_fine.sh`; `analyse.py . > results.md`. Nothing outside that folder was changed
(`SHA256SUMS` of the parent folder still verifies).

Section 8, in `~/ai/shared/gpu-mc-step1/let_slow_ions/`: build A (`e0a2829f`) and D in `build/`, B and C from D by the one-line
changes named in `run_slow_ions.sh`; then `dose_identity_slow_ions.sh`, `batch_slow_ions.sh`,
`analyse_slow_ions.py . ../let/own > results_slow_ions.md`.

Section 9 runs anywhere, from the repository root, in seconds: build the engine before (`e0a2829f`) and after, then
`python3 tests/test_let_phases.py run AFTER`, `python3 validation/let/phases_fractions.py NEWDIR BEFORE AFTER`,
`python3 validation/let/phases_dynamic.py NEWDIR AFTER BEFORE`, `python3 validation/let/phases_dose_identity.py NEWDIR BEFORE AFTER`.
