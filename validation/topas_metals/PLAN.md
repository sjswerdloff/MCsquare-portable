# Plan: nuclear data for copper above 150 MeV and for titanium, checked against TOPAS/Geant4

Issues #165 (copper) and #170 (titanium). Base: main `4940385`. Written and committed before any TOPAS or Geant4
result, any new engine dose, or any published value was looked at. This study measures and reports. It does not
change the engine's data or source.

MCsquare is the work of Kevin Souris and colleagues at UCLouvain. Reference code: OpenTOPAS 4.3.0 on Geant4 11.3.2,
on the Mac Studio, in a new folder `~/ai/shared/gpu-mc-step1/topas_metals/`, everything at nice 19, 20 threads at most.

## What is known before any run (read in the data files)

- Copper's elastic table ends at 150 MeV (1.738 barn). The engine follows a straight line to zero at 209.5 MeV
  ("line") and holds the 150 MeV angles. The other candidate holds 1.738 barn ("hold").
- The engine draws every elastic angle from 5 degrees up (centre of mass): the table's first angle is 5 degrees.
  So the listed cross section is, in the engine, the cross section for scattering by 5 degrees or more.
- Copper's listed elastic values are far above its neighbours': 1.738 barn at 150 MeV against iron's 0.365, and
  14159 barn at 2 MeV, which can only be Coulomb scattering. So copper's file may count Coulomb scattering that the
  other files leave out. This is a suspicion from the numbers, to be tested in part 2.
- `Materials/titanium` holds calcium's two tables unchanged (both byte-identical), divided by titanium's atomic weight.

## Study A: copper

### A1. Dose behind 20 mm of brass at 200 MeV

- **Engine arms**, built on the Studio from main's `src` (clang, `make MCsquare_arm64 EXTRA_CFLAGS=-mcpu=native`):
  "line" (main as it is) and "hold" (a copy with `../copper_elastic/hold_150MeV_value.patch`, in the Studio folder
  only). Cases from `../copper_elastic/make_cases.py`: slab and water. 10 seeds (201 to 210) of 1e6 primaries, 4 threads.
- **TOPAS**: the same pencil (200 MeV, sigma 3 mm, no energy or angular spread, source 1 mm before the entry face in
  vacuum), a block 160 x 160 mm across: 20 mm of brass then 200 mm of water (slab), or 220 mm of water (water).
  Brass as `Materials/Brass`: 86.37729% copper, 13.62271% lead by mass, 8.4 g/cm3. Energy deposit scored in the
  water on the engine's grid (1 mm voxels). Two scorers: without neutrons, gammas and their descendants (the engine
  transports neither; this is the one compared) and everything (shown beside it).
- **TOPAS arms**, all with `g4em-standard_opt0`, cut 0.05 mm, as in `../topas/stage1_base.txt`:
  - `bic`: QGSP_BIC_HP modules, the main arm;
  - `bert`: QGSP_BERT_HP in place of QGSP_BIC_HP, the yardstick for the spread between nuclear models;
  - `noel`: `bic` without `g4h-elastic_HP`. Not part of the decision. It shows how much of TOPAS's ring is nuclear
    elastic scattering;
  - `opt4`: `bic` with `g4em-standard_opt4`, if time allows. Not part of the decision. It shows how much the ring
    depends on the Coulomb scattering model.
- **Statistics.** Start with 8 seeds of 500000 histories for `bic` and `bert`, 4 for the others. Standard error =
  standard deviation over seeds / root of their number. If the ring's standard error in `bic` or `bert` is above 1%,
  add seeds until it is not (decided on the standard error alone).
- **Quantities**, per primary, in MeV, water only, depth from the entry face of the block:
  - T: energy in all the water behind the slab (depth 20 to 220 mm);
  - F: the first 10 mm of water;
  - P: the highest 1 mm depth bin of the whole cross-section;
  - **R: the ring 20 to 50 mm from the axis, depth 20 to 178 mm** (the window of `../copper_elastic`, fixed here);
  - R80 of the whole cross-section, by `../idd_r80.py`.
  The engine's `Energy.raw` gives energy per primary; its unit is checked in the water case.
- **Controls, each could fail:**
  1. Water case, engine against `bic`: T within 1%, R80 within 0.5 mm. If not, the two codes are not set up alike
     and no slab comparison is made until that is understood.
  2. Water case, ring R, engine against `bic`: this is the code-to-code difference that has nothing to do with brass.
     It is carried into the decision rule.
  3. Slab, R80 engine against `bic`: a difference of more than 1 mm means the stopping power of brass differs
     between the codes; it is reported and the ring is also given for a window ending at each arm's own R80.
  4. The reduction checks the size and header of every file, that the dose is finite and non-negative, and that the
     peak lies where the range says, so a reversed depth axis fails.
  5. "hold" minus "line" on the Studio must reproduce the laptop's values in `../copper_elastic/results.md` (ring
     +21.45 ± 0.07% of main's ring, peak -2.08 ± 0.03%) within 3 standard errors; they were measured with the same
     seeds, so main is not needed.
- **Decision rule for A.** D = R(hold) - R(line). Prefer the candidate whose R is nearer to `bic`'s **if** |D| is
  larger than 3 standard errors of the comparison (engine and TOPAS combined), larger than |R(bic) - R(bert)|, and
  larger than the water-case difference of control 2. Otherwise: cannot be decided here.
  If TOPAS lies outside the two candidates by more than |D|, the answer is "neither", with the nearer one named:
  the choice between them is then the smaller problem.
  The same table is given for P, T and F; they do not enter the rule.
- **What each outcome would mean.** Near "line": little scattering by 5 degrees or more on copper at 150 to 200 MeV.
  Near "hold": the 150 MeV value is about right up to 200 MeV. Below "line": the engine scatters too much in brass
  already below 150 MeV, where both candidates use the table as it is.

### A2. Geant4's cross sections for copper

- **Direct print-out.** A small Geant4 program (`xs.cc`, linked to the Studio's Geant4 11.3.2) builds the same
  modules as the TOPAS arms and asks `G4HadronicProcessStore` for the elastic and inelastic cross section per atom:
  protons on natural O, Al, Ca, Ti, Fe, Cu, Pb at 100, 130, 150, 170, 200, 225, 250 MeV, for `bic` and `bert`.
- **Thin target, an independent route through the tracking.** The same program shoots protons at a foil of
  0.2 g/cm2 of one element and counts, for each proton, the first nuclear interaction by process name (elastic or
  inelastic). Cross section = count / (protons x atoms per cm2), with the standard error of the count. 1e7 protons
  for each of O, Ca, Ti, Fe, Cu at the seven energies. The energy lost in the foil (about 1%) is stated.
- **Angles, because definitions differ.** The same runs count protons leaving the foil more than 5 degrees from the
  axis, with and without a nuclear elastic event. That gives Geant4's cross section for scattering beyond 5 degrees:
  nuclear elastic, and Coulomb (which Geant4 keeps in its electromagnetic processes). On the engine's side the
  listed `Cross_section` is compared with the integral of its own angular table from 5 degrees, for each element.
  Each side's definition is written beside its numbers.
- **Validation, done first, each could fail:**
  1. Direct against thin target, same list: equal within 3 standard errors at every point, elastic and inelastic.
  2. Geant4 against ICRU where the engine's data are complete: inelastic for oxygen at all seven energies and for
     copper at 100, 130 and 150 MeV, within 10%. Worse than that at more than one point means the method or the
     units are wrong, or the two data sets differ more than this study can use; either way it is reported before
     anything else is read.
  3. A foil of half the thickness for copper at 200 MeV gives the same cross sections (thin enough).
- **Read with it:** which copper elastic value (line, hold) is nearer to Geant4's cross section beyond 5 degrees at
  170, 200, 225 and 250 MeV. This is support for A1, not a second decision rule.

## Study B: titanium

- Geant4 inelastic and elastic cross sections for Ti, and for Ca and Fe as controls against the engine's ICRU files
  (from A2's runs).
- **Four choices** for what a titanium atom gets, in barn, at each of the seven energies (ICRU values interpolated
  in a straight line between table rows, as the engine does; atomic weights from the `Material_Properties.dat` files):
  1. calcium as it is: sigma(Ca) (pure titanium today);
  2. iron as it is: sigma(Fe) x A(Ti) / A(Fe) (the alloy today, per unit mass);
  3. calcium scaled: sigma(Ca) x (A(Ti)/A(Ca))^(2/3);
  4. iron scaled: sigma(Fe) x (A(Ti)/A(Fe))^(2/3).
- **Decision rule for B.** Prefer the choice with the smallest largest |choice / Geant4 - 1| for inelastic over the
  seven energies. Elastic is reported beside it and does not enter the rule.
- **Control that limits the rule:** Geant4 against ICRU for calcium and iron themselves. If the winner's margin over
  the next choice is smaller than that disagreement, the preference is reported as not robust.
- **Iron's rise** (ICRU 0.672 barn at 150 MeV, 0.865 at 250): does Geant4's iron inelastic rise by the same factor?
  "Yes" if Geant4's 250/150 ratio is within 5% of ICRU's 1.288, "no" if within 5% of 1.
- **Published measurements** of the total reaction cross section of protons on Ti, Cu, Fe between 100 and 250 MeV:
  a search by an agent that can only read the web. Every value quoted is one I have opened in the source myself;
  otherwise it is listed as not confirmed. They are shown beside Geant4 and do not change the rule.

## What this plan does not cover

One energy and one geometry for A1. No measurement of dose. The edge case, the aperture device and Ti-6Al-4V in the
engine are not run. Angular distributions are compared only through "beyond 5 degrees".

## Deliverables

`validation/topas_metals/`: this plan, the scripts, `results.md` (written by `analyse.py`), `REPORT.md`.
