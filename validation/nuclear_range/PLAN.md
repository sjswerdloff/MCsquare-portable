# Plan: nuclear interactions at the ends of the energy range, and for deuterons and alphas

Issues #154 and #146. Written and committed before any fixed engine was built or any dose was compared. The base is
main `1cc1e7cf0d1e1ac63c41598e5c31f527fc8b987f`.

## What the source and the data say

Read from the source and from `Materials/*/ICRU_Nuclear_*.dat`; no run was needed.

1. **Top of the range (#154, item 1).** The table of total cross sections has 250 rows, 0 to 249 MeV
   (`data_nuclear.c:535`). Reading it between 249 and 250 MeV needs a row at 250, which does not exist, so
   `total_Nuclear_cross_section` (`compute_nuclear_interaction.c:73`) sends every energy from 249 MeV up to rows 0 and
   1, and `Compute_Nuclear_interaction` refuses from 249 MeV up (`:113`, `:184`). **The ICRU 63 data go to 250 MeV**
   for every element shipped (inelastic for all 13; elastic for 12, copper's elastic table stops at 150 MeV). So the
   last 1 MeV of the data is not used. Above 250 MeV there are no data.
   - Correction to the issue: rows 0 and 1 are zero only for hydrogen and for mixtures. For a pure element (13
     materials, such as carbon or aluminium) they hold a straight-line extrapolation of the data below its first
     energy, which is not zero. There the engine computes a cross section from 249 MeV up that is not physical, selects
     a nuclear interaction with it and then does nothing. Read, not run.
2. **Bottom of the range (#154, item 2).** A mixture's row at 7 MeV gets nothing from its elements other than hydrogen
   (`data_nuclear.c:615` tests `> 7`), while interactions are allowed from 7 MeV (`compute_nuclear_interaction.c:184`).
   **The ICRU 63 data start at 7 MeV for oxygen and at 1 to 5 MeV for the other 12 elements**, so the row at 7 MeV is
   data for every element, not an extrapolation.
3. **Deuterons and alphas (#146).** As the issue says: `total_Nuclear_cross_section` reads only the kinetic energy,
   and `hadron_step` calls `Compute_Nuclear_interaction` for any particle type.

## What each fix will do

Each is one commit.

- **Fix 1, top.** Add the row at 250 MeV and use the data up to and including 250 MeV. Above 250 MeV the cross section
  is zero for every material, as it is now for mixtures, because there are no data; the engine says so once when a
  plan asks for an energy above 250 MeV. Holding the 250 MeV values above 250 MeV would be an extrapolation and is not
  done.
- **Fix 2, bottom.** Fill the row at 7 MeV from the data (`>= 7`).
- **Fix 3, ions.** No nuclear interactions for anything but a proton. This is an approximation: real deuterons and
  alphas do interact. Their own cross sections are out of scope (no data here).

## Measurement

- **Engines:** base, and base plus each fix alone (not stacked), each built twice from the same source: plain, and with
  the counters of the nuclear census (`-DNUCLEAR_CENSUS`, branch `connor/nuclear-secondaries-census`, rebased onto this
  base). clang, libomp, `-O3 -mcpu=native`, this laptop.
- **Cases:** water, 1 mm voxels, 160 mm x depth x 160 mm, one pencil of sigma 3 mm, no energy spread, made by
  `validation/mcsquare_pencil_case.py`. 150 MeV (depth 200 mm) and 250 MeV (depth 420 mm). The engine has no upper
  limit on beam energy: the base ran 2000 primaries at 251, 300, 399, 400, 401 and 450 MeV to the end with no message
  (the only runs made before this plan, with two base runs to time the cases; no dose was compared). The
  stopping-power tables end at 400 MeV. So 250 MeV, the top of the nuclear data, is used as the highest energy.
- **Statistics:** 10 seeds (101 to 110) of 1e6 primaries per engine and energy, 4 threads, nuclear on. The same seed
  list for every engine. A difference is the mean over seeds of (fixed minus base) for the same seed, and its standard
  error is the standard deviation of those 10 differences over root 10.
- **Quantities,** from the engine's `Dose.raw`, per primary:
  - integral depth dose (dose summed over each 1 mm depth slice): its total, the first 10 mm, 10 mm centred on half
    the base R80, and the height of the peak (largest slice);
  - a ring outside the primary beam: dose between 20 and 50 mm from the axis, from the entry face to the base R80;
  - R80: first fall to 80% of the peak beyond it, by linear interpolation between slice centres (the rule of
    `validation/idd_r80.py`).
- **From the counters:** the energy balance per primary (beam, scored, carried out of the grid, removed unscored at
  inelastic interactions, residual), and interactions per primary by projectile and kind, because two colleagues use
  the base's values as a reference.
- **Reading a difference.** Seen: larger than 2 standard errors. Not seen: reported as "smaller than |difference| +
  2 standard errors", never as zero. There will be about 40 comparisons, so one or two between 2 and 3 standard
  errors are expected by chance and will be marked as marginal.

## Controls

- Counters do not change the dose: same seed, 1 thread, plain build against census build, `Dose.raw` byte-identical.
- The counters' scored energy against the residual of the balance (should be at rounding level).
- **Nuclear off:** for each fix, `Dose.raw` byte-identical to the base (1 thread, seed 7, both energies). A run with
  seed 8 must differ, to show the comparison can fail.
- **Prediction for fix 1 at 150 MeV, nuclear on:** byte-identical to the base, because no particle reaches 249 MeV.
  If so, its effect at 150 MeV is nil by construction and the 10 seeds are not run for it.

## What would make a fix not worth making

Fixed now. "Matters for dose" means, at either energy: more than 0.1% of the dose in any of the four depth-dose
quantities, more than 1% of the ring dose, or more than 0.02 mm in R80.

- **Fix 1:** it uses data the engine already ships, and should change nothing below 249 MeV. Not worth making as
  written if the 150 MeV run is not byte-identical to the base (then it does something I did not intend), or if the
  energy balance residual grows.
- **Fix 2:** it changes random-number use at every energy, which moves the colleagues' reference. If no dose quantity
  is seen to change and every bound is under "matters for dose", it is not worth making on its own: make it only
  together with a change that moves the reference anyway.
- **Fix 3:** it replaces one approximation with another, and which is nearer the truth cannot be settled without
  deuteron and alpha data. If the two differ by more than "matters for dose", the choice matters and the fix should
  not be made as an unmeasured approximation; the question then needs the data. If they differ by less, the simpler
  model is worth having (nothing to port for ions, less energy removed unscored).

## Tests

One per fix, each watched to fail on its named assertion with the fix removed, in the make targets CI runs:

- fix 1: the cross section in water at 249.5 and 250 MeV equals the ICRU values, is zero above 250 MeV, and a pure
  element gives zero above 250 MeV;
- fix 2: the cross section in water at 7 and 7.5 MeV equals the ICRU values; every shipped element's data start at or
  below 7 MeV;
- fix 3: a deuteron and an alpha get zero where a proton of the same energy does not.
