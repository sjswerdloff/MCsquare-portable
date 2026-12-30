# Nuclear interactions at the ends of the energy range, and for deuterons and alphas

Issues #154 and #146. The plan, [`PLAN.md`](PLAN.md), was committed before any fixed engine was built. Every number is
in [`results.md`](results.md), written by `analyse.py`.

**This branch ships fix 1 only.** Fixes 2 and 3 were written, measured and then reverted (`59decf4`, `2b8bbe4`); their
code and tests are in the history at the commits named below and can be brought back from there.

**Every measurement here was made on main `1cc1e7cf0d1e1ac63c41598e5c31f527fc8b987f`.** The branch has since merged main
`9dfe368` (which includes #161). After the merge only the tests and the byte comparisons under "After the merge" were
run again, not the dose measurements.

## The answer

| Fix | Commit | Recommendation | Why |
|---|---|---|---|
| 1. Use the data between 249 and 250 MeV | `1271cba` | **Yes. Shipped.** | At 250 MeV the base gives 5.6 to 6.9% too little dose in the first 3 mm of water and 0.3% too much at the peak. Below 249 MeV the fix changes nothing, byte for byte. |
| 2. Follow the data between 7 and 8 MeV | `a126902` | **Correct, but not on its own. Reverted.** | No effect on dose was seen (limits below). It changes the use of random numbers at every energy, so it moves the reference the GPU work is checked against. By the rule fixed in the plan it should go in together with a change that moves the reference anyway. |
| 3. No nuclear interactions for deuterons and alphas | `c804a6c` | **No, not as it stands. Reverted.** | At 250 MeV it raises the depth dose at mid-range by 0.23%, more than the 0.1% fixed in the plan as the size at which the choice between two approximations matters. Which of the two is nearer the truth needs deuteron data, which we do not have. At 150 MeV no effect was seen beyond 0.06%. |

Fixes 2 and 3 were built on fix 1, so bringing either back means reverting its revert (fix 2 first) or
cherry-picking its commit onto this branch; neither was tried after the merge of main.

## What was wrong, from the source and the data

Confirmed by reading; the three were then confirmed by the tests failing without each fix.

1. **Top (#154, item 1): confirmed, with one correction.** The table had rows 0 to 249 MeV, so the data's last point
   at 250 MeV could not be read; every energy from 249 MeV up was sent to rows 0 and 1, and the interaction itself was
   refused from 249 MeV up. The ICRU 63 tables in `Materials/` go to 250 MeV for all 13 elements (copper's elastic
   table stops at 150 MeV). **The issue says rows 0 and 1 are zero. That holds for hydrogen and for mixtures only.**
   For a pure element they hold an extrapolation of the element's low-energy data, so from 249 MeV up a pure element
   got a cross section that is not physical, followed by no interaction. Read, and seen in the test; no run was made
   in a pure element.
2. **Bottom (#154, item 2): confirmed.** In a mixture the row at 7 MeV was empty for every element but hydrogen. The
   data start at 7 MeV for oxygen and at 1 to 5 MeV for the other 12 elements, so that row is data, not an
   extrapolation. In water at 7.25 MeV the base has 0.155 per cm where the data give 0.754 (at 7.2 MeV, 0.124 against
   0.763, the issue's figures).
3. **Deuterons and alphas (#146): confirmed as written.**

The engine accepts any beam energy. The base ran at 251, 300, 399, 400, 401 and 450 MeV to the end with no message.

## What each fix does

Fix 1 is in this branch. Fixes 2 and 3 are described as they were measured.

- **Fix 1.** The table gains the row at 250 MeV. Above 250 MeV the cross section is zero for every material: there
  are no data and nothing is extrapolated. Holding the 250 MeV values above 250 MeV would be an extrapolation and was
  not done. A plan that asks for more than 250 MeV now gets a warning (seen at 251 MeV, absent at 250 MeV and with
  nuclear interactions off).
- **Fix 2.** The row at 7 MeV is filled from the data. **Not in the plan:** the cross section is also set to zero at
  and below 7 MeV for every material, where no interaction is sampled. Without that, filling the row would have given
  a mixture a line from zero at 6 MeV to the full value at 7 MeV. For a pure element it removes an extrapolation that
  was already there.
- **Fix 3.** Only a proton has a nuclear cross section. This is an approximation, not a correction.

## Effect on dose

Water, 1 mm voxels, 160 mm x depth x 160 mm, one pencil of sigma 3 mm, no energy spread. Each fix alone against the
base. 30 seeds (101 to 130) of 1e6 primaries per engine and energy, 4 threads; a difference is the mean of (fixed
minus base) for the same seed, ± its standard error. Percent of the base's value; R80 in mm. "Not seen" means within
2 standard errors, and the figure after it is |difference| + 2 standard errors.

**150 MeV** (base R80 158.205 mm)

| Quantity | Fix 1 | Fix 2 | Fix 3 |
|---|---|---|---|
| Depth dose, whole | none: output byte-identical | +0.002 ± 0.005, not seen, < 0.013 | +0.014 ± 0.004 |
| Depth dose, first 10 mm | none | +0.002 ± 0.016, not seen, < 0.035 | -0.010 ± 0.016, not seen, < 0.041 |
| Depth dose, 10 mm at half range | none | +0.001 ± 0.016, not seen, < 0.033 | +0.029 ± 0.015, not seen, < 0.058 |
| Depth dose, peak height | none | -0.018 ± 0.021, not seen, < 0.060 | -0.006 ± 0.023, not seen, < 0.052 |
| Ring 20 to 50 mm, entry to R80 | none | -0.02 ± 0.14, not seen, < 0.30 | +0.14 ± 0.15, not seen, < 0.43 |
| R80, mm | none | +0.0003 ± 0.0012, not seen, < 0.003 | +0.0004 ± 0.0010, not seen, < 0.003 |

**250 MeV** (base R80 380.433 mm)

| Quantity | Fix 1 | Fix 2 | Fix 3 |
|---|---|---|---|
| Depth dose, whole | -0.104 ± 0.007 | +0.006 ± 0.008, not seen, < 0.021 | +0.058 ± 0.008 |
| Depth dose, first 10 mm | **+2.53 ± 0.02** | -0.011 ± 0.023, not seen, < 0.057 | -0.018 ± 0.018, not seen, < 0.054 |
| Depth dose, 10 mm at half range | -0.211 ± 0.028 | +0.029 ± 0.035, not seen, < 0.099 | **+0.225 ± 0.025** |
| Depth dose, peak height | **-0.322 ± 0.026** | +0.027 ± 0.023, not seen, < 0.074 | +0.030 ± 0.021, not seen, < 0.072 |
| Ring 20 to 50 mm, entry to R80 | +0.70 ± 0.05 | -0.07 ± 0.06, not seen, < 0.19 | +0.33 ± 0.06 |
| R80, mm | -0.004 ± 0.004, not seen, < 0.011 | +0.0002 ± 0.0032, not seen, < 0.007 | -0.004 ± 0.005, not seen, < 0.013 |

- **Fix 1 at 250 MeV.** A 250 MeV proton is above 249 MeV for its first 2.6 mm of water, and the base has no nuclear
  interactions there. Slice by slice the fix adds 5.6%, 6.9% and 5.7% in the first three millimetres, 2.1% in the
  fourth, and under 1% from 6 mm (each ± 0.05 or less). The base's depth dose has a step between the third and fourth
  millimetre that the fixed engine, and the base at 150 MeV, do not have. Beyond 130 mm the fixed engine gives 0.12 to
  0.33% less, because more primaries have been removed.
- **Fix 3 at 250 MeV.** More dose between 140 and 310 mm, at most +0.25 ± 0.03% (190 to 200 mm). Deuterons that the
  base removes as if they were protons now stop and deposit their energy.
- With all three fixes together the 250 MeV results are consistent with fix 1's plus fix 3's (`results.md`).
- 30 planned comparisons of a single fix were made. None of the readings above rests on a difference between 2 and
  3 standard errors.

## Energy balance, MeV per primary

Beam = scored + carried out of the grid + removed unscored at inelastic interactions. The last is taken by
difference at each interaction (the engine follows no neutron or gamma), so the balance tests that no energy is lost
or scored anywhere else. It closed to 4e-7 MeV per primary or better in all 270 runs.

| | Beam | Scored | Carried out | Removed | of which by deuterons |
|---|---|---|---|---|---|
| 150 MeV, base | 149.9994 | 144.0796 ± 0.0047 | 0.0109 ± 0.0001 | 5.9090 ± 0.0047 | 0.0121 ± 0.0001 |
| 150 MeV, fix 2 | 149.9994 | 144.0827 ± 0.0052 | 0.0108 ± 0.0002 | 5.9059 ± 0.0052 | 0.0121 ± 0.0001 |
| 150 MeV, fix 3 | 149.9994 | 144.0995 ± 0.0041 | 0.0109 ± 0.0001 | 5.8891 ± 0.0041 | 0 |
| 250 MeV, base | 249.9996 | 228.4874 ± 0.0127 | 1.8814 ± 0.0029 | 19.6308 ± 0.0131 | 0.0986 ± 0.0004 |
| 250 MeV, fix 1 | 249.9996 | 228.2506 ± 0.0147 | 1.9518 ± 0.0043 | 19.7971 ± 0.0151 | 0.0993 ± 0.0003 |
| 250 MeV, fix 2 | 249.9996 | 228.5020 ± 0.0125 | 1.8771 ± 0.0028 | 19.6204 ± 0.0131 | 0.0987 ± 0.0004 |
| 250 MeV, fix 3 | 249.9996 | 228.6198 ± 0.0126 | 1.8796 ± 0.0039 | 19.5002 ± 0.0135 | 0 |

Scored, fixed minus base, same seeds: fix 1 at 250 MeV -0.237 ± 0.017; fix 2 +0.003 ± 0.008 (150) and
+0.015 ± 0.017 (250), not seen; fix 3 +0.020 ± 0.006 (150) and +0.132 ± 0.018 (250). At 250 MeV 0.75% of the beam
energy leaves this grid, which is only 160 mm wide.

## What moves for the GPU reference (150 MeV, water)

- **Fix 1: nothing.** With nuclear interactions on, `Dose.raw` is byte-identical to the base (1 thread, seed 7, 1e5
  primaries). By construction the same holds for any run in which no particle reaches 249 MeV: the rows below 250 MeV
  and the way they are read did not change.
- **Fixes 2 and 3 change the use of random numbers,** so no run with nuclear interactions on reproduces the base seed
  for seed. Statistically, interactions per primary by the primary proton (the base here gives 0.0407, 0.2509 and
  0.1581; the census gave 0.0407, 0.2511 and 0.1580 on a larger grid and an earlier base):

| | Elastic on hydrogen (0.0407) | Elastic on oxygen (0.2511) | Inelastic (0.1580) |
|---|---|---|---|
| Fix 2 | +0.00007 ± 0.00005, not seen, < 0.0002 | **+0.0054 ± 0.0001 (+2.1%)** | -0.00001 ± 0.00008, not seen, < 0.0002 |
| Fix 3 | +0.00004 ± 0.00005, not seen, < 0.0002 | +0.00003 ± 0.00012, not seen, < 0.0003 | -0.00011 ± 0.00009, not seen, < 0.0003 |

- Fix 2 also raises elastic scattering on oxygen by secondary protons from 0.0153 to 0.0161 and by deuterons from
  0.0075 to 0.0078 per primary.
- Fix 3 removes every interaction by a deuteron or alpha: 0.0084 elastic and 0.0018 inelastic per primary, of all
  projectiles' 0.317 and 0.163.
- Dose at 150 MeV: the table above. Nothing planned was seen to move except the whole depth dose with fix 3, by
  +0.014%.

## Controls

- **Nuclear off is unchanged.** `Dose.raw`, 1 thread, seed 7, 1e5 primaries, sha256: at 150 MeV `c41c7e8b...` from
  the base, from each fix alone and from all three; at 250 MeV `14e0309a...` from all five. Seed 8 gives
  `bee66642...` and `9fc1a1ff...`, so the comparison can fail.
- **The counters do not change the dose.** Plain build against counter build, nuclear on: identical at 150 MeV
  (`cdfb2367...`) and 250 MeV (`d3e0f067...`) for the base, for all three fixes at 150 MeV and for fix 1 at 250 MeV.
- **Fix 1 can be seen by the same comparison:** at 250 MeV, nuclear on, it gives `87cb32e6...` against the base's
  `d3e0f067...`.
- Every run reported 1e6 primaries, its own seed and nuclear on (`analyse.py` exits non-zero otherwise).

## After the merge of main 9dfe368

- The branch's change to `src/` against main is the same lines as fix 1's change against `1cc1e7cf`.
- `make test_nuclear_range` and the 14 other C test targets pass (macOS, clang).
- **150 MeV, nuclear on, 1 thread, 1e5 primaries: `Dose.raw` byte-identical to main `9dfe368`** with seed 7
  (`cdfb2367...` from both) and with seed 8 (`bfc2a5a7...` from both). The two seeds differ, so the comparison can
  fail. Nuclear off, seed 7: `c41c7e8b...` from both.
- 250 MeV, nuclear on, seed 7: main gives `d3e0f067...` and the branch `87cb32e6...`, the same pair as before the
  merge, so the fix is still in.
- Each part of fix 1 was removed again from the merged source and the test failed as in the table below.

## Tests

In this branch the test covers fix 1 only; the rows for fixes 2 and 3 describe the tests that are in the history with
their commits.

`make test_nuclear_range` (`tests/test_nuclear_range.c`), with the undefined-behaviour and address sanitizers, added
to both CI workflows. The expected values are worked out in the test from the numbers in the ICRU files, not read
back from the engine. Each part of each fix was removed in a copy of the source and the test watched to fail:

| Removed | Fails on |
|---|---|
| Fix 1: the index kept inside the table | "top: water at 249.5 MeV is the ICRU value" (0 instead of 0.01418), and 3 more |
| Fix 1: zero above 250 MeV | "top: water at 250.5 MeV has no data", and 9 more |
| Fix 1: interaction allowed up to 250 MeV, mixture / pure element | "top: water at 249.5 MeV: 236 of 2000 selected interactions happened" / "top: carbon ...: 0 of 2000" |
| Fix 1: the extra table row | address sanitizer, heap overflow in `total_Nuclear_cross_section` (not a named assertion) |
| Fix 2: `>= 7` | "bottom: water at 7.25 MeV is the ICRU value" (0.155 instead of 0.754), and 2 more |
| Fix 2: zero at and below 7 MeV | "bottom: water at 7.00 MeV, no interaction", and 8 more |
| Fix 3: zero cross section for other particles | "ions: deuteron of 7.5 MeV in water", and 14 more |
| Fix 3: the refusal in the interaction itself | "ions: deuteron of 100 MeV, interaction called directly: changed in 500 of 500 calls" |

One check of fix 2's test cannot be made to fail by changing the code: that every shipped element's tables start at
or below 7 MeV. It guards the data, against a new element whose row at 7 MeV would be an extrapolation.

## Limits

- **Water only, one pencil, no energy spread, two energies.** No bone, lung, range shifter, aperture or broad field.
  With energy spread, part of a 250 MeV beam starts above 250 MeV and still has no nuclear interactions until it
  slows to 250 MeV.
- **Nothing here says which model is nearer the truth.** No comparison with measurement or another code was made.
  Fix 3's question in particular is open: from memory, not checked against data, real deuterons interact more often
  than protons, which would put the truth on the other side of the base from fix 3.
- **Statistics.** The plan said 10 seeds. After a dry run of the analysis on two seeds showed bounds near the limits,
  and before the 10-seed results were looked at, I decided on 30. The 10-seed and 30-seed readings agree for every
  quantity marked in bold above.
- The "matters for dose" sizes (0.1% of a depth-dose quantity, 1% of the ring, 0.02 mm) are mine, fixed in the plan.
- The engines measured are the base plus each fix alone: fix 1 as committed; fixes 2 and 3 as `fix2_alone.patch` and
  `fix3_alone.patch` on the base, since the commits are stacked. "All three" is commit `c804a6c`.
- The test was built and run with clang on macOS only. Homebrew gcc on this laptop does not build anything (SDK
  mismatch), so Linux CI will be its first run under gcc.
- Laptop, clang, `-O3 -mcpu=native`, single precision. No other platform or compiler.

## Found and not fixed

- **Copper's elastic table stops at 150 MeV** (now issue #165). Above that, a mixture's table extrapolates it, and the sampling reads
  one row past the end of copper's table. Brass contains copper. Read, not run.
- **The engine accepts beam energies above its tables.** Stopping powers end at 400 MeV; 401 and 450 MeV ran with no
  message. Fix 1's warning covers only the nuclear data.
- **Hydrogen between 9 and 10 MeV** has the same fault as fix 2 mends for the other elements, the other way round:
  the table climbs from zero at 9 MeV while the interaction starts at 10 MeV, so an interaction can be selected and none
  happen. That is probably the 0.0002 per primary that the counters show selected with none happening, at both
  energies and in every engine; the cause was read, not measured. Left alone: the formula's range is upstream's choice.
- **Interactions on every element start at 7 MeV,** although the data of 12 elements start lower. Upstream's choice.
- The whole-engine build fails the undefined-behaviour sanitizer at `compute_geometry.c:49` (a finished lane's NaN
  position converted to an integer), which is why the existing tests switch that check off.

## Reproduce

Copy `build.sh`, `run.sh`, `campaign.sh` and `reduce.py` to a work folder outside the repository, with numpy in
`venv/` there, and set `MCSQUARE_REPO` to the repository. In the work folder:

```
python $MCSQUARE_REPO/validation/mcsquare_pencil_case.py 150 --nx 160 --ny 200 --nz 160 --iso-y 200   # in case_150/
python $MCSQUARE_REPO/validation/mcsquare_pencil_case.py 250 --nx 160 --ny 420 --nz 160 --iso-y 420   # in case_250/
# sources: base = 1cc1e7cf; f1 = 1271cba; f2, f3 = base + fix2_alone.patch, fix3_alone.patch; all = c804a6c;
# each with census_on_1cc1e7c.patch applied (the counters of branch connor/nuclear-secondaries-census, rebased)
./build.sh <source>/src bin/<arm> -DNUCLEAR_CENSUS          # arm = base, f1, f2, f3, all
./campaign.sh 101 130                                       # 270 runs of about 20 s on 4 threads
python $MCSQUARE_REPO/validation/nuclear_range/analyse.py results
```

The dose grids (20 and 43 MB a run) were not kept; each was reduced to depth profiles by `reduce.py`.
