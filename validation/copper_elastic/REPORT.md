# Elastic scattering on copper above 150 MeV

Issue #165. The plan, [`PLAN.md`](PLAN.md), was committed before any dose was compared. Every number is in
[`results.md`](results.md), written by `analyse.py`.

**The dose measurements were made on main `9dfe368dfa64cd42c3ee3ad775f255919708b0ad`** (fix at `666a58f`, report at
`b9f6b67`). The branch has since merged main `03e574e`, which adds the interactions between 249 and 250 MeV (#166).
The measurements were not repeated: at 200 MeV the merged branch is byte-identical to `b9f6b67` (see "After the
merge").

## The answer

- **The defect is real and it changes dose behind brass by several percent.** Above 150 MeV main reads past the end
  of copper's elastic table. In our builds that removed every inelastic interaction in brass from 180 MeV up. Behind
  20 mm of brass at 200 MeV, the fixed engine gives 7.4% less dose than main, a 6.7% lower peak, and 24% less dose
  20 to 50 mm from the axis (percent of main's value). Turned round, main gives 8.0%, 7.2% and 31.5% more than the
  fixed engine.
- **The fix is in:** no nuclear table is read outside its rows, and the table and the sampling use the same value.
  Runs without copper are byte-identical.
- **Only the total dose behind the slab is settled.** It is the same whichever cross section copper gets (the two
  candidates differ by 0.04 ± 0.02% of main's value). Everything else measured behind the slab still depends on that
  choice and exceeds the limits fixed in the plan: the peak height (2.1%, limit 0.5%), R80 (0.15 mm, limit 0.05 mm)
  and the dose 20 to 50 mm from the axis (21% behind the slab, 14% beside the edge, limit 2%).
- **What copper's elastic cross section should be between 150 and 250 MeV is not settled.** I could not get published
  data (the sites tried refused or failed). As instructed for that case, the branch keeps the present values: the
  straight line through the last two points, now stopped at zero. The other candidate is to hold the 150 MeV value.
  **This needs a copper table that reaches 250 MeV.**

## What main does

- Copper's elastic table (`Materials/copper/ICRU_Nuclear_elastic.dat`) ends at 150 MeV. It is the only nuclear table,
  elastic, inelastic or prompt gamma, of the 13 elements that ends below 250 MeV.
- Two mixtures contain copper. Brass is 86% copper and 14% lead by mass. **Ti-6Al-4V has 0.018% copper, by mistake:**
  its file gives label 9 as "titanium" and label 10 as "iron", but the engine reads the label and not the name, and
  in `Materials/list.dat` 9 is iron and 10 is copper. So Ti-6Al-4V is treated as 93.5% iron with a trace of copper.
  Read in the files and in `data_materials.c`; not run, not fixed here.
- **Under the address sanitizer** main stops in both brass cases at 200 MeV: heap overflow at
  `compute_nuclear_interaction.c:188`, the mixture's lookup of copper's elastic cross section. That is reached before
  `Compute_Elastic_ICRU` (`:286-293`), which reads past the end in the same way for the angles. The pure-element
  lookup (`:123-128`) does too. Water alone runs clean.
- **In the ordinary build on this laptop** the memory after the table read as zero. The interpolation then gives
  copper (value at 150 MeV) x E / 150, which is more than brass's whole entry in the table that decides whether an
  interaction happens. Of 200000 selected interactions in brass, the inelastic share was 30% at 149 MeV, 21% at 160,
  4% at 170 and **none at 180, 200 and 240 MeV**. The angles came out as the 150 MeV distribution, and nothing was
  NaN. Another build or machine may read something else there.
- That table extrapolates copper's elastic cross section in a straight line: 1.738 barn at 150 MeV, 0.279 at 200,
  zero at 209.5 and negative above. Brass's entry was negative in 10 rows, from 240 MeV up.

## The fix (commit `666a58f`)

- `Nuclear_energy_row` gives the row to interpolate from, always inside the list.
- `Nuclear_elastic_cross_section` is the one value for a mixture's table and for the sampling. Above an element's
  last energy it is the straight line through the last two points, not below zero.
- Above the last energy the angular distribution of the last energy is held.
- Both are approximations and are stated as such in the code and the README.

Every lookup by energy that uses a row and the next one (line numbers of main `9dfe368`):

| Where | Was it safe? | Now |
|---|---|---|
| `compute_nuclear_interaction.c:123-128`, pure element, elastic cross section | **No**, copper above 150 MeV | Fixed: `Nuclear_elastic_cross_section` |
| `:185-190`, mixture, elastic cross section | **No**, copper above 150 MeV | Fixed: the same function |
| `:286-293`, `Compute_Elastic_ICRU`, angles | **No**, copper above 150 MeV | Fixed: row inside the table, last distribution held |
| `:140`, `:195-200`, inelastic row | Yes: interactions happen between 7 and 249 MeV (250 MeV since the merge) and every inelastic table covers 7 to 250 MeV | Goes through `Nuclear_energy_row` all the same |
| `:338-424`, `:476-554`, `:607-683`, recoils and secondary protons, deuterons, alphas | Yes: they use the inelastic row passed to them | Unchanged |
| `:379-385`, `:508-514`, `:639-645`, row of the sampled secondary energy | Yes: the cumulative list starts at zero in every block of the four elements checked (oxygen, carbon, copper, lead), and the random number is kept inside (0, 1), so the row is 0 to n-2 | Unchanged |
| `:737-748`, prompt gamma, row of the proton energy | Yes with the present data (all 13 tables reach 250 MeV); the guard itself let the last row through | Guard corrected (`>=`) |
| `:766-772`, prompt gamma, row of the gamma energy | **No**: the first row isn't zero, so a gamma in it was read from before the table (issue #169) | Fixed in #171: `PromptGamma_energy` |
| `:83`, `:119-121`, `:166-168`, the table of total cross sections | Yes: rows 0 to 249, read only below 249 MeV. The mixture's read at `:164-168` has no bound of its own and relies on the cross section being zero from 249 MeV | Unchanged by this fix; since the merge of #166 the table has a row at 250 MeV and both reads have a bound |
| `data_nuclear.c:555-577`, `:616-634`, building that table | Yes: the row is held inside the list | The mixture's elastic part now calls the shared function |
| `compute_beam_model.c:325-355`, `data_beam_model.c:1093-1098`, beam model; `data_ct.c:118-122`, HU to density | Yes: the row is held inside the list | Unchanged |
| `compute_EM_interaction.c:61-66`, `compute_scoring.c:346`, stopping power | **No above 400 MeV**, where the table ends; nothing refuses such a beam | **Not fixed**: not a nuclear table; noted in the #154 report |

## Copper's cross section between 150 and 250 MeV

| | 150 MeV | 200 MeV | 250 MeV |
|---|---|---|---|
| Straight line, stopped at zero (kept) | 1.738 b | 0.279 b | 0 |
| Hold the 150 MeV value | 1.738 b | 1.738 b | 1.738 b |
| Published data | | not obtained | not obtained |
| For comparison, same data set: iron | 0.365 b | 0.243 b | 0.242 b |
| lead | 2.092 b | 1.284 b | 1.063 b |

- **Published data: none obtained.** Two automated searches of open sources returned no number for proton plus copper
  at these energies. `t2.lanl.gov` failed (SSL), the IAEA ENDF page answered HTTP 402, the JAEA JENDL pages HTTP 503,
  and the TENDL host did not resolve; none was retried. The one relevant fact read: the ENDF/B-VIII.0 proton
  sublibrary goes "mostly to 150 MeV" (https://www.nndc.bnl.gov/endf-b8.0/), which fits a copper table that stops
  there. Not confirmed for copper itself.
- **Iron and lead, in the same data set, fall to 0.67 and 0.61 of their 150 MeV value at 200 MeV and then level
  off.** If copper behaves like them, the truth lies between the two candidates: the line is too low (0.16 of the
  150 MeV value at 200 MeV, nothing from 209.5 MeV), the held value too high. That is an inference from other
  elements, not data for copper.
- Copper's elastic cross sections in this data set are 4.8 times iron's at 150 MeV. Not explained; it may be a
  different convention for what counts as elastic. Not checked.

## Effect on dose

200 MeV, one pencil of sigma 3 mm, no energy spread, 1 mm voxels, 10 seeds (201 to 210) of 1e6 primaries per engine
and case, 4 threads. A difference is the mean of the differences for the same seed, ± its standard error. **Every
percentage in the two tables is of main's value** (R80 in mm). Dose in water only.

**Slab: 20 mm of brass across the beam, water behind** (main R80 178.48 mm from the entry face)

| Quantity | Fix minus main, % of main | Held value minus fix, % of main |
|---|---|---|
| Dose in the water behind the brass | **-7.45 ± 0.02** | -0.04 ± 0.02 |
| First 10 mm of water | -4.38 ± 0.04 | +0.15 ± 0.04 |
| Peak height | **-6.73 ± 0.05** | **-2.08 ± 0.03** |
| Ring 20 to 50 mm from the axis, to R80 | **-23.95 ± 0.09** | **+21.45 ± 0.07** |
| R80 | +0.125 ± 0.004 mm | -0.147 ± 0.003 mm |

**Edge: brass thicker than the range on one side of the axis, half the pencil blocked** (main R80 260.38 mm)

| Quantity | Fix minus main, % of main | Held value minus fix, % of main |
|---|---|---|
| Dose on the open side | -1.56 ± 0.03 | +1.07 ± 0.03 |
| Peak height, open side | -0.05 ± 0.10, not seen, smaller than 0.25 | +0.05 ± 0.07, not seen, smaller than 0.19 |
| Open side 20 to 50 mm from the axis, to R80 | **-10.69 ± 0.15** | **+13.66 ± 0.15** |
| Dose in the water behind the brass | -0.39 ± 0.04 | -0.10 ± 0.07, not seen, smaller than 0.25 |
| R80, open side | -0.008 ± 0.008 mm, not seen, smaller than 0.025 mm | +0.009 ± 0.006 mm, not seen, smaller than 0.020 mm |

- **Fix against main, slab.** With the fix, protons are again removed by inelastic interactions in the brass while
  they are above 150 MeV: the dose behind falls by 4.4% of main's just behind the brass and by 9.3% just before the peak.
- **The ring** measures protons scattered out of the beam by elastic scattering on copper. Main, by accident, had more
  of it than either candidate; the line has least.
- **By the sizes fixed in the plan the choice of cross section matters** for the peak height (2.1% against 0.5%), the
  ring (21% and 14% against 2%), and R80 behind the slab (0.15 mm against 0.05 mm). It does not for the total dose
  behind the slab (0.04%), the first 10 mm of water (0.15%), or anything measured in the edge case other than the
  ring and the open side's total (1.07%, against 0.5%).

## Controls

- **Without copper nothing changes.** Water, 200 MeV, nuclear on, 1 thread, 1e5 primaries: `Dose.raw` sha256
  `f32fcafe...` from main, from the fix and from the held-value engine with seed 7; `e3472b92...` from main and the fix
  with seed 8. The seeds differ, so the comparison can fail.
- **With copper it does:** slab, seed 7: main `b5e53123...`, fix `13d1d100...`, held value `0b62e8cb...`.
- **The fixed engine under the address sanitizer** runs both brass cases to the end with no report (20000 primaries).

## After the merge of main 03e574e

- Both changes are kept: every energy up to and including 250 MeV interacts, every lookup stays inside its table, and
  the table and the sampling share `Nuclear_elastic_cross_section`.
- **Copper between 249 and 250 MeV:** its elastic cross section is zero there (the line stops at 209.5 MeV); brass's
  table row at 250 MeV equals copper's inelastic part plus lead's two parts; at 249.5 MeV, of 100000 selected
  interactions in brass 94.2% were inelastic and 5.8% elastic (expected 94.1 and 5.9), none did nothing; the angles
  in copper at 250 MeV are those of 150 MeV. All four are now in the test.
- `make test_copper_elastic`, `make test_nuclear_range` and the 14 other C targets pass (macOS, clang).
- **Water, 150 MeV, nuclear on, 1 thread, 1e5 primaries: byte-identical to main `03e574e`** with seed 7
  (`cdfb2367...`) and seed 8 (`bfc2a5a7...`); the two seeds differ.
- **Brass slab, 200 MeV, seed 7: byte-identical to `b9f6b67`** (`13d1d100...`); main `03e574e` gives `b5e53123...`,
  as main `9dfe368` did. So the merge changed nothing at 200 MeV and the dose measurements stand.

## Tests

`make test_copper_elastic` (`tests/test_copper_elastic.c`), with the undefined-behaviour and address sanitizers, in
both CI workflows. Expected values are worked out in the test from the numbers in the ICRU files. Each part of the fix
was removed in a copy of the source and the test watched to fail:

| Removed | Fails on |
|---|---|
| The stop at zero | "copper: elastic at 210 MeV" (-0.00012 instead of 0), 3 more, and "brass: table rows ... zero or negative" (10) |
| The shared value, in the sampling | "brass at 200 MeV: share of selected interactions that are inelastic" (0 instead of 0.706) |
| The shared value, in the table | "brass: table at 200 MeV is the sum of its parts", and "selected and nothing happened" (57%) |
| Holding the last angular distribution | "copper angles: mean angle at 200 MeV over that at 150 MeV" (0.85 instead of 1), and 2 more |
| The row function's upper bound | "row: energy 45 in a list of 10, 20, 30, 40" (3 instead of 2), then the address sanitizer |
| The row function's lower bound | "row: energy -5 in a list of 10, 20, 30, 40" (-1 instead of 0) |

The removals were made before the merge; those assertions are unchanged by it.

The test cannot be built against main's source (the two functions do not exist there); main's failure is the address
sanitizer report above.

## Limits

- **200 MeV only, brass in a CT only.** The plan's aperture device (`compute_aperture.c`) and the range shifter use
  the same functions but were not run. No other energy, no energy spread, no broad field.
- **Neither candidate cross section is data.** No comparison with measurement or another code.
- **The edge case's CT is 300 mm deep,** not the 220 mm of the plan: the open side needs the full range. Found when
  the analysis was written, before any edge result was read; the first campaign was stopped and restarted.
- What main reads past the table depends on the memory. The numbers for main are those of this build on this laptop.
- The held angular distribution is too wide for energies above 150 MeV; how much was not estimated.
- Laptop, clang, `-O3 -mcpu=native`, single precision. The test was not built with gcc.

## Reproduce

Copy this folder's scripts and `scanner/` to a work folder outside the repository, with numpy in `venv/` there, and
set `MCSQUARE_REPO` to the repository. In the work folder:

```
PYTHONPATH=$MCSQUARE_REPO/validation python make_cases.py cases
./build.sh <source>/src bin/<arm>      # main = 9dfe368; fix = 666a58f; hold = fix + hold_150MeV_value.patch
./campaign.sh 201 210                  # 60 runs of about 15 s on 4 threads
python $MCSQUARE_REPO/validation/copper_elastic/analyse.py results
./probe.sh <source>/src bin/probe -DREAD_PAST_END && (cd $MCSQUARE_REPO && <work folder>/bin/probe 200)
```
