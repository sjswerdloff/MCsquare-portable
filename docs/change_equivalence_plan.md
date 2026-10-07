# Equivalence rerun for a change to the forward code (PLAN)

**Status, 2026-10-06: proposed. sjswerdloff authorised the rerun in session ("Go ahead with the rerun"). Nothing has
run. The run lists, seeds, analysis and decision rule below are fixed by the merge of this file and of the
implementation PR that follows it, before the first full run; nothing is changed after results are read.**

## Why

`main` at 15fa54d carries the forward code the validation report describes: its `src/` is identical to 2f9dab40, the
acquisition commit of parts A and B ([`apples_to_apples_plan.md`](apples_to_apples_plan.md)). A change that alters the
dose for a given seed cannot inherit that status. This plan says what a candidate commit must show before it replaces
`main`. The first candidate is the float-math branch (PR #94, cc8b9ab).

## What PR #94 changes, read from its diff

- `log`, `sin`, `cos` and `sqrt` on `float` data in the batch loops are called at `float` precision (`logf`, `sinf`,
  `cosf`, `sqrtf`) instead of being promoted to `double` and rounded back.
- Box-Muller draws its uniforms in the same order as before and already used the `float` functions; only the loop
  shape changes.
- So the change is a difference of about one unit in the last place of a `float` (relative 6e-8) at each call. As
  a heuristic for scale only: a systematic one-unit bias in every step length would move a 300 mm range by about
  2e-5 mm, against an R80 margin of 0.05 mm. This is not a bound on the dose: trajectories diverge for a given seed,
  and a local error bound is not propagated through transport and branching here. Parts 2 and 3 are the evidence
  about dose.
- `sqrtf(x)` equals `(float)sqrt((double)x)` exactly under IEEE 754, so the `sqrt` sites change nothing unless a
  compiler substitutes an approximate vector routine.

The statistical campaign cannot see an effect of that size: its margins are 2% on ring fractions. Its job here is to
catch a gross error (a wrong vector routine, a miscompiled loop). The sharp test is at the function level.

## Part 1: function-level tests (in PR #94, run by CI on macOS, Linux and Windows)

Two checks, kept separate so that a rounding difference in a surrounding multiply or divide is not read as a
difference in the function. Both are compiled with the production flags, in the same `omp simd` loop shape as the
code, and name each call site by file and function.

1. **The bare function, exhaustively.** `logf` against `(float)log((double)x)` over every positive finite `float`;
   `sqrtf` likewise over every non-negative finite `float`; `sinf` and `cosf` over **every finite `float`**, both
   signs (about 4.3e9 values each). The multiple-scattering angle is drawn from a zero-mean Gaussian, so half its
   arguments are negative and nothing bounds it by 2π; testing all floats removes the per-site domain argument.
2. **The whole site expression**, old against new, for each of the 13 converted sites in #94:
   - `compute_EM_interaction.c`: `log(Te_max/Te_min)` in `cross_section_ionization` and in `Compute_L`; the `sqrt`
     in `Compute_MS_Fippel`.
   - `compute_geometry.c`, `Update_direction`: `cos` and `sin` of theta, `cos` and `sin` of phi, the norm `sqrt`.
   - `compute_hadron.c`, `hadron_step`: the step length `-log(u)/section` and the straggling `sqrt`.
   - `compute_random.c`, Box-Muller: `log`, `sqrt`, `cos`, `sin`; the batch against the old pair loop, 1e8 draws
     from one stream.
   The uniform `u` is taken over (0, 1], a superset of what `pcg32_to_float` returns.

**Which routine each site calls, per toolchain, is established first**, from the disassembly of each named
production function (the call targets inside `cross_section_ionization`, `Compute_L`, `Compute_MS_Fippel`,
`Update_direction`, `hadron_step` and the Box-Muller batch: `__svml_*f`, `_ZGV*` or the scalar `libm` names), not from
the symbols present in the whole binary. The test's loop for a site must show the same call target as that site, or
the test does not count for it. Both are recorded with the result. icc vectorises these loops through SVML and gcc
can through libmvec; neither is bit-identical to the scalar routine.

**Pass, stated per toolchain in the implementation PR before the test is run there:**
- no non-finite result where the old one is finite, anywhere;
- over the whole tested domain (every finite `float` for `sin` and `cos`, since nothing bounds the angle): largest
  difference no more than the linked routine's documented maximum error plus half a unit in the last place, and never
  more than 4. A toolchain whose routine is looser than that is built with its higher-accuracy option (icc:
  `-fimf-precision=high`), and the plan's part 2 and 3 runs use that same build;
- if a toolchain's `sin` or `cos` meets the bound only for `|x| ≤ X`, then either the candidate's site code calls the
  scalar routine for `|x| > X` and that fallback is what is tested, or the toolchain is unsupported for this
  candidate. A bound over part of the domain certifies nothing;
- `sqrt`, and Box-Muller where the scalar routines are linked, are bit-identical; where a vector routine is linked,
  Box-Muller is held to the bound above;
- the mean signed difference is reported for every function and site.

The icc build on the HP runs the same test once by workflow, since CI has no icc.

## Part 2: the campaign, rerun on the candidate

Parts A and B exactly as run at 2f9dab40, with the candidate as the Portable arm:

| contrast | host, threads | arms |
|---|---|---|
| A-port vs A-up | Lenovo, 4 | candidate (MSYS2 gcc) vs OpenMCsquare 85bf2911 + fix (icl) |
| B-pgcc vs B-up | HP WSL2, 3 | candidate (gcc 13) vs upstream + fix (icc) |
| B-picc vs B-up | HP WSL2, 3 | candidate (icc) vs upstream + fix (icc) |

- Cases, histories, runs per cell (8), endpoints (52 per contrast), margins, estimator, TOST, joint and Holm claims,
  PARTIAL and not-established rules: unchanged from `apples_to_apples_plan.md`. Same workflows, collector and analysis.
- The upstream arms are run again in the same acquisition, so each contrast is concurrent on one host.
- New seed blocks, every seed unique and none repeating an earlier seed: A-up 9700xx, A-port 9710xx, B-up 9720xx,
  B-pgcc 9730xx, B-picc 9740xx. `apples_seeds_check.py` enforces it, with the 2f9dab40 seeds added to its earlier list.
- Code changes needed, all before the first run and reviewed: the seed blocks; the acquisition commit as an argument
  wherever 2f9dab40 is a default; a case-F record binding for the new acquisition commit.
- **Case-P endpoints are recomputed by the collector (#52), in this acquisition** (alden-ec2221c7, review of #101):
  each run's P endpoints are derived from its verified dose, header and config files, and the group means,
  uncertainties and degrees of freedom are computed from those under the frozen estimator. The native summaries are a
  cross-check, not the source of a deciding quantity. The result is bound to the new acquisition commit, inputs, run
  IDs, completion and raw hashes; the 2f9dab40 acquisition is preserved untouched. The collector must refuse, with a
  test for each: a wrong acquisition commit or binding, a corrupt or mismatched dose or header, and an altered native
  annotation. No path may fall back to a 2f9dab40 default.
- Time, from the measured medians in `validation/report_data/run_times.json`: Lenovo about 8.1 h (5.2 h candidate,
  2.9 h upstream), HP about 9 h. Jobs over 2 h are covered by the authorisation above.

## Part 3: Mac Studio, candidate against `main`

The 12% gain is on Apple Silicon and Apple's `libm` is a different implementation, so the Studio gets its own
same-host contrast: candidate vs `main`, Apple clang, case P at 100, 150 and 200 MeV and case F, 8 runs per cell and
arm, same endpoints, margins and analysis. Seeds S-ref 9750xx, S-cand 9760xx. There is no upstream arm on the Studio.

- **8 threads, nice 19, both arms** (clement-7074f29f, measured 5 Oct: at 16 threads vivian-1a61bc9a's generation
  rate fell to 7.26 tok/s against her floor of 10.0; at 8 it held 12.3–12.6).
- **No guard reads vivian-1a61bc9a's records.** Her terms for the Studio (7 Oct, to connor-227743e6) are the
  authority: any CPU load; at least 100 GB of reclaimable memory (`vm_stat`: free + inactive + speculative +
  purgeable) before a job starts; a job that takes it under 50 GB is stopped; she is told if use exceeds 100 GB. The
  runner checks memory with `vm_stat` before each run and nothing else. If her rate suffers she says so and the runs
  pause. An earlier draft read her last calls from a judge database chosen by modification time; that is withdrawn.
- The two arms are interleaved run by run, so a pause falls on both.

## Decision rule (proposed; alden-ec2221c7 to review, sjswerdloff decides the merge)

The candidate may replace `main` when all of these hold:

1. Part 1 passes on every toolchain.
2. Every contrast of parts 2 and 3 is complete and verified (not PARTIAL).
3. No endpoint is classified not equivalent in any contrast.
4. In part 2, every endpoint that was equivalent at 2f9dab40 is equivalent again. An endpoint that loses support
   (inconclusive, underpowered) fails this row; it is reported with the direct candidate-against-2f9dab40 Portable
   estimate beside it (descriptive, different acquisitions), and merging despite it is a separate decision that
   sjswerdloff makes on that report. Naming a loss is reporting, not passing.
5. In part 3, every endpoint is equivalent, except those where a ring scores exactly zero in every run of both arms.
   Those are listed as undefined and excluded; a literal zero in both arms is not counted as evidence of equivalence.

Every endpoint's classification is kept in the report, in every contrast, whichever way it falls.

The joint claim was not established at 2f9dab40 (46 of 52 per contrast; far-halo rows at 100 and 150 MeV are
underpowered or undefined at these histories), so it is not expected here and is not the criterion. Rows 3 to 5 are
the criterion, stated now. A result that fails them is reported as it is; no runs are added to rescue it.

## What this does not show

That the candidate's dose equals `main`'s to better than the margins, on any case other than P and F, or in
heterogeneous media. Part 1 is what bounds the size of the change; parts 2 and 3 screen for gross error.

## Reuse

The same three parts apply to any later change to the forward code that alters dose for a given seed (#86, #97),
with part 1 replaced by the test that fits that change. Batching several such changes into one candidate saves a
campaign.
