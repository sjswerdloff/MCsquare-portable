"""Issue #148 with phases of unequal weight: dynamic delivery, where each 4D phase gets only the spots delivered in it.

    phases_dynamic.py DIR ENGINE [BEFORE]   DIR must not exist. ENGINE is the engine binary under test; BEFORE, if given,
                                            is the engine before the fix: its LET is shown and its dose must be the
                                            same bytes. Run it from the repository root. Exit 0 when ENGINE is dose-averaged.

The case of tests/test_let_phases.py (phase 1 water, phase 2 with a bone slab, zero fields), with a plan of two spots at
the same place: weight 3 delivered at 0 ms and weight 1 at 3500 ms, half a breathing period later. Whatever the random
start of the delivery, the two spots fall in different phases, so one phase carries 3/4 of the plan and the other 1/4.

- run "separate": 4D without accumulation, N primaries: per-phase dose d_p and LET L_p of the pencil.
- run "dynamic": random scenario, 4D accumulated, dynamic delivery, 2N primaries (N a phase).
The right answer is sum(w_p d_p L_p) / sum(w_p d_p), with w = (3, 1) or (1, 3). Which of the two is decided by the
accumulated dose, which must equal sum(w_p d_p) / 4 (the control: with the wrong order it does not).
Standard library only.
"""

import filecmp
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tests"))
import test_let_phases as case

N = 100000


def run(binary: str, d: str, name: str, lines: list[str], primaries: int) -> str:
    """Runs the engine on the two-spot plan with the given extra config lines; returns the output folder."""
    out = os.path.join(d, name)
    os.makedirs(out)
    base = [
        "Num_Threads 1", "RNG_Seed 7", f"Num_Primaries {primaries}", f"HU_Density_Conversion_File {d}/HU_Density.txt",
        f"HU_Material_Conversion_File {d}/HU_Material.txt", f"BDL_Machine_Parameter_File {os.getcwd()}/BDL/BDL_default_DN.txt",
        f"BDL_Plan_File {d}/plan_two_spots.txt", f"Output_Directory {out}", "Dose_MHD_Output True", "LET_MHD_Output True",
        "LET_Calculation_Method StopPow", "Compute_stat_uncertainty False", "Simulate_Nuclear_Interactions False",
        "4D_Mode True", "Field_type Displacement",
    ]  # fmt: skip
    with open(os.path.join(d, f"config_{name}.txt"), "w") as f:
        f.write("\n".join(base + lines) + "\n")
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(os.getcwd(), "Materials"))
    r = subprocess.run(
        [os.path.abspath(binary), f"config_{name}.txt"], cwd=d, env=env, capture_output=True, text=True, check=False
    )
    if r.returncode != 0:
        sys.exit(f"the engine failed on {name}: rc={r.returncode}\n{(r.stdout + r.stderr)[-1500:]}")
    return out


def main(d: str, after: str, before: str | None) -> int:
    """Makes the case, runs it, prints the comparison."""
    os.makedirs(d)
    case.make(d, os.getcwd(), N, 7)
    plan = case.read_text(os.path.join(d, "plan.txt"))
    old = "####NbOfScannedSpots\n1\n####X Y Weight\n0.000000 0.000000 1.000000\n"
    assert plan.count(old) == 1
    with open(os.path.join(d, "plan_two_spots.txt"), "w") as f:
        f.write(
            plan.replace(
                old,
                "####NbOfScannedSpots\n2\n####X Y Weight Time\n0.000000 0.000000 3.000000 0.0\n0.000000 0.000000 1.000000 3500.0\n",
            )
        )

    sep = run(after, d, "separate", ["4D_Dose_Accumulation False"], N)
    dynamic = [
        "4D_Dose_Accumulation True", "Dynamic_delivery True", "Breathing_period 7.0", "Robustness_Mode True",
        "Scenario_selection Random", "Num_Random_Scenarios 1", "Simulate_nominal_plan False",
        "Systematic_Setup_Error 0.0 0.0 0.0 #", "Random_Setup_Error 0.0 0.0 0.0 #", "Systematic_Range_Error 0.0",
        "Systematic_Amplitude_Error 0.0", "Random_Amplitude_Error 0.0", "Systematic_Period_Error 0.0", "Random_Period_Error 0.0",
    ]  # fmt: skip
    dyn_a = run(after, d, "dynamic_after", dynamic, 2 * N)
    dyn_b = run(before, d, "dynamic_before", dynamic, 2 * N) if before else dyn_a
    print(case.read_text(os.path.join(dyn_a, "Robustness_scenarios.txt")).strip().splitlines()[-1])

    dose = [case.read_raw(os.path.join(sep, f"Dose_Phase{p}.raw")) for p in (1, 2)]
    let = [case.read_raw(os.path.join(sep, f"LET_Phase{p}.raw")) for p in (1, 2)]
    d_acc = case.read_raw(os.path.join(dyn_a, "Dose_Scenario_1-1.raw"))
    got = case.read_raw(os.path.join(dyn_a, "LET_Scenario_1-1.raw"))
    old_let = case.read_raw(os.path.join(dyn_b, "LET_Scenario_1-1.raw"))
    same_dose = filecmp.cmp(
        os.path.join(dyn_a, "Dose_Scenario_1-1.raw"), os.path.join(dyn_b, "Dose_Scenario_1-1.raw"), shallow=False
    )
    if before:
        print("dose, before against after:", "SAME" if same_dose else "DIFFERENT")
    d_max = max(d_acc)

    # Which phase got the heavy spot? The accumulated dose says. The other order is the control and must not fit.
    fit = {}
    for w in ((3, 1), (1, 3)):
        fit[w] = max(abs(d_acc[i] - (w[0] * dose[0][i] + w[1] * dose[1][i]) / 4) for i in range(len(got))) / d_max
        print(
            f"accumulated dose against ({w[0]} x phase 1 + {w[1]} x phase 2) / 4: largest difference {fit[w]:.2e} of the largest dose"
        )
    w = min(fit, key=fit.get)
    ok = same_dose and fit[w] < 0.02 and max(fit.values()) > 0.2

    nx, ny, nz = case.NX, case.NY, case.NZ
    print(f"weights of the phases: {w}. On the axis:")
    print(
        "depth mm | weighted dose ph1, ph2 (largest = 1) | LET ph1, ph2 | dose-averaged | phase dose without plan weight | before | after"
    )
    for depth in range(60, 82, 2):
        i = ((nz // 2) * ny + (ny - 1 - depth)) * nx + nx // 2
        a, b = w[0] * dose[0][i], w[1] * dose[1][i]
        right = (a * let[0][i] + b * let[1][i]) / max(a + b, 1e-30)
        unweighted = (dose[0][i] * let[0][i] + dose[1][i] * let[1][i]) / max(dose[0][i] + dose[1][i], 1e-30)
        print(
            f"{case.MM * (depth + 0.5):7.0f}  | {a / 4 / d_max:.3f} {b / 4 / d_max:.3f} | {let[0][i]:6.3f} {let[1][i]:6.3f} | "
            f"{right:6.3f} | {unweighted:6.3f} | {old_let[i]:6.3f} | {got[i]:6.3f}"
        )

    n = bad = 0
    worst = worst_unweighted = worst_before = 0.0
    for i in range(len(got)):
        a, b = w[0] * dose[0][i], w[1] * dose[1][i]
        if max(a, b) < 0.04 * d_max or any(0 < v < 0.04 * d_max for v in (a, b)):
            continue
        right = (a * let[0][i] + b * let[1][i]) / (a + b)
        unweighted = (dose[0][i] * let[0][i] + dose[1][i] * let[1][i]) / (dose[0][i] + dose[1][i])
        n += 1
        worst = max(worst, abs(got[i] - right) / right)
        worst_unweighted = max(worst_unweighted, abs(got[i] - unweighted) / right)
        worst_before = max(worst_before, abs(old_let[i] - right) / right)
        bad += abs(got[i] - right) > 0.02 * right
    print(f"{n} voxels compared: after against dose-averaged: largest difference {100 * worst:.3f}%, {bad} over 2%")
    print(
        f"                  after against dose-averaged without the plan weight: largest difference {100 * worst_unweighted:.1f}%"
    )
    if before:
        print(f"                  before against dose-averaged: largest difference {100 * worst_before:.1f}%")
        ok = ok and worst_before > 0.2
    ok = ok and n > 1000 and bad == 0 and worst_unweighted > 0.1
    print("ok" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3] if len(sys.argv) == 4 else None))
