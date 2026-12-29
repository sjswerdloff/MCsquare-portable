"""Issue #148 for fractions: is the LET accumulated over two fractions dose-averaged? Standard library only.

    phases_fractions.py DIR BEFORE AFTER     DIR must not exist; BEFORE and AFTER are engine binaries (before and after the fix).
                                             Run it from the repository root. Exit 0 when AFTER is dose-averaged.

Fractions are accumulated only in the robustness mode with random scenarios, where each fraction gets its own random
setup shift. The phantom is water with 20 mm of bone in front of one half (x index 12 and up), and the shifts are a few
mm, so the two fractions put different shares of the pencil behind the bone: different dose and LET in the same voxel.

A fraction cannot be run alone with a chosen shift, so the two fractions are recovered like this (1 thread, one seed):
- run "one": the plan with 1 fraction, N primaries. The scenario draws the same first shift and the transport has the
  same seed, so this is fraction 1 exactly: dose D1 and LET L1.
- run "two", engine BEFORE, plan with 2 fractions, 2N primaries: dose (D1 + D2) / 2 and, because BEFORE averages the
  finished maps with equal weights, LET (L1 + L2) / 2. So D2 = 2 x dose - D1 and L2 = 2 x LET - L1.
- run "two", engine AFTER: its LET is compared with (D1 x L1 + D2 x L2) / (D1 + D2).
Controls: D2 and L2 must not be negative (they would be if run "one" were not fraction 1); the dose of the two engines
must be the same bytes; with 1 fraction the two engines must give the same LET bytes.
"""

import array
import filecmp
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tests"))
import test_let_phases as case

N = 100000


def run(binary: str, d: str, name: str, fractions: int, repo: str) -> str:
    """Runs one random scenario of `fractions` fractions; returns the output folder."""
    out = os.path.join(d, name)
    os.makedirs(out)
    plan = case.read_text(os.path.join(d, "plan.txt"))
    assert plan.count("#NumberOfFractions\n1\n") == 1
    with open(os.path.join(d, f"plan_{name}.txt"), "w") as f:
        f.write(plan.replace("#NumberOfFractions\n1\n", f"#NumberOfFractions\n{fractions}\n"))
    lines = [
        "Num_Threads 1", "RNG_Seed 7", f"Num_Primaries {N * fractions}", f"CT_File {d}/CT_half.mhd",
        f"HU_Density_Conversion_File {d}/HU_Density.txt", f"HU_Material_Conversion_File {d}/HU_Material.txt",
        f"BDL_Machine_Parameter_File {repo}/BDL/BDL_default_DN.txt", f"BDL_Plan_File {d}/plan_{name}.txt",
        f"Output_Directory {out}", "Dose_MHD_Output True", "Energy_MHD_Output True", "LET_MHD_Output True",
        "LET_Calculation_Method StopPow", "Compute_stat_uncertainty False", "Simulate_Nuclear_Interactions False",
        "Robustness_Mode True", "Scenario_selection Random", "Num_Random_Scenarios 1", "Simulate_nominal_plan False",
        "Systematic_Setup_Error 0.0 0.0 0.0 #", "Random_Setup_Error 1.0 1.0 1.0 #", "Systematic_Range_Error 0.0",
    ]  # fmt: skip
    with open(os.path.join(d, f"config_{name}.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(repo, "Materials"))
    r = subprocess.run(
        [os.path.abspath(binary), f"config_{name}.txt"], cwd=d, env=env, capture_output=True, text=True, check=False
    )
    if r.returncode != 0 or not os.path.exists(os.path.join(out, "LET_Scenario_1-1.raw")):
        sys.exit(f"the engine failed on {name}: rc={r.returncode}\n{(r.stdout + r.stderr)[-1500:]}")
    shifts = [
        line.split("Random_Setup")[1].split(")")[0]
        for line in case.read_text(os.path.join(out, "Robustness_scenarios.txt")).splitlines()
        if "Random_Setup(" in line
    ]
    print(f"{name}: setup shifts of the fractions:", ", ".join(s + ")" for s in shifts))
    return out


def main(d: str, before: str, after: str) -> int:
    """Makes the phantom, runs the four cases, prints the comparison."""
    repo = os.getcwd()
    os.makedirs(d)
    case.make(d, repo, N, 7)  # for the tables and the plan
    nx, ny, nz = case.NX, case.NY, case.NZ
    ct = array.array("f", [case.WATER_HU]) * (nx * ny * nz)
    for z in range(nz):
        for depth in range(case.BONE_FROM, case.BONE_TO):
            row = (z * ny + (ny - 1 - depth)) * nx
            for x in range(nx // 2, nx):
                ct[row + x] = case.BONE_HU
    case.write_mhd(os.path.join(d, "CT_half.mhd"), ct)

    one_b = run(before, d, "one_before", 1, repo)
    one_a = run(after, d, "one_after", 1, repo)
    two_b = run(before, d, "two_before", 2, repo)
    two_a = run(after, d, "two_after", 2, repo)

    def same(a: str, b: str, name: str) -> bool:
        return filecmp.cmp(os.path.join(a, name), os.path.join(b, name), shallow=False)

    ok = True
    for label, a, b, name, want in (
        ("1 fraction, dose, before against after", one_b, one_a, "Dose_Scenario_1-1.raw", True),
        ("1 fraction, LET, before against after", one_b, one_a, "LET_Scenario_1-1.raw", True),
        ("2 fractions, dose, before against after", two_b, two_a, "Dose_Scenario_1-1.raw", True),
        ("2 fractions, LET, before against after (must differ)", two_b, two_a, "LET_Scenario_1-1.raw", False),
        ("control: dose of 1 fraction against 2 fractions (must differ)", one_b, two_b, "Dose_Scenario_1-1.raw", False),
    ):
        r = same(a, b, name)
        print(f"{label}: {'SAME' if r else 'DIFFERENT'}")
        ok = ok and (r == want)

    d1 = case.read_raw(os.path.join(one_b, "Dose_Scenario_1-1.raw"))
    l1 = case.read_raw(os.path.join(one_b, "LET_Scenario_1-1.raw"))
    dm = case.read_raw(os.path.join(two_b, "Dose_Scenario_1-1.raw"))
    lm = case.read_raw(os.path.join(two_b, "LET_Scenario_1-1.raw"))
    got = case.read_raw(os.path.join(two_a, "LET_Scenario_1-1.raw"))
    d_max = max(max(d1), max(dm))
    d2 = [2 * dm[i] - d1[i] for i in range(len(d1))]
    l2 = [2 * lm[i] - l1[i] for i in range(len(d1))]
    print(
        f"controls: smallest D2 {min(d2) / d_max:.1e} of the largest dose, smallest L2 {min(l2):.1e} keV/um (neither may be clearly negative)"
    )
    ok = ok and min(d2) > -1e-5 * d_max and min(l2) > -1e-3

    print("x index 11 (water side of the edge), z on the axis:")
    print("depth mm | dose fr1, fr2 (largest = 1) | LET fr1, fr2 | dose-averaged | equal weights | before | after")
    for depth in range(60, 82, 2):
        i = ((nz // 2) * ny + (ny - 1 - depth)) * nx + 11
        right = (d1[i] * l1[i] + d2[i] * l2[i]) / max(d1[i] + d2[i], 1e-30)
        print(
            f"{case.MM * (depth + 0.5):7.0f}  | {d1[i] / d_max:.3f} {d2[i] / d_max:.3f} | {l1[i]:6.3f} {l2[i]:6.3f} | "
            f"{right:6.3f} | {0.5 * (l1[i] + l2[i]):6.3f} | {lm[i]:6.3f} | {got[i]:6.3f}"
        )

    # Voxels where each fraction left nothing or at least 1% of the largest dose (see tests/test_let_phases.py for why).
    n = bad = 0
    worst = worst_before = 0.0
    for i in range(len(d1)):
        if max(d1[i], d2[i]) < 0.01 * d_max or any(0 < v < 0.01 * d_max for v in (d1[i], d2[i])):
            continue
        right = (d1[i] * l1[i] + d2[i] * l2[i]) / (d1[i] + d2[i])
        n += 1
        worst = max(worst, abs(got[i] - right) / right)
        worst_before = max(worst_before, abs(lm[i] - right) / right)
        bad += abs(got[i] - right) > 0.02 * right
    print(f"{n} voxels compared: after against dose-averaged: largest difference {100 * worst:.3f}%, {bad} over 2%")
    print(f"                  before against dose-averaged: largest difference {100 * worst_before:.1f}%")
    ok = ok and n > 1000 and bad == 0 and worst_before > 0.2
    print("ok" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3]))
