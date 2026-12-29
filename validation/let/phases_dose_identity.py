"""The fix of issue #148 must not change the dose in any mode it touches, nor the LET where nothing is combined.

    phases_dose_identity.py DIR BEFORE AFTER [PRIMARIES]   DIR must not exist. Run it from the repository root.

Runs the engine before and after the fix with 1 thread and seed 7 in every mode that reaches the changed code, and
compares the raw outputs byte for byte. Dose and Energy must be the same everywhere. The LET must be the same where one
run is written as it is, and is expected to differ where several phases or fractions are combined.
Control: the same mode with seed 8 must give a different dose, or the comparison could not see a change.
Exit 0 only if everything is as it should be. Standard library only.
"""

import filecmp
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tests"))
import test_let_phases as case

ROBUST = [
    "Robustness_Mode True", "Scenario_selection Random", "Num_Random_Scenarios 2", "Simulate_nominal_plan True",
    "Systematic_Setup_Error 0.0 0.0 0.0 #", "Random_Setup_Error 0.5 0.5 0.5 #", "Systematic_Range_Error 0.0",
    "Systematic_Amplitude_Error 0.0", "Random_Amplitude_Error 0.0",
]  # fmt: skip
FOUR_D = ["4D_Mode True", "Field_type Displacement"]
# mode: (config lines, fractions in the plan, is the LET combined from several runs?)
# Beamlets in parallel with 2 fractions were a twelfth mode when section 9 of REPORT.md was written; the engine now refuses
# them (issue #150). One by one they still run here, because the plan has a single spot.
MODES = {
    "plain, LET off": (["LET_MHD_Output False"], 1, False),
    "plain": ([], 1, False),
    "4D, phases written one by one": ([*FOUR_D, "4D_Dose_Accumulation False"], 1, False),
    "4D accumulated": ([*FOUR_D, "4D_Dose_Accumulation True"], 1, True),
    "4D accumulated, beamlets in parallel": ([*FOUR_D, "4D_Dose_Accumulation True", "Beamlet_Mode True", "Beamlet_Parallelization True"], 1, True),
    "4D accumulated, beamlets one by one": ([*FOUR_D, "4D_Dose_Accumulation True", "Beamlet_Mode True", "Beamlet_Parallelization False"], 1, True),
    "random scenarios, 1 fraction": (ROBUST, 1, False),
    "random scenarios, 2 fractions": (ROBUST, 2, True),
    "random scenarios, 2 fractions, beamlets one by one": ([*ROBUST, "Beamlet_Mode True", "Beamlet_Parallelization False"], 2, True),
    "random scenarios, 4D one phase a scenario, 2 fractions": ([*ROBUST, *FOUR_D, "4D_Dose_Accumulation False"], 2, True),
    "random scenarios, 4D accumulated, 2 fractions": ([*ROBUST, *FOUR_D, "4D_Dose_Accumulation True"], 2, True),
}  # fmt: skip


def run(binary: str, d: str, out: str, lines: list[str], fractions: int, seed: int, primaries: int) -> None:
    """Runs one mode into the folder `out`."""
    os.makedirs(out)
    plan = case.read_text(os.path.join(d, "plan.txt"))
    with open(os.path.join(out, "plan.txt"), "w") as f:
        f.write(plan.replace("#NumberOfFractions\n1\n", f"#NumberOfFractions\n{fractions}\n"))
    base = [
        "Num_Threads 1", f"RNG_Seed {seed}", f"Num_Primaries {primaries}", f"CT_File {d}/4DCT/CT_2.mhd",
        f"HU_Density_Conversion_File {d}/HU_Density.txt", f"HU_Material_Conversion_File {d}/HU_Material.txt",
        f"BDL_Machine_Parameter_File {os.getcwd()}/BDL/BDL_default_DN.txt", f"BDL_Plan_File {out}/plan.txt",
        f"Output_Directory {out}", "Dose_MHD_Output True", "Energy_MHD_Output True", "LET_MHD_Output True",
        "LET_Calculation_Method StopPow", "Compute_stat_uncertainty False", "Simulate_Nuclear_Interactions True",
    ]  # fmt: skip
    if "LET_MHD_Output False" in lines:
        base.remove("LET_MHD_Output True")
    with open(os.path.join(out, "config.txt"), "w") as f:
        f.write("\n".join(base + lines) + "\n")
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(os.getcwd(), "Materials"))
    r = subprocess.run(
        [os.path.abspath(binary), os.path.join(out, "config.txt")], cwd=d, env=env, capture_output=True, text=True, check=False
    )
    if r.returncode != 0:
        sys.exit(f"the engine failed in {out}: rc={r.returncode}\n{(r.stdout + r.stderr)[-1500:]}")


def main(d: str, before: str, after: str, primaries: int) -> int:
    """Runs every mode with both engines and prints one line a mode."""
    os.makedirs(d)
    case.make(d, os.getcwd(), primaries, 7)
    bad = 0
    for k, (mode, (lines, fractions, combined)) in enumerate(MODES.items()):
        b, a = os.path.join(d, f"m{k}_before"), os.path.join(d, f"m{k}_after")
        run(before, d, b, lines, fractions, 7, primaries)
        run(after, d, a, lines, fractions, 7, primaries)
        raws = sorted(f for f in os.listdir(b) if f.endswith(".raw"))
        if raws != sorted(f for f in os.listdir(a) if f.endswith(".raw")) or not any(f.startswith("Dose") for f in raws):
            print(f"{mode}: the two engines wrote different files, or no dose: {raws}")
            bad += 1
            continue
        result = {"Dose": [], "Energy": [], "LET": []}
        for f in raws:
            result[f.split("_")[0].split(".")[0]].append(filecmp.cmp(os.path.join(b, f), os.path.join(a, f), shallow=False))
        dose_ok = all(result["Dose"]) and all(result["Energy"])
        text = f"{mode}: Dose {'SAME' if all(result['Dose']) else 'DIFFERENT'} ({len(result['Dose'])} files), Energy {'SAME' if all(result['Energy']) else 'DIFFERENT'}"
        if result["LET"]:
            n_same = sum(result["LET"])
            text += f", LET same in {n_same} of {len(result['LET'])} files"
            # Combined modes: the nominal run of the robustness mode is a single run and stays the same; the rest must change.
            if not combined and n_same != len(result["LET"]):
                dose_ok = False
            if combined and n_same == len(result["LET"]):
                dose_ok = False
        print(text + ("" if dose_ok else "   <-- NOT AS IT SHOULD BE"))
        bad += not dose_ok
    c = os.path.join(d, "control_seed8")
    run(after, d, c, MODES["4D accumulated"][0], 1, 8, primaries)
    differs = not filecmp.cmp(os.path.join(c, "Dose.raw"), os.path.join(d, "m3_after", "Dose.raw"), shallow=False)
    print(
        "control, 4D accumulated with seed 8 against seed 7: Dose",
        "DIFFERENT, as it must be" if differs else "SAME: the comparison sees nothing",
    )
    bad += not differs
    return 1 if bad else 0


if __name__ == "__main__":
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1]), sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) == 5 else 20000))
