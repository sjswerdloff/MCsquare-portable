"""Regression test for issue #150: beamlets whose dose would be summed over fractions through invalid pointers are refused.

    test_beamlet_fractions.py BINARY     Run it from the repository root. Exit 0: pass. Standard library only.

Fractions are simulated one by one, and summed, only in the robustness mode with Scenario_selection Random. One fraction is
one pass over all beamlets, but the sums are kept either in local variables of that pass (Beamlet_Parallelization True)
or in one buffer for all beamlets (False). So the engine must refuse, before it simulates anything:
- beamlets in parallel with more than one fraction, even for a single spot;
- beamlets one by one with more than one fraction and more than one spot.
It must still run everything next to that: the ACCEPTED cases each differ from a refused one in one setting.
"""

import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_let_phases as case

RANDOM = ["Robustness_Mode True", "Scenario_selection Random", "Num_Random_Scenarios 1"]
REDUCED = ["Robustness_Mode True", "Scenario_selection ReducedSet"]
PARALLEL = ["Beamlet_Mode True", "Beamlet_Parallelization True"]
SERIAL = ["Beamlet_Mode True", "Beamlet_Parallelization False"]
ACCUMULATED = ["4D_Mode True", "Field_type Displacement", "4D_Dose_Accumulation True"]
BY_PHASE = ["4D_Mode True", "Field_type Displacement", "4D_Dose_Accumulation False"]
# name: (config lines, spots, fractions)
REFUSED = {
    "parallel, 1 spot, 2 fractions": (RANDOM + PARALLEL, 1, 2),
    "parallel, 2 spots, 2 fractions": (RANDOM + PARALLEL, 2, 2),
    "one by one, 2 spots, 2 fractions": (RANDOM + SERIAL, 2, 2),
    "parallel, 2 spots, 2 fractions, 4D accumulated": (RANDOM + PARALLEL + ACCUMULATED, 2, 2),
    "one by one, 2 spots, 2 fractions, 4D accumulated": (RANDOM + SERIAL + ACCUMULATED, 2, 2),
    "parallel, 2 spots, 2 fractions, 4D by phase": (RANDOM + PARALLEL + BY_PHASE, 2, 2),
}
ACCEPTED = {
    "one by one, 1 spot, 2 fractions": (RANDOM + SERIAL, 1, 2),
    "parallel, 2 spots, 1 fraction": (RANDOM + PARALLEL, 2, 1),
    "one by one, 2 spots, 1 fraction": (RANDOM + SERIAL, 2, 1),
    "no beamlets, 2 spots, 2 fractions": (RANDOM, 2, 2),
    "Beamlet_Parallelization without Beamlet_Mode, 2 fractions": ([*RANDOM, "Beamlet_Parallelization True"], 2, 2),
    "reduced set of scenarios, parallel, 2 spots, 2 fractions": (REDUCED + PARALLEL, 2, 2),
    "no robustness (Random is set but not used), parallel, 2 spots, 2 fractions": (["Scenario_selection Random", *PARALLEL], 2, 2),
    "no robustness, 4D accumulated, parallel, 2 spots, 2 fractions": (PARALLEL + ACCUMULATED, 2, 2),
}  # fmt: skip


def run(binary: str, d: str, name: str, lines: list[str], spots: int, fractions: int) -> tuple[int, str, list[str]]:
    """Runs one case in the folder `d`; returns the exit code, everything printed and the output files."""
    out = os.path.join(d, name)
    os.makedirs(out)
    plan = case.read_text(os.path.join(d, "plan.txt"))
    for old, new in (
        ("#NumberOfFractions\n1\n", f"#NumberOfFractions\n{fractions}\n"),
        ("####NbOfScannedSpots\n1\n", f"####NbOfScannedSpots\n{spots}\n"),
        ("0.000000 0.000000 1.000000\n", "".join(f"{10 * s}.0 0.0 {1 / spots}\n" for s in range(spots))),
    ):
        assert plan.count(old) == 1, old
        plan = plan.replace(old, new)
    with open(os.path.join(d, f"plan_{name}.txt"), "w") as f:
        f.write(plan)
    config = [
        "Num_Threads 1", "RNG_Seed 7", "Num_Primaries 200", f"CT_File {d}/4DCT/CT_1.mhd",
        f"HU_Density_Conversion_File {d}/HU_Density.txt", f"HU_Material_Conversion_File {d}/HU_Material.txt",
        f"BDL_Machine_Parameter_File {os.getcwd()}/BDL/BDL_default_DN.txt", f"BDL_Plan_File {d}/plan_{name}.txt",
        f"Output_Directory {out}", "Dose_MHD_Output True", "Compute_stat_uncertainty False", "Simulate_nominal_plan False",
        "Systematic_Setup_Error 0.0 0.0 0.0 #", "Random_Setup_Error 0.5 0.5 0.5 #", "Systematic_Range_Error 0.0",
        "Systematic_Amplitude_Error 0.0", "Random_Amplitude_Error 0.0", *lines,
    ]  # fmt: skip
    with open(os.path.join(d, f"config_{name}.txt"), "w") as f:
        f.write("\n".join(config) + "\n")
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(os.getcwd(), "Materials"))
    r = subprocess.run([binary, f"config_{name}.txt"], cwd=d, env=env, capture_output=True, text=True, check=False)
    return r.returncode, r.stdout + r.stderr, sorted(os.listdir(out))


def main(binary: str) -> int:
    """Runs every case and prints one line for each."""
    failures = 0
    with tempfile.TemporaryDirectory(prefix="mcsq_beamlet_fractions.") as d:
        case.make(d, os.getcwd(), 200, 7)
        for k, (name, (lines, spots, fractions)) in enumerate((REFUSED | ACCEPTED).items()):
            rc, text, files = run(binary, d, f"case{k}", lines, spots, fractions)
            if name in REFUSED:
                # "Initialization time" is printed when the simulation starts.
                ok = rc == 1 and "beamlets cannot be summed over" in text and "Initialization time" not in text and not files
                expected = "refused before the simulation"
            else:
                doses = [f for f in files if f.startswith("Dose") and f.endswith(".raw")]
                ok = rc == 0 and len(doses) >= 1 and "Error" not in text
                expected = "run"
            print(f"{'ok' if ok else 'FAIL'}: {name}: expected to be {expected}; rc={rc}, {len(files)} files written")
            if not ok:
                found = [line for line in text.splitlines() if "ERROR: " in line or "Error" in line or line.startswith("    #0")]
                print("\n".join(["    " + line[:200] for line in found[:3]]))
            failures += not ok
    print(f"{failures} of {len(REFUSED) + len(ACCEPTED)} cases failed" if failures else "PASS: beamlets with fractions")
    return 1 if failures else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1])))
