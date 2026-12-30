"""Regression test for issue #205: a simulation that scores no dose at all ends with an error, not with an empty map.

    test_no_dose.py BINARY     Run it from the repository root. Exit 0: pass. Standard library only.

EMPTY cases: the beam misses the CT, in the plan or in a scenario, or no proton is simulated. The engine must say so and exit with 1, in every mode.
SCORED cases: a part of the simulation rightly gets nothing, and the whole does not. They must run:
- dynamic delivery with one spot: only one of the two phases gets it;
- the same in random scenarios of two fractions that use one phase each, or both;
- beamlets of which one misses the CT.
"""

import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_let_phases as case

MOTION = ["4D_Mode True", "Field_type Displacement"]
BY_PHASE = [*MOTION, "4D_Dose_Accumulation False"]
ACCUMULATED = [*MOTION, "4D_Dose_Accumulation True"]
INTERPLAY = ["Dynamic_delivery True"]
SCENARIOS = ["Robustness_Mode True", "Simulate_nominal_plan False"]
RANDOM = [*SCENARIOS, "Scenario_selection Random", "Num_Random_Scenarios 2", "Systematic_Range_Error 0.0"]
ALL = [*SCENARIOS, "Scenario_selection All", "Systematic_Range_Error 0.001"]
PARALLEL = ["Beamlet_Mode True", "Beamlet_Parallelization True"]
SERIAL = ["Beamlet_Mode True", "Beamlet_Parallelization False"]
HERE, AWAY = 0.0, 5000.0  # x of a spot in mm: in the middle of the CT, and far beside it
# name: (config lines, x of each spot, fractions)
EMPTY = {
    "plan": ([], [AWAY], 1),
    "plan, with the uncertainty": (["Compute_stat_uncertainty True", "Stat_uncertainty 0.0"], [AWAY], 1),
    "energy only": (["Dose_MHD_Output False", "Energy_MHD_Output True"], [AWAY], 1),
    "4D by phase": (BY_PHASE, [AWAY], 1),
    "4D accumulated": (ACCUMULATED, [AWAY], 1),
    "random scenarios, 2 fractions": (RANDOM, [AWAY], 2),
    "random scenarios, 2 fractions, 4D accumulated": (RANDOM + ACCUMULATED, [AWAY], 2),
    "all scenarios": (ALL, [AWAY], 1),
    "a nominal plan with dose, scenarios without": (
        ["Robustness_Mode True", "Scenario_selection All", "Systematic_Range_Error 0.0", "Systematic_Setup_Error 10.0 0.0 0.0 #"],
        [HERE],
        1,
    ),
    "beamlets in parallel": (PARALLEL, [AWAY, AWAY + 10], 1),
    "beamlets one by one": (SERIAL, [AWAY, AWAY + 10], 1),
    "no proton in a fraction": ([*RANDOM, "Num_Primaries 1"], [HERE], 2),
}
SCORED = {
    "plan": ([], [HERE], 1),
    "4D by phase, one spot in one phase": (BY_PHASE + INTERPLAY, [HERE], 1),
    "4D accumulated, one spot in one phase": (ACCUMULATED + INTERPLAY, [HERE], 1),
    "random scenarios of one phase, 2 fractions, one spot": (RANDOM + BY_PHASE + INTERPLAY, [HERE], 2),
    "random scenarios, 4D accumulated, 2 fractions, one spot": (RANDOM + ACCUMULATED + INTERPLAY, [HERE], 2),
    "all scenarios": (ALL, [HERE], 1),
    "beamlets in parallel, one misses": (PARALLEL, [HERE, AWAY], 1),
    "beamlets one by one, one misses": (SERIAL, [AWAY, HERE], 1),
}


def run(binary: str, d: str, name: str, lines: list[str], spots: list[float], fractions: int) -> tuple[int, str, list[float]]:
    """Runs one case in the folder `d`; returns the exit code, everything printed and the total of each map written."""
    out = os.path.join(d, name)
    os.makedirs(out)
    plan = case.read_text(os.path.join(d, "plan.txt"))
    for old, new in (
        ("#NumberOfFractions\n1\n", f"#NumberOfFractions\n{fractions}\n"),
        ("####NbOfScannedSpots\n1\n", f"####NbOfScannedSpots\n{len(spots)}\n"),
        ("0.000000 0.000000 1.000000\n", "".join(f"{x} 0.0 {1 / len(spots)} {k * 10}\n" for k, x in enumerate(spots))),  # time in ms
    ):
        assert plan.count(old) == 1, old
        plan = plan.replace(old, new)
    with open(os.path.join(d, f"plan_{name}.txt"), "w") as f:
        f.write(plan)
    settings = {
        "Num_Threads": "1", "RNG_Seed": "7", "Num_Primaries": "1000", "CT_File": f"{d}/4DCT/CT_1.mhd",
        "HU_Density_Conversion_File": f"{d}/HU_Density.txt", "HU_Material_Conversion_File": f"{d}/HU_Material.txt",
        "BDL_Machine_Parameter_File": f"{os.getcwd()}/BDL/BDL_default_DN.txt", "BDL_Plan_File": f"{d}/plan_{name}.txt",
        "Output_Directory": out, "Dose_MHD_Output": "True", "Compute_stat_uncertainty": "False",
        "Systematic_Setup_Error": "0.0 0.0 0.0 #", "Random_Setup_Error": "0.0 0.0 0.0 #", "Systematic_Amplitude_Error": "0.0",
        "Random_Amplitude_Error": "0.0", "Systematic_Period_Error": "0.0", "Random_Period_Error": "0.0",
    }  # fmt: skip
    settings.update(line.split(" ", 1) for line in lines)
    with open(os.path.join(d, f"config_{name}.txt"), "w") as f:
        f.writelines(f"{tag} {value}\n" for tag, value in settings.items())
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(os.getcwd(), "Materials"))
    r = subprocess.run([binary, f"config_{name}.txt"], cwd=d, env=env, capture_output=True, text=True, check=False)
    totals = [sum(case.read_raw(os.path.join(out, f))) for f in sorted(os.listdir(out)) if f.endswith(".raw")]
    return r.returncode, r.stdout + r.stderr, totals


def main(binary: str) -> int:
    """Runs every case and prints one line for each."""
    failures = 0
    with tempfile.TemporaryDirectory(prefix="mcsq_no_dose.") as d:
        case.make(d, os.getcwd(), 1000, 7)
        cases = [(True, *item) for item in EMPTY.items()] + [(False, *item) for item in SCORED.items()]
        for k, (empty, name, (lines, spots, fractions)) in enumerate(cases):
            rc, text, totals = run(binary, d, f"case{k}", lines, spots, fractions)
            stopped = rc == 1 and "Error: no dose was scored" in text
            reports = [line for line in text.splitlines() if "Sanitizer" in line or "runtime error:" in line]
            ok = (stopped if empty else rc == 0 and any(v > 0 for v in totals)) and not reports
            print(f"{'ok' if ok else 'FAIL'}: {'no dose' if empty else 'dose'}: {name}; rc={rc}, totals {[f'{v:.3g}' for v in totals]}")
            if not ok:
                errors = [line for line in text.splitlines() if "Error" in line]
                print("".join(f"    {line[:200]}\n" for line in (reports + errors)[:3]), end="")
            failures += not ok
    print(f"{failures} of {len(cases)} cases failed" if failures else "PASS: no dose is an error")
    return 1 if failures else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1])))
