"""Regression test for issues #162 and #164: which breathing phases a robustness scenario simulates, without 4D accumulation.

    test_scenario_phases.py BINARY     Run it from the repository root. Exit 0: pass. Standard library only.

- Scenario_selection Random draws one phase for each scenario and writes it in Robustness_scenarios.txt. The scenario's
  dose must be the dose of that phase, for the whole plan, for beamlets in parallel and for beamlets one by one.
- Scenario_selection All and ReducedSet draw no phase, so every phase is simulated and written to its own file.

The reference is a run without robustness: the dose of each phase of test_let_phases.py. Phase 1 is water, and phase 2 has
bone in it, so its Bragg peak is about 14 mm shallower. The field that takes phase 2 to the reference phase moves it by 2.5
voxels along the beam. A random scenario is deformed to the reference phase, so there phase 2's distal edge must move by that
much and phase 1's must not move; the maps written for each phase are not deformed. All the errors are zero except the one that All and ReducedSet
need to have a scenario at all: a range error of 0.001 %.
"""

import array
import os
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_let_phases as case

PRIMARIES = 2000
SHIFT = 2.5  # voxels
Summary = tuple[float, float]  # total dose, depth of the distal edge in voxels
SCENARIOS = 6
TOLERANCE = 0.05  # of the total dose. Moving phase 2 changes its total by 2.4 %, at the edge where the beam enters
PLANS = {
    "whole plan": [],
    "beamlets in parallel": ["Beamlet_Mode True", "Beamlet_Parallelization True"],
    "beamlets one by one": ["Beamlet_Mode True", "Beamlet_Parallelization False"],
}


def summary(path: str) -> Summary:
    """The total of a dose map, and the depth beyond the Bragg peak where the dose falls to half of the peak."""
    dose: array.array = case.read_raw(path)
    by_depth = [0.0] * case.NY
    for i, value in enumerate(dose):
        by_depth[case.NY - 1 - (i // case.NX) % case.NY] += value
    half = max(by_depth) / 2
    last = max(k for k, value in enumerate(by_depth) if value >= half)
    return sum(by_depth), last + (by_depth[last] - half) / (by_depth[last] - by_depth[last + 1])


def same(a: Summary, b: Summary, shift: float = 0.0) -> bool:
    """Whether two dose maps have the same total, and distal edges that lie `shift` voxels apart."""
    return abs(a[0] / b[0] - 1) < TOLERANCE and abs(abs(a[1] - b[1]) - shift) < 0.3


def run(binary: str, d: str, name: str, lines: list[str]) -> tuple[int, str, str]:
    """Runs one case in the folder `d`; returns the exit code, everything printed and the output folder."""
    out = os.path.join(d, name)
    os.makedirs(out)
    config = [
        "Num_Threads 1", "RNG_Seed 7", f"Num_Primaries {PRIMARIES}", f"CT_File {d}/4DCT/CT_1.mhd",
        f"HU_Density_Conversion_File {d}/HU_Density.txt", f"HU_Material_Conversion_File {d}/HU_Material.txt",
        f"BDL_Machine_Parameter_File {os.getcwd()}/BDL/BDL_default_DN.txt", f"BDL_Plan_File {d}/plan.txt",
        f"Output_Directory {out}", "Dose_MHD_Output True", "Compute_stat_uncertainty False",
        "Simulate_Nuclear_Interactions False", "4D_Mode True", "Field_type Displacement", "4D_Dose_Accumulation False",
        "Systematic_Setup_Error 0.0 0.0 0.0 #", "Random_Setup_Error 0.0 0.0 0.0 #",
        "Systematic_Amplitude_Error 0.0", "Random_Amplitude_Error 0.0", *lines,
    ]  # fmt: skip
    with open(os.path.join(d, f"config_{name}.txt"), "w") as f:
        f.write("\n".join(config) + "\n")
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(os.getcwd(), "Materials"))
    r = subprocess.run([binary, f"config_{name}.txt"], cwd=d, env=env, capture_output=True, text=True, check=False)
    return r.returncode, r.stdout + r.stderr, out


def doses(out: str) -> dict[str, Summary]:
    """The summary of every dose map in a folder, by file name. The nominal plan's maps are left out."""
    names = [f for f in sorted(os.listdir(out)) if f.startswith("Dose") and f.endswith(".raw") and "Nominal" not in f]
    return {f: summary(os.path.join(out, f)) for f in names}


def check_random(out: str, reference: list[Summary]) -> list[str]:
    """Each random scenario holds the dose of the phase that Robustness_scenarios.txt names for it."""
    log = case.read_text(os.path.join(out, "Robustness_scenarios.txt"))
    drawn = {int(s): int(p) for s, p in re.findall(r"Scenario \((\d+)/\d+\):.*4D_phase\((\d+)\)", log)}
    faults = []
    # Twice each: if a scenario left the engine with one phase, only the first scenario could draw phase 2.
    if len(drawn) != SCENARIOS or any(list(drawn.values()).count(phase) < 2 for phase in (1, 2)):
        faults.append(f"the test needs {SCENARIOS} scenarios that draw each phase at least twice, and got {drawn}")
    found = doses(out)
    if len(found) != SCENARIOS:
        faults.append(f"{len(found)} dose maps for {SCENARIOS} scenarios: {list(found)}")
    for s, phase in drawn.items():
        maps = [v for f, v in found.items() if f.startswith(f"Dose_Scenario_{s}-{SCENARIOS}")]
        if len(maps) != 1 or not same(maps[0], reference[phase - 1], SHIFT if phase == 2 else 0.0):
            faults.append(f"scenario {s} drew phase {phase}: expected {reference[phase - 1]}, got {maps}")
    return faults


def check_every_phase(out: str, reference: list[Summary]) -> list[str]:
    """Each of the 2 scenarios (range error up and down) has one map for each phase, with that phase's dose."""
    found = doses(out)
    faults = [] if len(found) == 4 else [f"{len(found)} dose maps for 2 scenarios of 2 phases: {list(found)}"]
    for s in (1, 2):
        for phase in (1, 2):
            maps = [v for f, v in found.items() if f.startswith(f"Dose_Scenario_{s}-2") and f.endswith(f"_Phase{phase}.raw")]
            if len(maps) != 1 or not same(maps[0], reference[phase - 1]):
                faults.append(f"scenario {s}, phase {phase}: expected {reference[phase - 1]}, got {maps}")
    return faults


def main(binary: str) -> int:
    """Runs every case and prints one line for each."""
    failures = cases = 0
    with tempfile.TemporaryDirectory(prefix="mcsq_scenario_phases.") as d:
        case.make(d, os.getcwd(), PRIMARIES, 7, SHIFT)
        rc, text, out = run(binary, d, "reference", ["Robustness_Mode False"])
        reference = list(doses(out).values())
        if rc != 0 or len(reference) != 2 or same(*reference):
            print(f"FAIL: the reference needs two different phases; rc={rc}, {reference}\n{text[-400:]}")
            return 1
        for k, (plan, lines) in enumerate(PLANS.items()):
            for selection in ("Random", "All", "ReducedSet"):
                for nominal in ("False", "True"):
                    cases += 1
                    settings = ["Robustness_Mode True", f"Scenario_selection {selection}", f"Simulate_nominal_plan {nominal}", *lines]
                    random = selection == "Random"
                    settings += [f"Num_Random_Scenarios {SCENARIOS}", f"Systematic_Range_Error {'0.0' if random else '0.001'}"]
                    rc, text, out = run(binary, d, f"{selection}{k}{nominal}", settings)
                    faults = [] if rc == 0 else [f"exit code {rc}"]
                    if rc == 0:
                        faults = (check_random if random else check_every_phase)(out, reference)
                    faults += [line for line in text.splitlines() if "Sanitizer" in line or "runtime error:" in line][:2]
                    print(f"{'FAIL' if faults else 'ok'}: {selection}, {plan}, nominal plan {nominal}")
                    print("".join(f"    {fault}\n" for fault in faults[:4]), end="")
                    failures += bool(faults)
    print(f"{failures} of {cases} cases failed" if failures else "PASS: the phases of robustness scenarios")
    return 1 if failures else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1])))
