"""Regression test for issue #150: beamlets and beams that would be summed over fractions through invalid pointers are refused.

    test_beamlet_fractions.py BINARY     Run it from the repository root. Exit 0: pass. Standard library only.

Fractions are simulated one by one, and summed, only in the robustness mode with Scenario_selection Random. One fraction is
one pass over all beamlets or beams, but the sums are kept either in local variables of that pass (Beamlet_Parallelization
True) or in one buffer for all of them. So with more than one fraction the engine must refuse, before it simulates anything:
- beamlets in parallel, even for a single spot;
- beamlets one by one, with more than one spot;
- the dose of each beam (Export_Beam_dose), with more than one field.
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
BEAMS = ["Export_Beam_dose True"]
BY_PHASE = ["4D_Mode True", "Field_type Displacement", "4D_Dose_Accumulation False"]
# name: (config lines, spots in each field, fractions, fields)
REFUSED = {
    "parallel, 1 spot, 2 fractions": (RANDOM + PARALLEL, 1, 2, 1),
    "parallel, 2 spots, 2 fractions": (RANDOM + PARALLEL, 2, 2, 1),
    "one by one, 2 spots, 2 fractions": (RANDOM + SERIAL, 2, 2, 1),
    "parallel, 2 spots, 2 fractions, 4D accumulated": (RANDOM + PARALLEL + ACCUMULATED, 2, 2, 1),
    "one by one, 2 spots, 2 fractions, 4D accumulated": (RANDOM + SERIAL + ACCUMULATED, 2, 2, 1),
    "parallel, 2 spots, 2 fractions, 4D by phase": (RANDOM + PARALLEL + BY_PHASE, 2, 2, 1),
    "each beam, 2 fields, 2 fractions": (RANDOM + BEAMS, 1, 2, 2),
    "each beam, 2 fields, 2 fractions, 4D accumulated": (RANDOM + BEAMS + ACCUMULATED, 1, 2, 2),
    "each beam, 2 fields, 2 fractions, 4D one phase a scenario": (RANDOM + BEAMS + BY_PHASE, 1, 2, 2),
    "each beam is set too, one by one, 2 spots, 2 fractions": (RANDOM + BEAMS + SERIAL, 2, 2, 1),
}
ACCEPTED = {
    "one by one, 1 spot, 2 fractions": (RANDOM + SERIAL, 1, 2, 1),
    "parallel, 2 spots, 1 fraction": (RANDOM + PARALLEL, 2, 1, 1),
    "one by one, 2 spots, 1 fraction": (RANDOM + SERIAL, 2, 1, 1),
    "no beamlets, 2 spots, 2 fractions": (RANDOM, 2, 2, 1),
    "Beamlet_Parallelization without Beamlet_Mode, 2 fractions": ([*RANDOM, "Beamlet_Parallelization True"], 2, 2, 1),
    "reduced set of scenarios, parallel, 2 spots, 2 fractions": (REDUCED + PARALLEL, 2, 2, 1),
    "no robustness (Random is set but not used), parallel, 2 spots, 2 fractions": (["Scenario_selection Random", *PARALLEL], 2, 2, 1),
    "no robustness, 4D accumulated, parallel, 2 spots, 2 fractions": (PARALLEL + ACCUMULATED, 2, 2, 1),
    "each beam, 1 field, 2 fractions": (RANDOM + BEAMS, 2, 2, 1),
    "each beam, 1 field, 2 fractions, 4D accumulated": (RANDOM + BEAMS + ACCUMULATED, 2, 2, 1),
    "each beam, 1 field, 2 fractions, 4D one phase a scenario": (RANDOM + BEAMS + BY_PHASE, 2, 2, 1),
    "each beam, 2 fields, 1 fraction": (RANDOM + BEAMS, 1, 1, 2),
    "each beam, 2 fields, 1 fraction, 4D accumulated": (RANDOM + BEAMS + ACCUMULATED, 1, 1, 2),
    "whole plan, 2 fields, 2 fractions": (RANDOM, 1, 2, 2),
    "whole plan, 2 fields, 2 fractions, 4D accumulated": (RANDOM + ACCUMULATED, 1, 2, 2),
    "whole plan, 2 fields, 2 fractions, 4D accumulated, interplay": ([*RANDOM, *ACCUMULATED, "Dynamic_delivery True"], 2, 2, 2),
    "whole plan, 2 fields, 2 fractions, 4D one phase a scenario": (RANDOM + BY_PHASE, 1, 2, 2),
    "reduced set of scenarios, each beam, 2 fields, 2 fractions": (REDUCED + BEAMS, 1, 2, 2),
    "all scenarios, each beam, 2 fields, 2 fractions": (["Robustness_Mode True", "Scenario_selection All", *BEAMS], 1, 2, 2),
    "no robustness (Random is set but not used), each beam, 2 fields, 2 fractions": (["Scenario_selection Random", *BEAMS], 1, 2, 2),
    "each beam is set but not used, one by one, 1 spot, 2 fractions": (RANDOM + BEAMS + SERIAL, 1, 2, 1),
    "each beam is set but not used, parallel, 2 fields, 1 fraction": (RANDOM + BEAMS + PARALLEL, 1, 1, 2),
}  # fmt: skip


def run(binary: str, d: str, name: str, lines: list[str], spots: int, fractions: int, fields: int) -> tuple[int, str, list[str]]:
    """Runs one case in the folder `d`; returns the exit code, everything printed and the output files."""
    out = os.path.join(d, name)
    os.makedirs(out)
    plan = case.read_text(os.path.join(d, "plan.txt"))
    for old, new in (
        ("#NumberOfFractions\n1\n", f"#NumberOfFractions\n{fractions}\n"),
        ("####NbOfScannedSpots\n1\n", f"####NbOfScannedSpots\n{spots}\n"),
        ("0.000000 0.000000 1.000000\n", "".join(f"{10 * s}.0 0.0 {1 / spots} {3500 * s}\n" for s in range(spots))),  # time in ms
    ):
        assert plan.count(old) == 1, old
        plan = plan.replace(old, new)
    # More fields: the same field again, from another gantry angle.
    start = plan.index("#FIELD-DESCRIPTION")
    field = plan[start:]
    assert field.count("###GantryAngle\n0.000000") == 1 and plan.count("##NumberOfFields\n1\n###FieldsID\n1\n") == 1
    plan = plan[:start].replace(
        "##NumberOfFields\n1\n###FieldsID\n1\n",
        f"##NumberOfFields\n{fields}\n" + "".join(f"###FieldsID\n{k + 1}\n" for k in range(fields)),
    ).replace("#TotalMetersetWeightOfAllFields\n1.000000", f"#TotalMetersetWeightOfAllFields\n{fields}.000000")
    for k in range(fields):
        plan += field.replace("###FieldID\n1\n", f"###FieldID\n{k + 1}\n").replace("GantryAngle\n0.0", f"GantryAngle\n{k * 5}.0")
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
        for k, (name, (lines, spots, fractions, fields)) in enumerate((REFUSED | ACCEPTED).items()):
            rc, text, files = run(binary, d, f"case{k}", lines, spots, fractions, fields)
            if name in REFUSED:
                # "Initialization time" is printed when the simulation starts.
                setting = "Beamlet_Mode" if "Beamlet_Mode True" in lines else "Export_Beam_dose"
                ok = rc == 1 and f"Error: {setting} cannot be used" in text and f"Set {setting} to False" in text
                ok = ok and "Initialization time" not in text and not files
                expected = "refused before the simulation"
            else:
                doses = [f for f in files if f.startswith("Dose") and f.endswith(".raw")]
                each_beam = "Export_Beam_dose True" in lines and "Beamlet_Mode True" not in lines
                expected_files = fields if each_beam else spots * fields if "Beamlet_Mode True" in lines else 1
                ok = rc == 0 and len(doses) >= expected_files and "Error" not in text
                expected = "run"
            # With a sanitizer build (tests/test_engine_memory_modes.sh): a report fails the case. The exit code can't tell,
            # because a refusal and a report both end with 1.
            reports = [line for line in text.splitlines() if "Sanitizer" in line or "runtime error:" in line]
            ok = ok and not reports
            print(f"{'ok' if ok else 'FAIL'}: {name}: expected to be {expected}; rc={rc}, {len(files)} files written")
            if not ok:
                found = [line for line in text.splitlines() if "ERROR: " in line or "Error" in line or line.startswith("    #0")]
                print("\n".join(["    " + line[:200] for line in (reports + found)[:4]]))
            failures += not ok
    print(f"{failures} of {len(REFUSED) + len(ACCEPTED)} cases failed" if failures else "PASS: beamlets and beams with fractions")
    return 1 if failures else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1])))
