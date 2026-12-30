"""Regression test for issue #198: Scenario_selection All simulates the setup errors that were asked for.

    test_scenario_setup.py BINARY     Run it from the repository root. Exit 0: pass. Standard library only.

For every combination of directions with a setup error (x, y, z), All must simulate each direction at minus, zero and plus
its error, in every combination, once, and leave out the one with no error at all. It used to skip y when the error of z
was zero, and z when the error of y was zero, and simulated copies without a shift instead.
The shifts are read from Robustness_scenarios.txt, which prints the values that the simulation uses.
"""

import itertools
import os
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_let_phases as case

ERRORS = (0.2, 0.3, 0.5)  # cm, different in each direction so that a mix-up shows


def shifts(binary: str, d: str, name: str, errors: tuple[float, ...]) -> tuple[int, str, list[tuple[float, ...]]]:
    """Runs All with these setup errors; returns the exit code, everything printed and the shift of each scenario in mm."""
    out = os.path.join(d, name)
    os.makedirs(out)
    config = [
        "Num_Threads 1", "RNG_Seed 7", "Num_Primaries 10", f"CT_File {d}/4DCT/CT_1.mhd",
        f"HU_Density_Conversion_File {d}/HU_Density.txt", f"HU_Material_Conversion_File {d}/HU_Material.txt",
        f"BDL_Machine_Parameter_File {os.getcwd()}/BDL/BDL_default_DN.txt", f"BDL_Plan_File {d}/plan.txt",
        f"Output_Directory {out}", "Dose_MHD_Output True", "Compute_stat_uncertainty False", "Robustness_Mode True",
        "Scenario_selection All", "Simulate_nominal_plan False", "Systematic_Range_Error 0.0",
        "Random_Setup_Error 0.0 0.0 0.0 #", f"Systematic_Setup_Error {errors[0]} {errors[1]} {errors[2]} #",
    ]  # fmt: skip
    with open(os.path.join(d, f"config_{name}.txt"), "w") as f:
        f.write("\n".join(config) + "\n")
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(os.getcwd(), "Materials"))
    r = subprocess.run([binary, f"config_{name}.txt"], cwd=d, env=env, capture_output=True, text=True, check=False)
    log = case.read_text(os.path.join(out, "Robustness_scenarios.txt")) if r.returncode == 0 else ""
    found = re.findall(r"Scenario \(\d+/\d+\): Systematic_Setup\((\S+) (\S+) (\S+) mm\)", log)
    return r.returncode, r.stdout + r.stderr, [tuple(float(v) for v in row) for row in found]


def expected(errors: tuple[float, ...]) -> list[tuple[float, ...]]:
    """The shifts in mm. With errors in several directions they lie on a sphere: each is divided by the length of its signs."""
    signs = itertools.product(*[(-1, 0, 1) if e > 0 else (0,) for e in errors])
    return [tuple(10 * e * s / sum(v * v for v in row) ** 0.5 for e, s in zip(errors, row, strict=True)) for row in signs if any(row)]


def main(binary: str) -> int:
    """Runs every combination of directions and prints one line for each."""
    failures = cases = 0
    with tempfile.TemporaryDirectory(prefix="mcsq_scenario_setup.") as d:
        case.make(d, os.getcwd(), 10, 7)
        for used in itertools.product((False, True), repeat=3):
            if not any(used):
                continue
            cases += 1
            name = "".join(axis for axis, on in zip("xyz", used, strict=True) if on)
            errors = tuple(e if on else 0.0 for e, on in zip(ERRORS, used, strict=True))
            rc, text, found = shifts(binary, d, name, errors)
            wanted = sorted(expected(errors))
            ok = rc == 0 and len(found) == len(wanted)
            ok = ok and all(abs(a - b) < 0.002 for p, q in zip(sorted(found), wanted, strict=True) for a, b in zip(p, q, strict=True))
            reports = [line for line in text.splitlines() if "Sanitizer" in line or "runtime error:" in line]
            ok = ok and not reports
            print(f"{'ok' if ok else 'FAIL'}: setup error in {name}: {len(found)} scenarios, expected {len(wanted)}; rc={rc}")
            if not ok:
                print("\n".join(["    " + line[:200] for line in reports[:3]] + [f"    simulated {sorted(found)[:4]}", f"    expected  {wanted[:4]}"]))
            failures += not ok
    print(f"{failures} of {cases} cases failed" if failures else "PASS: the setup errors of Scenario_selection All")
    return 1 if failures else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1])))
