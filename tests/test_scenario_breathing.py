"""Regression test for issues #163, #200 and #202: the breathing of robustness scenarios.

    test_scenario_breathing.py BINARY     Run it from the repository root. Exit 0: pass. Standard library only.

With Dynamic_delivery, the breathing period decides in which phase each spot is delivered.
- Scenario_selection Random varies the period by the period errors, and only by them. The systematic error is drawn once
  for each scenario, the random error once for each fraction. An amplitude error must leave the period alone.
- Scenario_selection All and ReducedSet use the nominal period. They must also do so without the nominal plan: they had
  no period at all then, and every dose map was empty.
- A large period error must not give a period near zero or below it: such a scenario lost part of its dose. The engine
  draws again below a fifth of the nominal period.

The periods and amplitudes are read from Robustness_scenarios.txt, which prints the values that the simulation uses.
The case is the one of test_let_phases.py with zero fields, and 4 spots delivered over one breathing period.
"""

import os
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_let_phases as case

PERIOD = 10.0  # s, printed with one decimal
SCENARIOS, FRACTIONS = 4, 2
MANY = 40  # scenarios with large errors: about 30 % of the periods first drawn are below a fifth of the nominal one
RANDOM = ["Scenario_selection Random", f"Num_Random_Scenarios {SCENARIOS}", "Simulate_nominal_plan False", "Systematic_Range_Error 0.0"]
# The engine varies the amplitude only when it makes the phases from the reference image.
FROM_REFERENCE = ["Create_4DCT_from_Ref True"]


def run(binary: str, d: str, name: str, lines: list[str], seed: int = 7) -> tuple[int, str, str]:
    """Runs one case in the folder `d`; returns the exit code, everything printed and the output folder."""
    out = os.path.join(d, name)
    os.makedirs(out)
    config = [
        "Num_Threads 1", f"RNG_Seed {seed}", "Num_Primaries 2000", f"CT_File {d}/4DCT/CT_1.mhd",
        f"HU_Density_Conversion_File {d}/HU_Density.txt", f"HU_Material_Conversion_File {d}/HU_Material.txt",
        f"BDL_Machine_Parameter_File {os.getcwd()}/BDL/BDL_default_DN.txt", f"BDL_Plan_File {d}/plan_spots.txt",
        f"Output_Directory {out}", "Dose_MHD_Output True", "Compute_stat_uncertainty False",
        "Simulate_Nuclear_Interactions False", "4D_Mode True", "Field_type Velocity", "4D_Dose_Accumulation True",
        "Robustness_Mode True", "Dynamic_delivery True", f"Breathing_period {PERIOD}",
        "Systematic_Setup_Error 0.0 0.0 0.0 #", "Random_Setup_Error 0.0 0.0 0.0 #", *lines,
    ]  # fmt: skip
    with open(os.path.join(d, f"config_{name}.txt"), "w") as f:
        f.write("\n".join(config) + "\n")
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(os.getcwd(), "Materials"))
    r = subprocess.run([binary, f"config_{name}.txt"], cwd=d, env=env, capture_output=True, text=True, check=False)
    return r.returncode, r.stdout + r.stderr, out


def errors(systematic_period: float, random_period: float, systematic_amplitude: float, random_amplitude: float) -> list[str]:
    """The config lines for the four breathing errors, in %."""
    return [
        f"Systematic_Period_Error {systematic_period}", f"Random_Period_Error {random_period}",
        f"Systematic_Amplitude_Error {systematic_amplitude}", f"Random_Amplitude_Error {random_amplitude}",
    ]  # fmt: skip


def values(out: str, what: str, scenarios: int = SCENARIOS) -> list[list[float]]:
    """A quantity from Robustness_scenarios.txt: for each scenario, its value in each fraction."""
    log = case.read_text(os.path.join(out, "Robustness_scenarios.txt"))
    found = [float(v) for v in re.findall(rf"Scenario \(\d+/\d+\):.*{what}\(([-\d.]+) ", log)]
    assert len(found) == scenarios * FRACTIONS, (what, found)
    return [found[k : k + FRACTIONS] for k in range(0, len(found), FRACTIONS)]


def pattern(rows: list[list[float]], nominal: float) -> str:
    """How a quantity varies: 'nominal', 'by scenario' (the same in each fraction) or 'by fraction'."""
    if all(v == nominal for row in rows for v in row):
        return "nominal"
    if all(v == row[0] for row in rows for v in row) and len({row[0] for row in rows}) > 1:
        return "by scenario"
    return "by fraction" if sum(len(set(row)) > 1 for row in rows) > 1 else "unclear"


def totals(out: str) -> list[float]:
    """The total of the dose map of each scenario."""
    names = [f for f in sorted(os.listdir(out)) if f.startswith("Dose_Scenario") and f.endswith(".raw")]
    return [sum(case.read_raw(os.path.join(out, f))) for f in names]


def main(binary: str) -> int:
    """Runs every case and prints one line for each."""
    failures = cases = 0

    def report(name: str, ok: bool, detail: str, text: str) -> None:
        nonlocal failures, cases
        reports = [line for line in text.splitlines() if "Sanitizer" in line or "runtime error:" in line]
        cases += 1
        failures += not ok or bool(reports)
        print(f"{'ok' if ok and not reports else 'FAIL'}: {name}: {detail}")
        print("".join(f"    {line[:200]}\n" for line in reports[:3]), end="")

    with tempfile.TemporaryDirectory(prefix="mcsq_scenario_breathing.") as d:
        case.make(d, os.getcwd(), 2000, 7)
        plan = case.read_text(os.path.join(d, "plan.txt"))
        spots = "".join(f"0.0 0.0 0.25 {int(k * PERIOD * 250)}\n" for k in range(4))  # time in ms
        for old, new in (
            ("#NumberOfFractions\n1\n", f"#NumberOfFractions\n{FRACTIONS}\n"),
            ("####NbOfScannedSpots\n1\n", "####NbOfScannedSpots\n4\n"),
            ("0.000000 0.000000 1.000000\n", spots),
        ):
            assert plan.count(old) == 1, old
            plan = plan.replace(old, new)
        with open(os.path.join(d, "plan_spots.txt"), "w") as f:
            f.write(plan)

        # name: (the four errors, how the period must vary, how the amplitude must vary)
        for k, (name, (error, period, amplitude)) in enumerate(
            {
                "no breathing errors": ((0, 0, 0, 0), "nominal", "nominal"),
                "systematic period error": ((20, 0, 0, 0), "by scenario", "nominal"),
                "random period error": ((0, 20, 0, 0), "by fraction", "nominal"),
                "systematic amplitude error": ((0, 0, 20, 0), "nominal", "by scenario"),
                "random amplitude error": ((0, 0, 0, 20), "nominal", "by fraction"),
            }.items()
        ):
            rc, text, out = run(binary, d, f"random{k}", RANDOM + FROM_REFERENCE + errors(*error))
            if rc != 0:
                report(name, False, f"exit code {rc}: {text[-200:].strip()}", text)
                continue
            periods, amplitudes = values(out, "Motion_period"), values(out, "Motion_amplitude")
            got = pattern(periods, PERIOD), pattern(amplitudes, 100.0)
            detail = f"period {got[0]} (expected {period}), amplitude {got[1]} (expected {amplitude}); periods {periods}"
            report(name, got == (period, amplitude), detail, text)

        # The sum of both errors is too low only when neither is on its own. With one seed that may not happen (issue #216).
        both = [("systematic and random", (150, 150, 0, 0), seed) for seed in (8, 9, 10, 11)]
        for name, error, seed in [("systematic", (150, 0, 0, 0), 7), ("random", (0, 150, 0, 0), 7), *both]:
            lines = [line.replace(str(SCENARIOS), str(MANY)) if "Num_Random" in line else line for line in RANDOM]
            rc, text, out = run(binary, d, f"large{name.replace(' ', '')}{seed}", lines + errors(*error), seed)
            periods = [v for row in values(out, "Motion_period", MANY) for v in row] if rc == 0 else [0.0]
            doses = totals(out) if rc == 0 else [0.0]
            middle = sorted(doses)[len(doses) // 2]
            ok = min(periods) >= PERIOD / 5 and len(doses) == MANY and all(abs(v / middle - 1) < 0.1 for v in doses)
            detail = f"shortest period {min(periods)} s, total doses from {min(doses):.3e} to {max(doses):.3e}"
            report(f"large {name} period error", ok, detail, text)

        for selection in ("All", "ReducedSet"):
            doses = {}
            for nominal in ("True", "False"):
                lines = [f"Scenario_selection {selection}", f"Simulate_nominal_plan {nominal}", "Systematic_Range_Error 0.001"]
                lines += errors(0, 0, 0, 0)
                rc, text, out = run(binary, d, f"{selection}{nominal}", lines)
                doses[nominal] = totals(out) if rc == 0 else []
            ok = len(doses["True"]) == len(doses["False"]) == 2
            ok = ok and all(a > 0 and abs(b / a - 1) < 0.1 for a, b in zip(doses["True"], doses["False"], strict=True))
            shown = " and ".join(str([f"{v:.3e}" for v in doses[n]]) for n in ("True", "False"))
            report(f"{selection} with and without the nominal plan", ok, f"total doses {shown}", text)
    print(f"{failures} of {cases} cases failed" if failures else "PASS: the breathing of robustness scenarios")
    return 1 if failures else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1])))
