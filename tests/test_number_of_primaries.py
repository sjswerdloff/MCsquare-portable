"""Regression test for issue #145: several threads simulate exactly the number of primaries asked for.

    test_number_of_primaries.py BINARY     Run it from the repository root. Exit 0: pass. Standard library only.

A thread tested the shared count of primaries, and then added its group of 8 or 16 to it. Between the two, other threads
could pass the same test, and each of them simulated the last group. How often depends on the timing, so the test makes it
likely: 10 batches of one group each, where all threads want the same group at the same moment. Before the fix 50 of 60 such
runs simulated too many, up to 240 instead of 160 (8 threads, macOS arm64).

The number that the engine reports is not enough: if it were not the number simulated, the dose would be scaled wrongly, and
the report would look right. So the Energy map is summed too. Nuclear interactions are off, and the water is deeper than the
range, so it must hold the energy of the beam, 150 MeV per primary. One group too many in one batch of ten gives 165 MeV.

One thread can't show the fault. It is the control: it must give the same number.
"""

import array
import math
import os
import re
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_let_phases as case

BATCHES = 10  # MIN_NUM_BATCH
GROUPS = (8, 16)  # VLENGTH, which depends on the processor
RUNS = 20
# Primaries asked for, threads, runs. 161 is not a whole number of batches or groups: 16 in each batch.
CASES = [(160, 1, 1), (160, 8, RUNS), (161, 8, RUNS), (1000, 8, 5)]


BEAM_MEV, LIMIT_MEV = 150.0, 10.0


def simulated(binary: str, root: str, primaries: int, threads: int) -> tuple[int, float]:
    """Runs the engine. Returns the number of primaries that it reports, and the energy in the grid in MeV per primary."""
    out = tempfile.mkdtemp(prefix="out_", dir=root)
    config = [
        f"Num_Threads {threads}", "RNG_Seed 7", f"Num_Primaries {primaries}", f"CT_File {root}/4DCT/CT_1.mhd", f"Output_Directory {out}",
        f"HU_Density_Conversion_File {root}/HU_Density.txt", f"HU_Material_Conversion_File {root}/HU_Material.txt",
        f"BDL_Machine_Parameter_File {os.getcwd()}/BDL/BDL_default_DN.txt", f"BDL_Plan_File {root}/plan.txt",
        "Compute_stat_uncertainty True", "Stat_uncertainty 0.0", "Simulate_Nuclear_Interactions False",
        "Energy_MHD_Output True",
    ]  # fmt: skip
    path = os.path.join(out, "config.txt")
    with open(path, "w") as f:
        f.write("\n".join(config) + "\n")
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(os.getcwd(), "Materials"))
    r = subprocess.run([binary, path], cwd=root, env=env, capture_output=True, text=True, check=False, timeout=120)
    found = re.search(r"Nbr primaries simulated: (\d+)", r.stdout)
    if r.returncode != 0 or found is None:
        sys.exit(f"FAIL: the engine did not finish (exit code {r.returncode})\n{(r.stdout + r.stderr)[-2000:]}")
    energy = array.array("f")
    with open(os.path.join(out, "Energy.raw"), "rb") as f:
        energy.frombytes(f.read())
    return int(found.group(1)), math.fsum(energy) / 1e6


def main(binary: str) -> int:
    """Runs every case and prints one line for each."""
    failures = 0
    with tempfile.TemporaryDirectory(prefix="mcsq_primaries.") as root:
        case.make(root, os.getcwd(), 500, 7)
        for primaries, threads, runs in CASES:
            results = [simulated(binary, root, primaries, threads) for _ in range(runs)]
            got, energies = [n for n, _ in results], [mev for _, mev in results]
            each = primaries // BATCHES
            expected = {BATCHES * -(-each // group) * group for group in GROUPS}
            ok = len(set(got)) == 1 and got[0] in expected and all(abs(mev - BEAM_MEV) < LIMIT_MEV for mev in energies)
            failures += not ok
            print(f"{'ok' if ok else 'FAIL'}: {primaries} asked, {threads} threads, {runs} runs: simulated {sorted(set(got))}, {min(energies):.1f} to {max(energies):.1f} MeV each")
    print("FAILED" if failures else f"PASS: number of primaries, {len(CASES)} cases")
    return 1 if failures else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1])))
