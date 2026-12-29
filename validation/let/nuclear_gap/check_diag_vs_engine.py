"""check_diag_vs_engine.py STUDY_DIR SEED: the diagnostic tally's numerator / denominator against the LET the engine itself wrote.

Nuclear off, where a voxel's energy is proton energy only, so LET.raw averaged with Dose.raw as weight over a region is the
region's numerator / denominator. Uses c/work_off_sSEED_engine_diag (LET.raw, Dose.raw) and c/off_sSEED.bin of the same run.
Prints both for the whole cross-section and the four axis columns at several depths; exit 1 if any pair differs by more than 2e-4 (float32 files).
"""
import sys

import numpy as np

d, seed = sys.argv[1], sys.argv[2]
NE = 161
rd = lambda f: np.fromfile(f"{d}/c/work_off_s{seed}_engine_diag/{f}", "<f4").reshape(400, 350, 400)[:, ::-1, :].transpose(1, 0, 2).astype(float)  # [depth, z, x]
dose, let = rd("Dose.raw"), rd("LET.raw")
a = np.fromfile(f"{d}/c/off_s{seed}.bin")
num, den = a[7 * 350 * NE:].reshape(2, 7, 350)
bad = 0
for depth in (5, 20, 100, 145, 155, 157, 158, 160):
    for name, reg, sl in (("whole cross-section", 6, (slice(None), slice(None))), ("axis", 0, (slice(199, 201), slice(199, 201)))):
        w = dose[depth][sl]
        engine = (let[depth][sl] * w).sum() / w.sum()
        tally = num[reg, depth] / den[reg, depth] / 10
        bad += abs(engine / tally - 1) > 2e-4
        print(f"{depth}.5 mm {name}: engine files {engine:.5f}, tally {tally:.5f}, ratio {engine / tally:.6f}")
sys.exit(1 if bad else 0)
