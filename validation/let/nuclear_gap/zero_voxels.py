"""zero_voxels.py LET_DIR: in the earlier TOPAS runs (../mk_topas_let.py, nuclear on, 0.01 mm), the region LET of ../REPORT.md was
the voxel LET (lookup) averaged with the voxel energy as weight. A voxel with energy but no proton step has LET 0 and still
counts. Prints, per region and seed-mean: that average, the share of the energy in such voxels, and the average without them."""
import sys
from itertools import pairwise

import numpy as np

D = sys.argv[1]
RINGS = [0, 2, 5, 10, 20, 40]
x = np.arange(100) + 0.5 - 50
r = np.hypot(x[:, None], x[None, :])
masks = {"axis": (np.abs(x[:, None]) < 1) & (np.abs(x[None, :]) < 1)}
masks.update({f"ring {a}-{b} mm": (r >= a) & (r < b) for a, b in pairwise(RINGS)})
rd = lambda s, k: np.fromfile(f"{D}/topas/water_nuc1_s{s}_step0.01/{k}Fine.bin", "<f8").reshape(350, 100, 100)[::-1]
print("| region | depth | as in the report | energy in voxels with LET 0 | without those voxels |\n|---|---|---|---|---|")
for reg, d in (("axis", 20), ("ring 10-20 mm", 100), ("ring 20-40 mm", 140)):
    rows = []
    for s in (1, 2, 3, 4):
        e, let = rd(s, "edep")[d][masks[reg]], rd(s, "letL")[d][masks[reg]]
        z = let == 0
        rows.append(((let * e).sum() / e.sum(), e[z].sum() / e.sum(), (let * e)[~z].sum() / e[~z].sum()))
    m, se = np.mean(rows, 0), np.std(rows, 0, ddof=1) / 2
    print(f"| {reg} | {d}.5 mm | " + " | ".join(f"{a:.3f}({b * 1000:.0f})" for a, b in zip(m, se)) + " |")
