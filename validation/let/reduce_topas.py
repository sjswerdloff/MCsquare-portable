"""reduce_topas.py RUN_DIR HISTORIES OUT.npz: reduces one TOPAS run of mk_topas_let.py to the profiles reduce_c.py makes.

ProtonLET is in MeV/mm/(g/cm3), which is keV/um at unit density. For each LET scorer K in letS, letN, letL:
  K_slab               TOPAS's own LET of the one-bin-per-mm slab, i.e. over the whole cross-section
  e_axis, K_le_axis    energy (MeV per history) and LET x energy in the four columns touching the axis; e_ring, K_le_ring in rings
"""
import sys
from pathlib import Path

import numpy as np
from reduce_c import RINGS, rings

d, n, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]


def rd(name, nxy):
    hdr = Path(f"{d}/{name}.binheader").read_text()
    assert f"X in {nxy} bin" in hdr and "Z in 350 bins" in hdr, hdr
    a = np.fromfile(f"{d}/{name}.bin", "<f8")
    assert a.size == nxy * nxy * 350, a.size
    return a.reshape(350, nxy, nxy)[::-1]  # [depth, y, x]


res = {"rings": np.array(RINGS)}
e = rd("edepFine", 100) / n
masks = rings(100, 50)
res["e_slab"] = rd("edepSlab", 1)[:, 0, 0] / n
res["e_axis"] = e[:, 49:51, 49:51].sum((1, 2))
res["e_ring"] = np.stack([e[:, m].sum(1) for m in masks], 1)
for k in ("letS", "letN", "letL"):
    le = rd(k + "Fine", 100) * e
    res[k + "_slab"] = rd(k + "Slab", 1)[:, 0, 0]
    res[k + "_le_axis"] = le[:, 49:51, 49:51].sum((1, 2))
    res[k + "_le_ring"] = np.stack([le[:, m].sum(1) for m in masks], 1)
np.savez(out, **res)
print(f"energy {res['e_slab'].sum():.4f} MeV per history; slab LET at 20.5 mm: " + ", ".join(f"{k} {res[k + '_slab'][20]:.4f}" for k in ("letS", "letN", "letL")))
