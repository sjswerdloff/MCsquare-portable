"""reduce_c.py WORK_DIR CASE OUT.npz: reduces one C run (Dose.raw in eV/g per primary, LET.raw in keV/um) to depth profiles.

Refuses output older than the config beside it. Saved, each against depth in mm bins (index 0 is the entry face):
  e_axis, le_axis      energy (MeV per primary) and LET x energy in the four voxel columns that touch the beam axis
  e_ring, le_ring      the same in rings around the axis, edges RINGS mm, voxels placed by their centre
  e_all, le_all        the same over the whole cross-section
The LET of a region is le / e: the engine's voxel LET averaged with the voxel's energy (dose x density) as weight.
"""
import os
import sys
from itertools import pairwise

import numpy as np

RINGS = [0, 2, 5, 10, 20, 40]
RHO = {-1000: 0.0012, -700: 0.26, 0: 1.0, 1500: 1.85}


def rings(nx, half):
    x = np.arange(nx) + 0.5 - half
    r = np.hypot(x[:, None], x[None, :])
    return [(r >= a) & (r < b) for a, b in pairwise(RINGS)]


if __name__ == "__main__":
    work, case, out = sys.argv[1:4]
    for f in ("Dose.raw", "LET.raw"):
        assert os.path.getmtime(f"{work}/{f}") >= os.path.getmtime(f"{work}/config.txt"), f"{f} is older than the config"
    rd = lambda f: np.fromfile(f, "<f4").reshape(400, 350, 400)[:, ::-1, :].transpose(1, 0, 2)  # [depth, z, x]
    hu = rd(f"{case}/CT.raw")[:, 0, 0]
    rho = np.array([RHO[int(h)] for h in hu])
    e = rd(f"{work}/Dose.raw").astype(float) * rho[:, None, None] * 1e-9  # eV/g x g/mm3-voxel -> MeV per primary
    le = rd(f"{work}/LET.raw").astype(float) * e
    assert np.isfinite(le).all()
    res = {"rho": rho, "rings": np.array(RINGS), "e_all": e.sum((1, 2)), "le_all": le.sum((1, 2)),
           "e_axis": e[:, 199:201, 199:201].sum((1, 2)), "le_axis": le[:, 199:201, 199:201].sum((1, 2))}
    masks = rings(400, 200)
    res["e_ring"] = np.stack([e[:, m].sum(1) for m in masks], 1)
    res["le_ring"] = np.stack([le[:, m].sum(1) for m in masks], 1)
    np.savez(out, **res)
    print(f"energy {res['e_all'].sum():.4f} MeV per primary; LET over the cross-section at 20.5 mm {res['le_all'][20] / res['e_all'][20]:.4f} keV/um")
