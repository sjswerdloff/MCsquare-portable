"""reduce_topas_gap.py RUN_DIR HISTORIES OUT.npz: reduces one run of mk_topas_gap.py to track length by region, depth and energy.

TOPAS writes Z slowest and the energy bin fastest (checked on a smoke run: only this order puts the entrance at one end).
Fluence x bin volume = track length in mm, here per history. Regions (first index of the *_reg arrays), as ../reduce_c.py:
  0      the four 1 mm columns that touch the axis
  1..5   rings with edges 0, 2, 5, 10, 20, 40 mm, columns placed by their centre
Saved: tlP_reg, tlS_reg [region, 10 mm slab, energy bin]   tlP_all, tlS_all, oc_all [1 mm depth, energy bin]
       e_reg [region, slab], e_all [depth]: energy deposited by everything, MeV      letL_all [depth]: TOPAS's own lookup LET
Energy bins: 0 is below 1 keV, 1..159 are the logarithmic bins, 160 is above the top edge. Depth index 0 is the entry face.
"""
import sys
from itertools import pairwise
from pathlib import Path

import numpy as np

RINGS = [0, 2, 5, 10, 20, 40]
NE = 161


def masks(nx):
    x = np.arange(nx) + 0.5 - nx / 2
    r = np.hypot(x[:, None], x[None, :])
    axis = np.zeros((nx, nx), bool)
    axis[nx // 2 - 1:nx // 2 + 1, nx // 2 - 1:nx // 2 + 1] = True
    return [axis] + [(r >= a) & (r < b) for a, b in pairwise(RINGS)]


def rd(d, name, shape, expect):
    hdr = Path(f"{d}/{name}.binheader").read_text()
    assert all(x in hdr for x in expect), hdr
    assert "not scored" not in hdr, hdr
    a = np.fromfile(f"{d}/{name}.bin", "<f8")
    assert a.size == np.prod(shape), (name, a.size)
    return a.reshape(shape)[::-1]  # depth from the entry face


if __name__ == "__main__":
    d, n, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    ebin = ["logarithmically in 159 bins from 0.001 MeV to 199.526 MeV", "pre-step energy"]
    grid, slab = ["X in 80 bins of 0.1 cm", "Z in 35 bins of 1 cm"], ["X in 1 bin  of 40 cm", "Z in 350 bins of 0.1 cm"]
    M = masks(80)
    res = {}
    for k in ("flP", "flS"):
        a = rd(d, k + "Grid", (35, 80, 80, NE), grid + ebin)
        res["tl" + k[2] + "_reg"] = np.stack([a[:, m].sum(1) for m in M]) * 10.0 / n       # column bin: 1 x 1 x 10 mm3
        res["tl" + k[2] + "_all"] = rd(d, k + "Slab", (350, NE), slab + ebin) * 160000.0 / n  # slab bin: 400 x 400 x 1 mm3
    res["oc_all"] = rd(d, "ocSSlab", (350, NE), slab + ebin) / n
    e = rd(d, "edepGrid", (35, 80, 80), grid)
    res["e_reg"] = np.stack([e[:, m].sum(1) for m in M]) / n
    res["e_all"] = rd(d, "edepSlab", (350,), slab) / n
    res["letL_all"] = rd(d, "letLSlab", (350,), slab)
    np.savez(out, **res)
    print(f"energy {res['e_all'].sum():.4f} MeV per history; primary track length {res['tlP_all'].sum():.2f} mm, secondary {res['tlS_all'].sum():.3f} mm;"
          f" secondary protons made {res['oc_all'].sum():.4f}; lookup LET at 20.5 mm {res['letL_all'][20]:.4f}")
