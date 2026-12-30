"""make_cases.py OUT_DIR : the three 200 MeV cases of validation/copper_elastic. Run with validation/ on PYTHONPATH.

Each case is a CT of 160 x NY x 160 voxels of 1 mm (x lateral, y depth, z lateral; the beam enters at the y = NY face
and travels to -y; NY is 220, or 300 for the edge case, whose open side needs the full range of 259 mm), one pencil of sigma 3 mm on the axis, no energy spread. HU 0 is water, HU 3000 is brass (the
scanner files next to this script map it to material 78 at 8.4 g/cm3).
  slab   brass over the first 20 mm of depth, water behind
  edge   brass over the first 60 mm of depth (more than the range) on the side x < axis only: half the pencil is blocked
  water  no brass: the control that must be byte-identical with and without the fix
"""
import os
import sys

import mcsquare_pencil_case as pc
import numpy as np

NX, NZ, ENERGY, BRASS_HU = 160, 160, 200.0, 3000.0
DEPTH = {"slab": 220, "edge": 300, "water": 220}


def main() -> None:
    out = sys.argv[1]
    for name in ("slab", "edge", "water"):
        d = os.path.join(out, name)
        NY = DEPTH[name]
        os.makedirs(d, exist_ok=True)
        os.chdir(d)
        pc.validate(ENERGY, NX, NY, NZ, float(NY), 1.0)
        pc.write_ct(NX, NY, NZ)
        pc.write_bdl(ENERGY, 1.0)
        pc.write_plan(ENERGY, (NX / 2, float(NY), NZ / 2))
        ct = np.zeros((NZ, NY, NX), dtype=np.float32)  # x fastest on disk
        if name == "slab":
            ct[:, NY - 20 :, :] = BRASS_HU
        elif name == "edge":
            ct[:, NY - 60 :, : NX // 2] = BRASS_HU
        ct.tofile("water.raw")


if __name__ == "__main__":
    main()
