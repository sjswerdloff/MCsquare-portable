"""reduce.py RUN_DIR OUT.npz : reduce one run's Dose.raw to depth profiles, so the 20 to 43 MB grid need not be kept.

Geometry of validation/mcsquare_pencil_case.py: DimSize = NX NY NZ, x fastest on disk, beam along -y entering at the
y = NY face, axis on the shared corner of the four central lateral voxels. Depth bin k is the slab k to k+1 mm from the
entry face. Radius is from the axis to the voxel centre.

Saves: idd[NY] (dose summed over each depth slice), ring[NY] (the same over voxels with 20 <= r < 50 mm),
radial[NY // 10 + 1, 80] (dose in 1 mm rings, in 10 mm depth bands), total.
"""
import sys
from pathlib import Path

import numpy as np

RING_MM = (20.0, 50.0)


def main() -> int:
    run, out = Path(sys.argv[1]), Path(sys.argv[2])
    header = dict(line.split(" = ", 1) for line in (run / "Dose.mhd").read_text().splitlines() if " = " in line)
    nx, ny, nz = (int(v) for v in header["DimSize"].split())
    spacing = [float(v) for v in header["ElementSpacing"].split()]
    if spacing != [1.0, 1.0, 1.0] or header["ElementType"].strip() != "MET_FLOAT":
        raise SystemExit(f"{run}: expected 1 mm float voxels, got {spacing} {header['ElementType']}")
    raw = run / "Dose.raw"
    if raw.stat().st_size != 4 * nx * ny * nz:
        raise SystemExit(f"{raw}: size {raw.stat().st_size} does not match {nx} x {ny} x {nz}")
    dose = np.fromfile(raw, dtype="<f4").reshape(nz, ny, nx).astype(np.float64)
    if not np.all(np.isfinite(dose)) or dose.min() < 0 or dose.sum() <= 0:
        raise SystemExit(f"{raw}: non-finite, negative or empty dose")
    dose = dose[:, ::-1, :]  # depth ascending
    x = np.arange(nx) + 0.5 - nx / 2
    z = np.arange(nz) + 0.5 - nz / 2
    r = np.hypot(z[:, None], x[None, :])
    in_ring = (r >= RING_MM[0]) & (r < RING_MM[1])
    idd = dose.sum(axis=(0, 2))
    ring = (dose * in_ring[:, None, :]).sum(axis=(0, 2))
    r_bin = np.minimum(r.astype(int), 79)
    bands = ny // 10 + (1 if ny % 10 else 0)
    radial = np.zeros((bands, 80))
    for b in range(bands):
        slab = dose[:, 10 * b : 10 * (b + 1), :].sum(axis=1)
        radial[b] = np.bincount(r_bin.ravel(), weights=slab.ravel(), minlength=80)
    if not np.isclose(radial.sum(), idd.sum(), rtol=1e-12):
        raise SystemExit("radial and depth sums disagree")
    np.savez(out, idd=idd, ring=ring, radial=radial, total=dose.sum(), ring_voxels=int(in_ring.sum()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
