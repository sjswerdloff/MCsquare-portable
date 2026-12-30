"""reduce.py RUN_DIR OUT.npz : reduce one run's Dose.raw (26 MB) to depth profiles.

Geometry of make_cases.py: DimSize = NX NY NZ, x fastest on disk, beam along -y entering at the y = NY face, axis on
the shared corner of the four central lateral voxels. Depth bin k is the slab k to k+1 mm from the entry face. In the
edge case the brass is on the side of x index below NX / 2 ("blocked"); the other side is "open".

Saves, each as dose summed over a depth slice, [NY]: all (every voxel), open, blocked, ring (20 <= r < 50 mm from the
axis, every voxel), ring_open (the same on the open side only).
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
    open_side = np.broadcast_to(x[None, :] > 0, r.shape)

    def over(mask: np.ndarray) -> np.ndarray:
        return (dose * mask[:, None, :]).sum(axis=(0, 2))

    profiles = {"all": dose.sum(axis=(0, 2)), "open": over(open_side), "blocked": over(~open_side), "ring": over(in_ring),
                "ring_open": over(in_ring & open_side)}
    if not np.isclose(profiles["open"].sum() + profiles["blocked"].sum(), profiles["all"].sum(), rtol=1e-12):
        raise SystemExit("open and blocked sides do not add up")
    np.savez(out, **profiles)
    return 0


if __name__ == "__main__":
    sys.exit(main())
