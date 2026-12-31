"""Energy 20 to 50 mm from the axis of an ideal pencil beam of 150 MeV, for issue #183. Writes ring.csv, ring_by_depth.csv.

    uv run --no-project --with numpy --with scipy python run_ring.py WORK_FOLDER [read]

With "read", no engine is started: finished runs are read, and a missing one is named and left out (column seeds).

Setups water and ti (water_engine.py), both builds, four seeds of 2 million protons, nuclear interactions on.
Phantom 18 cm long (the range is 15.8 cm in water), 12.7 cm wide, pixels of 0.984 mm, depth voxels of 2 mm.
A pixel counts for the part of its area that lies in the ring (10 x 10 points in each pixel).
The engine writes eV per primary proton; the tables are in MeV per proton. Errors are standard errors over the seeds.

Control "wide": the same runs of the unchanged engine in a phantom twice as wide (257 pixels, 25.3 cm), kept in
WORK_FOLDER/wide257. If particles that leave the 12.7 cm phantom mattered for the ring, the wide phantom would give more.
"""

import csv
import os
import sys

import numpy as np
import water_engine
from water_engine import DY, FIELD_BAND, HERE, Run, run_engine

SEEDS = (1, 2, 3, 4)
DEPTH_VOXELS = 90
BAND_VOXELS = 10  # 2 cm


def ring_weights(pixels: int, pixel_cm: float, inner_cm: float = 2.0, outer_cm: float = 5.0) -> np.ndarray:
    """For each pixel, the part of its area between the two radii."""
    sub = (np.arange(pixels * 10) + 0.5) / 10 - pixels / 2
    r = np.hypot(sub[:, None], sub[None, :]) * pixel_cm
    inside = ((r >= inner_cm) & (r < outer_cm)).astype(float)
    return inside.reshape(pixels, 10, pixels, 10).mean(axis=(1, 3))


READ_ONLY = len(sys.argv) > 2 and sys.argv[2] == "read"  # only read finished runs; start no engine


def one(r: Run, work: str, pixels: int) -> tuple[np.ndarray, float] | None:
    """Ring energy for each depth voxel (MeV per proton) and the total energy scored. Reads Energy.raw if it is there."""
    water_engine.PIXELS = pixels
    d = os.path.join(work, r.name())
    saved = os.path.join(d, "ring.npy")
    if os.path.exists(saved):
        a = np.load(saved)
        return a[:-1], float(a[-1])
    if READ_ONLY:
        print(f"MISSING, not run: {d}", flush=True)
        return None
    e = run_engine(d, r) * 1e-6
    ny = e.shape[1]
    w = ring_weights(pixels, r.pixel_cm())
    ring = np.array([float((e[:, ny - 1 - k, :] * w).sum()) for k in range(ny)])
    np.save(saved, np.append(ring, e.sum()))
    return ring, float(e.sum())


def mean_error(values: list[float]) -> tuple[float, float]:
    """Mean over the seeds and its standard error."""
    a = np.array(values)
    return float(a.mean()), float(a.std(ddof=1) / np.sqrt(len(a)))


def main() -> None:
    """Runs everything and writes the two tables."""
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    work = os.path.abspath(sys.argv[1])
    totals, by_depth = [], []
    for setup in ("water", "ti"):
        for label, build, pixels, folder in (("as is", "asis", 129, work), ("trial", "trial", 129, work), ("as is, wide", "asis", 257, os.path.join(work, "wide257"))):
            got = [g for g in (one(Run(setup, 150, build, s, FIELD_BAND, DEPTH_VOXELS), folder, pixels) for s in SEEDS) if g is not None]
            ring, ring_error = mean_error([g[0].sum() for g in got])
            total, total_error = mean_error([g[1] for g in got])
            totals.append({"setup": setup, "engine": label, "grid_width_cm": round(pixels * 0.0984, 1), "seeds": len(got), "ring_MeV_per_proton": round(ring, 4),
                           "ring_error": round(ring_error, 4), "total_MeV_per_proton": round(total, 3), "total_error": round(total_error, 3)})  # fmt: skip
            print(totals[-1], flush=True)
            for first in range(0, DEPTH_VOXELS, BAND_VOXELS):
                v, u = mean_error([g[0][first : first + BAND_VOXELS].sum() for g in got])
                by_depth.append({"setup": setup, "engine": label, "depth_from_cm": round(first * DY, 1), "depth_to_cm": round((first + BAND_VOXELS) * DY, 1),
                                 "ring_MeV_per_proton": round(v, 5), "ring_error": round(u, 5)})  # fmt: skip
    for name, rows in (("ring.csv", totals), ("ring_by_depth.csv", by_depth)):
        with open(os.path.join(HERE, name), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main()
