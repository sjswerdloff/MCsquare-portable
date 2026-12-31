"""A 5 x 5 cm field at 150 MeV: lateral penumbra (80% to 20%) and central-axis dose, as is and with the trial draw.

    uv run --no-project --with numpy --with scipy python run_field.py WORK_FOLDER PRIMARIES

The field is 21 x 21 equal spots 2.5 mm apart, each a parallel Gaussian of 4 mm (sigma) in air: a usual spot size, not a
real machine. Setups water, rs and ti as in water_engine.py. Pixels 0.984 mm, depth voxels 2 mm. Four seeds for each build.
Writes field.csv beside this script. Errors are standard errors over the seeds.

Penumbra: profiles through the centre along both axes, each averaged over the central 1.1 cm of the other axis and
over 1 cm in depth; the distance between 80% and 20% of the central value, by straight lines between pixels, mean of
the four edges. As a second way, a fit of two error functions to the same profiles; 1.683 x its sigma.
Central axis: the energy in the central 1.1 x 1.1 cm of each depth voxel, per proton.
"""

import csv
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares
from scipy.special import erf
from water_engine import DY, FIELD_BAND, HERE, PIXELS, Run, run_engine, write

SEEDS = (1, 2, 3, 4)
ENERGY = 150
DEPTH_VOXELS = 85
MID = PIXELS // 2
HALF = 5  # pixels each side of the centre: 11 pixels, 1.08 cm


def crossing(profile: np.ndarray, x: np.ndarray, level: float) -> float:
    """First place, going outward along x, where the profile falls below level."""
    i = int(np.argmax(profile < level))
    return float(x[i - 1] + (profile[i - 1] - level) / (profile[i - 1] - profile[i]) * (x[i] - x[i - 1]))


def penumbra(profile: np.ndarray, pixel_cm: float) -> tuple[float, float]:
    """80-20 distance (mm) of one profile: direct (mean of its two edges), and from a fit of two error functions."""
    x = (np.arange(PIXELS) - MID) * pixel_cm
    centre = profile[MID - HALF : MID + HALF + 1].mean()
    edges = []
    for side in (profile[MID:], profile[MID::-1]):
        edges.append(crossing(side, x[MID:], 0.2 * centre) - crossing(side, x[MID:], 0.8 * centre))

    def miss(p: np.ndarray) -> np.ndarray:
        return p[0] / 2 * (erf((x - p[1] + p[2]) / (np.sqrt(2) * p[3])) - erf((x - p[1] - p[2]) / (np.sqrt(2) * p[3]))) - profile

    p = least_squares(miss, [centre, 0.0, 2.5, 0.5], x_scale=[centre, 0.1, 1.0, 0.1]).x
    return 10 * float(np.mean(edges)), 10 * 1.6832 * abs(float(p[3]))


def analyse(e: np.ndarray, pixel_cm: float) -> dict:
    """Penumbra for each 1 cm of depth, and the central-axis energy for each depth voxel."""
    ny = e.shape[1]
    out: dict = {"axis": [float(e[MID - HALF : MID + HALF + 1, ny - 1 - k, MID - HALF : MID + HALF + 1].sum()) for k in range(ny)]}
    out["penumbra_depth_cm"], out["penumbra_direct_mm"], out["penumbra_fit_mm"] = [], [], []
    for first in range(0, ny - 4, 5):
        slab = sum(e[:, ny - 1 - k, :] for k in range(first, first + 5))
        if slab[MID - HALF : MID + HALF + 1, MID - HALF : MID + HALF + 1].sum() < 0.02 * max(out["axis"]) * 5:
            continue  # behind the range
        along_x = slab[MID - HALF : MID + HALF + 1, :].mean(axis=0)
        along_z = slab[:, MID - HALF : MID + HALF + 1].mean(axis=1)
        both = [penumbra(along_x, pixel_cm), penumbra(along_z, pixel_cm)]
        out["penumbra_depth_cm"].append(round((first + 2.5) * DY, 2))
        out["penumbra_direct_mm"].append(float(np.mean([b[0] for b in both])))
        out["penumbra_fit_mm"].append(float(np.mean([b[1] for b in both])))
    return out


def one(r: Run, work: str) -> dict:
    """Runs and analyses one case, unless its field_result.json exists."""
    d = os.path.join(work, r.name())
    result = os.path.join(d, "field_result.json")
    if os.path.exists(result):
        with open(result) as f:
            return json.load(f)
    out = analyse(run_engine(d, r), r.pixel_cm())
    write(result, json.dumps(out))
    return out


def mean_error(values: list) -> tuple[np.ndarray, np.ndarray]:
    """Mean over the seeds and its standard error, for each depth."""
    a = np.array(values)
    return a.mean(axis=0), a.std(axis=0, ddof=1) / np.sqrt(len(a))


def main() -> None:
    """All setups, builds and seeds; then the table."""
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    work, primaries = os.path.abspath(sys.argv[1]), int(sys.argv[2])
    rows = []
    for setup in ("water", "rs", "ti"):
        got: dict = {}
        for build in ("asis", "trial"):
            got[build] = [one(Run(setup, ENERGY, build, s, FIELD_BAND, DEPTH_VOXELS, primaries=primaries, field=True), work) for s in SEEDS]
            print(f"{setup} {build}: done", flush=True)
        top = np.mean([g["axis"] for g in got["asis"]], axis=0).max()
        for quantity, depths in (
            ("penumbra_direct_mm", got["asis"][0]["penumbra_depth_cm"]),
            ("penumbra_fit_mm", got["asis"][0]["penumbra_depth_cm"]),
            ("axis", [round((k + 0.5) * DY, 2) for k in range(DEPTH_VOXELS)]),
        ):
            a, ea = mean_error([g[quantity] for g in got["asis"]])
            t, et = mean_error([g[quantity] for g in got["trial"]])
            scale = top if quantity == "axis" else 1.0
            for i, z in enumerate(depths):
                if quantity == "axis" and a[i] < 0.02 * top:
                    continue
                rows.append({
                    "setup": setup, "quantity": "axis_energy_rel_to_peak" if quantity == "axis" else quantity, "depth_cm": z,
                    "asis": f"{a[i] / scale:.5g}", "asis_err": f"{ea[i] / scale:.2g}", "trial": f"{t[i] / scale:.5g}", "trial_err": f"{et[i] / scale:.2g}",
                    "trial_over_asis_percent": round(100 * (t[i] / a[i] - 1), 3),
                    "err_percent": round(100 * float(np.hypot(ea[i] / a[i], et[i] / t[i])), 3),
                })  # fmt: skip
        with open(os.path.join(HERE, "field.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main()
