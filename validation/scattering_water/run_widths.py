"""Beam width against depth for the engine as it is and for the trial draw. It can be stopped and started again.

    uv run --no-project --with numpy --with scipy python run_widths.py WORK_FOLDER GROUP [GROUP ...]

GROUP: water (100, 150, 200 MeV), rs, ti (the same energies), steps (150 MeV water, step limit 0.05 cm),
nuclear (150 MeV water, nuclear interactions off), or test (one short run, to see that the engine starts).
Each group writes widths_GROUP.csv beside this script. Errors are standard errors over the seeds.
Build the two engines first: see README.md.
"""

import csv
import os
import sys

import numpy as np
from water_engine import (
    DY,
    FITS,
    HERE,
    Run,
    bands,
    expected_sigma,
    expected_sigma_shape,
    measure,
    predicted,
    predicted_moliere,
)

SEEDS = (1, 2, 3, 4)
ENERGIES = (100, 150, 200)
GROUPS: dict[str, list[tuple[str, int, float, bool]]] = {  # setup, energy, step limit (cm), nuclear interactions
    "water": [("water", e, 0.2, True) for e in ENERGIES],
    "rs": [("rs", e, 0.2, True) for e in ENERGIES],
    "ti": [("ti", e, 0.2, True) for e in ENERGIES],
    "steps": [("water", 150, 0.05, True), ("rs", 150, 0.05, True), ("ti", 150, 0.05, True)],
    "nuclear": [("water", 150, 0.2, False)],
}


def mean_error(values: list[float]) -> tuple[float, float]:
    """Mean over the seeds and its standard error."""
    a = np.array(values)
    return float(a.mean()), float(a.std(ddof=1) / np.sqrt(len(a)))


def case_rows(setup: str, energy: int, d_max: float, nuclear: bool, work: str) -> list[dict]:
    """All depths of one case: both builds, both fits, and the calculated widths through the same fit."""
    engine_formula = predicted(setup, energy, "engine")
    references = {"formula": engine_formula, "dM": predicted(setup, energy, "dM")}
    moliere = predicted_moliere(setup, energy)
    found: dict = {}
    depth_energy: dict[int, list[float]] = {}
    plan = bands(setup, energy)
    for band, voxels in sorted(plan.items(), reverse=True):
        guesses = [float(np.sqrt(np.interp((k + 0.5) * DY, engine_formula["z"], engine_formula["A2"]))) for k in voxels]
        for build in ("asis", "trial"):
            for seed in SEEDS:
                r = measure(Run(setup, energy, build, seed, band, max(voxels) + 2, d_max=d_max, nuclear=nuclear), voxels, guesses, work)
                for fit in FITS:
                    for k, s in zip(r["voxels"], r["sigma_cm"][fit], strict=True):
                        found.setdefault((k, fit, build), []).append(10 * s)
                if build == "asis" and band == max(plan):
                    for k, v in enumerate(r["depth_energy"]):
                        depth_energy.setdefault(k, []).append(v)
                print(f"{r['run']['setup']} {energy} MeV band {band} {build} seed {seed}: done", flush=True)
    top = max(np.mean(v) for v in depth_energy.values())
    rows = []
    for band, voxels in sorted(plan.items()):
        pixel = Run(setup, energy, "asis", 1, band, 1).pixel_cm()
        for k in voxels:
            for fit in FITS:
                a, ea = mean_error(found[(k, fit, "asis")])
                t, et = mean_error(found[(k, fit, "trial")])
                row = {
                    "setup": setup, "energy_MeV": energy, "d_max_cm": d_max, "nuclear": int(nuclear), "voxel": k,
                    "depth_cm": round((k + 0.5) * DY, 2), "pixel_um": round(1e4 * pixel, 3), "fit": fit,
                    "asis_mm": f"{a:.6g}", "asis_err_mm": f"{ea:.2g}", "trial_mm": f"{t:.6g}", "trial_err_mm": f"{et:.2g}",
                    "trial_over_asis_percent": round(100 * (t / a - 1), 3),
                    "err_percent": round(100 * float(np.hypot(ea / a, et / t)), 3),
                    "depth_energy_rel": round(float(np.mean(depth_energy.get(k, [np.nan]))) / top, 4),
                }  # fmt: skip
                for name in ("formula", "dM"):
                    row[f"{name}_mm"] = f"{10 * expected_sigma(references[name], k, pixel, fit):.6g}"
                # Moliere theory: its real shape through the same fit (the reference), and a Gaussian of Hanson's width.
                row["moliere_mm"] = f"{10 * expected_sigma_shape(moliere, k, pixel, fit):.6g}"
                row["moliere_hanson_mm"] = f"{10 * expected_sigma(moliere, k, pixel, fit):.6g}"
                rows.append(row)
    return sorted(rows, key=lambda r: (r["fit"], r["voxel"]))


def main() -> None:
    """Runs the groups named on the command line."""
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    work = os.path.abspath(sys.argv[1])
    os.makedirs(work, exist_ok=True)
    for group in sys.argv[2:]:
        if group == "test":
            r = measure(Run("water", 150, "asis", 1, 8, 12, primaries=200_000), [5, 9], [0.03, 0.07], work)
            print(r["sigma_cm"], flush=True)
            continue
        rows: list[dict] = []
        for setup, energy, d_max, nuclear in GROUPS[group]:
            rows += case_rows(setup, energy, d_max, nuclear, work)
            with open(os.path.join(HERE, f"widths_{group}.csv"), "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
                w.writeheader()
                w.writerows(rows)


if __name__ == "__main__":
    main()
