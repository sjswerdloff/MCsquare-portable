"""Why the engine's fitted width depends on the step limit: its step recipe alone, without the engine.

    uv run --no-project --with numpy --with scipy python step_recipe.py        writes step_recipe.csv

In each step the engine draws the angle to the old direction from a normal distribution of width 18.3 MeV / (p v) x
sqrt(step / X0), and the azimuth evenly (src/compute_hadron.c). p v is taken at the START of the step. Two things follow:

  shape    The mean square is right, but one step is more peaked than a round Gaussian. The fitted width is then smaller
           than the root mean square, until many steps have been added. Here: fit / rms.
  energy   The proton is slower at the end of the step than the formula assumes, so the root mean square itself is a
           little too small. Here: rms / formula.

For comparison the same steps with two independent sideways angles, which have the right shape after any number of steps.
Steps end at the step limit, at a depth voxel (0.5 cm, as in the runs) or at a hard electron collision (above 50 keV).
Mean energy loss from the engine's own table. Not included: energy straggling, nuclear interactions, and the detector signal.
"""

import csv
import os

import numpy as np
from extract import fit_map
from formula import PROTON, RADIATION_LENGTH, slab, stopping

ELECTRONS = {"lucite": 3.86526e23 / 1.19, "aluminium": 7831e20 / 2.6989}  # per gram, Material_Properties.dat
DENSITY = {"lucite": 1.19, "aluminium": 2.70}
K = 2 * np.pi * 2.8179403e-13**2 * 0.5109989  # MeV cm2
TE = 0.05  # MeV, Te_Min
SEEDS = (1, 2, 3, 4)
CASES = (
    ("lucite", 100, 1.5, 0.2), ("lucite", 100, 1.5, 0.05), ("lucite", 100, 1.5, 0.02),
    ("lucite", 100, 5.0, 0.2), ("lucite", 100, 5.0, 0.05), ("lucite", 160, 2.16, 0.2), ("lucite", 160, 2.16, 0.05),
    ("lucite", 160, 5.0, 0.2), ("lucite", 160, 5.0, 0.05), ("lucite", 220, 3.0, 0.2), ("lucite", 220, 3.0, 0.05),
    ("lucite", 220, 20.0, 0.2), ("lucite", 220, 20.0, 0.05), ("aluminium", 160, 0.7, 0.2), ("aluminium", 160, 0.7, 0.05),
    ("aluminium", 100, 0.7, 0.2), ("aluminium", 220, 1.5, 0.2),
)  # fmt: skip


def hard_collisions(material: str, e: np.ndarray) -> np.ndarray:
    """Hard electron collisions for each cm: cross_section_ionization in src/compute_EM_interaction.c."""
    total = e + PROTON
    beta2, gamma = e * (e + 2 * PROTON) / total**2, total / PROTON
    ratio = 0.5109989 / PROTON
    t_max = 2 * 0.5109989 * beta2 * gamma**2 / (1 + 2 * gamma * ratio + ratio**2)
    shape = 1 / TE - 1 / t_max - beta2 / t_max * np.log(t_max / TE) + (t_max - TE) / (2 * total**2)
    return K * ELECTRONS[material] * DENSITY[material] / beta2 * shape


def simulate(material: str, energy: float, t: float, d_max: float, seed: int, n: int = 1_000_000) -> tuple[float, ...]:
    """Steps for each proton; then rms and fitted angle (mrad, seen from one side) with the engine's draw, then with two angles."""
    rng = np.random.default_rng(seed)
    e_table, s_table = stopping(material)
    dy = t / max(1, round(t / 0.5))
    e, z = np.full(n, float(energy)), np.zeros(n)
    place, steps = np.zeros((4, n)), 0
    live = np.arange(n)
    while live.size:
        ei, zi = e[live], z[live]
        face = (np.floor(zi / dy + 1e-6) + 1) * dy - zi
        s = np.minimum(np.minimum(face, d_max), rng.exponential(1, live.size) / hard_collisions(material, ei))
        pv = ei * (ei + 2 * PROTON) / (ei + PROTON)
        width = 18.3 / pv * np.sqrt(s * DENSITY[material] / RADIATION_LENGTH[material])
        angle, azimuth = rng.normal(size=live.size) * width, 2 * np.pi * rng.random(live.size)
        place[0, live] += angle * np.cos(azimuth)
        place[1, live] += angle * np.sin(azimuth)
        place[2:, live] += rng.normal(size=(2, live.size)) * width / np.sqrt(2)
        e[live] = ei - s * DENSITY[material] * np.interp(ei, e_table, s_table)
        z[live] = zi + s
        steps += live.size
        live = live[z[live] < t - 1e-6]
    out = [steps / n]
    for x, y in (place[:2], place[2:]):
        rms = np.sqrt(0.5 * np.mean(x**2 + y**2))
        edges = (np.arange(130) - 64.5) * rms / 11
        out += [1e3 * rms, 1e3 * fit_map(np.histogram2d(x, y, bins=[edges, edges])[0], rms / 11, rms, 4.0, True)[0]]
    return tuple(float(v) for v in out)


if __name__ == "__main__":
    rows = []
    for m, en, th, dm in CASES:
        a = np.array([simulate(m, en, th, dm, s) for s in SEEDS])
        exact = slab(m, en, DENSITY[m] * th)[0]
        k, rms, fit, _, right = a.mean(axis=0)
        ratio = a[:, 2] / a[:, 1]
        rows.append({
            "material": m, "energy_MeV": en, "t_cm": th, "d_max_cm": dm, "steps": round(k, 1), "formula_mrad": round(exact, 3),
            "fit_mrad": round(fit, 3), "fit_error_mrad": round(a[:, 2].std(ddof=1) / 2, 3),
            "shape_percent": round(100 * (ratio.mean() - 1), 2), "shape_error_percent": round(50 * ratio.std(ddof=1), 2),
            "energy_percent": round(100 * (rms / exact - 1), 2), "both_percent": round(100 * (fit / exact - 1), 2),
            "two_angles_shape_percent": round(100 * (np.mean(a[:, 4] / a[:, 3]) - 1), 2), "two_angles_fit_mrad": round(right, 3),
        })  # fmt: skip
        print(" ".join(str(v) for v in rows[-1].values()), flush=True)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "step_recipe.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
