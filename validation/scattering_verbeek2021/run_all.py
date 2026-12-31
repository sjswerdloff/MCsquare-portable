"""One command for the whole comparison (3.6 hours with 6 threads on an M1 Max; it can be stopped and started again):

    uv run --no-project --with numpy --with scipy python run_all.py WORK_FOLDER

WORK_FOLDER takes the engine's files (about 5 GB). Results go beside this script: results.csv, controls.csv.
Build the engine first: make MCsquare_arm64 in the root of the repository.
Nothing is deleted, and a run whose result.json exists is not repeated.
"""

import csv
import os
import sys

import numpy as np
from engine import FITS, HERE, Case, depth_dose_r80, widths
from extract import Z_MEASURE, angles, synthetic
from formula import csda_range, slab

SEEDS = (1, 2, 3, 4)
PRIMARIES = 2_000_000
DENSITY = {"lucite": 1.19, "aluminium": 2.70}
PAPER_RANGE = {("lucite", 100): 7.93, ("lucite", 160): 18.14, ("lucite", 220): 31.39, ("aluminium", 100): 10.01, ("aluminium", 160): 22.72, ("aluminium", 220): 39.16}  # fmt: skip
AIR_BEAM_MRAD = {100: 3.0, 160: 2.0, 220: 1.5}  # sets the pixel size of the runs in air without a slab


def paper_cases() -> list[dict]:
    """Tables C1 and A1 of the paper."""
    with open(os.path.join(HERE, "paper_cases.csv")) as f:
        return [{k: v if k == "material" else float(v) for k, v in row.items()} for row in csv.DictReader(f)]


def mean_error(values: list[float]) -> tuple[float, float]:
    """Mean over the seeds and its standard error."""
    a = np.array(values)
    return float(a.mean()), float(a.std(ddof=1) / np.sqrt(len(a)))


def case(p: dict, seed: int, **changes) -> Case:
    """The engine run of one row of the paper's table."""
    settings: dict = {"primaries": PRIMARIES, **changes}
    return Case(p["material"], p["energy_MeV"], p["t_cm"], p["measured_mrad"], seed, **settings)


def engine_angles(p: dict, work: str, seeds: tuple[int, ...] = SEEDS, **changes) -> dict[str, tuple[float, float]]:
    """Angles of one slab for each fit, with the no-slab width taken off, as the paper does: mean and error over seeds."""
    planes = {k: changes[k] for k in ("planes", "depth_voxel_cm") if k in changes}
    none = widths(case(p, 1, primaries=1_000_000, slab=False, voxel_factor=0.02, **planes), work)
    out: dict = {f"{fit}/{kind}": [] for fit in FITS for kind in ("paper", "exit", "z_vps")}
    for s in seeds:
        r = widths(case(p, s, **changes), work)
        for fit in FITS:
            a = angles(np.array(r["z_cm"]), np.array(r["sigma2"][fit]) - np.array(none["sigma2"][fit]), p["t_cm"])
            for kind in ("paper", "exit", "z_vps"):
                out[f"{fit}/{kind}"].append(a[kind])
    return {k: mean_error(v) for k, v in out.items()}


def width_in_air(c: Case, work: str) -> float:
    """sigma^2 at the detector plane in ordinary air, from all the depth voxels within 2 cm of it."""
    r = widths(c, work)
    z = np.array(r["z_cm"]) - Z_MEASURE
    return float(np.polyfit(z, np.array(r["sigma2"]["profile"]), 1)[1])


def angle_in_air(p: dict, work: str, z_vps: float) -> tuple[float, float]:
    """The experiment's own recipe: slab and detector in air, minus the beam in air without the slab, over z_VPS."""
    e = p["energy_MeV"]
    empty = [
        width_in_air(Case(p["material"], e, 3.0, AIR_BEAM_MRAD[int(e)], s, PRIMARIES, slab=False, surround="air"), work)
        for s in SEEDS
    ]
    values = [width_in_air(case(p, s, surround="air"), work) - np.mean(empty) for s in SEEDS]
    return mean_error([1e3 * np.sqrt(v) / z_vps for v in values])


def save(name: str, rows: list[dict]) -> None:
    """Writes a CSV beside this script."""
    with open(os.path.join(HERE, name), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main_table(cases: list[dict], work: str, air: bool) -> list[dict]:
    """One row for each slab."""
    rows = []
    for p in cases:
        a = engine_angles(p, work)
        value, error = a["profile/paper"]
        measured = p["measured_mrad"]
        row = {
            "material": p["material"], "energy_MeV": int(p["energy_MeV"]), "t_cm": p["t_cm"], "t_rho": p["t_rho"],
            "measured_mrad": measured, "measured_u_mrad": p["measured_u_mrad"],
            "topas_mrad": p["topas_mrad"], "engine_mrad": round(value, 3), "engine_error_mrad": round(error, 3),
            "measured_u_percent": round(100 * p["measured_u_mrad"] / measured, 1),
            "topas_minus_measured_percent": round(100 * (p["topas_mrad"] / measured - 1), 2),
            "engine_minus_measured_percent": round(100 * (value / measured - 1), 2),
            "engine_error_percent": round(100 * error / measured, 2),
            "engine_minus_topas_percent": round(100 * (value / p["topas_mrad"] - 1), 2),
            "engine_exit_mrad": round(a["profile/exit"][0], 3),
            "engine_fit_2sigma_mrad": round(a["2/paper"][0], 3), "engine_fit_2.5sigma_mrad": round(a["2.5/paper"][0], 3),
            "engine_fit_3sigma_mrad": round(a["3/paper"][0], 3),
            "z_vps_cm": round(a["profile/z_vps"][0], 2),
            "formula_mrad": round(slab(p["material"], p["energy_MeV"], DENSITY[p["material"]] * p["t_cm"])[0], 3),
            "engine_in_air_mrad": "", "engine_in_air_error_mrad": "",
        }  # fmt: skip
        if air:
            v, u = angle_in_air(p, work, a["profile/z_vps"][0])
            row["engine_in_air_mrad"], row["engine_in_air_error_mrad"] = round(v, 3), round(u, 3)
        rows.append(row)
        print(" ".join(str(v) for v in row.values()), flush=True)
    return rows


def controls(cases: list[dict], work: str) -> list[dict]:
    """The checks that have to hold before the comparison means anything."""
    rows: list[dict] = []

    def add(name: str, setting: str, value: float, error: float, reference: float, reference_error: float) -> None:
        both = 100 * np.hypot(error, reference_error) / reference
        rows.append({"control": name, "setting": setting, "value": round(value, 4), "error": round(error, 4), "reference": round(reference, 4),
                     "difference_percent": round(100 * (value / reference - 1), 2), "error_percent": round(both, 2)})  # fmt: skip
        print(rows[-1], flush=True)

    lucite = {(p["energy_MeV"], p["t_cm"]): p for p in cases if p["material"] == "lucite"}

    # 1. No slab: the width at the last plane, as an angle seen from the slab.
    for key in ((100, 5.0), (160, 5.0), (220, 3.0)):
        r = widths(case(lucite[key], 1, primaries=1_000_000, slab=False, voxel_factor=0.02), work)
        angle = 1e3 * np.sqrt(r["sigma2"]["profile"][-1]) / r["z_cm"][-1]
        rows.append({"control": "no slab", "setting": f"{key[0]} MeV, sigma at {r['z_cm'][-1]:.0f} cm as an angle, mrad", "value": round(angle, 4),
                     "error": "", "reference": 0, "difference_percent": "", "error_percent": ""})  # fmt: skip
        print(rows[-1], flush=True)

    # 2. Protons with a known angle through the same pixels and fits.
    for i, key in enumerate(((100, 1.5), (100, 5.0), (220, 3.0), (220, 20.0))):
        p = lucite[key]
        own_seeds = range(100 * (i + 1), 100 * (i + 1) + 12)
        r =widths(case(p, 1), work)
        z, t, true = np.array(r["z_cm"]), p["t_cm"], p["measured_mrad"]
        a = true * 1e-3
        exact = angles(z, a**2 * ((z - t) ** 2 + (z - t) * t + t**2 / 3), t)
        for fit in ("profile", "2.5"):
            got = [angles(z, synthetic(true, t, z, r["dx_cm"], 129, 4_000_000, s, *FITS[fit]), t) for s in own_seeds]
            for kind in ("exit", "paper"):
                value, error = mean_error([g[kind] for g in got])
                add(f"known angle, {kind}", f"{key[0]} MeV {t} cm, fit {fit}", value, error, true if kind == "exit" else exact[kind], 0)

    # 3. Settings that must not matter, and nuclear interactions.
    for key in ((100, 1.5), (100, 5.0), (160, 5.0), (220, 20.0)):
        p = lucite[key]
        base = engine_angles(p, work)["profile/paper"]
        for name, change in (
            ("pixels x 1.6", {"voxel_factor": 1.6}),
            ("depth voxels 2.5 mm", {"depth_voxel_cm": 0.25}),
            ("other planes", {"planes": "shifted"}),
            ("D_Max 0.5 mm", {"d_max": 0.05}),
            ("nuclear off", {"nuclear": False}),
        ):
            value, error = engine_angles(p, work, **change)["profile/paper"]
            add(name, f"{key[0]} MeV {key[1]} cm", value, error, *base)

    # 4. Range.
    for (material, energy), paper in PAPER_RANGE.items():
        add("range from the table, g/cm2", f"{material} {energy} MeV", csda_range(material, energy), 0, paper, 0)
        if material == "lucite":
            add("range R80 of the engine, g/cm2", f"{material} {energy} MeV", depth_dose_r80(material, energy, work), 0, paper, 0)
    return rows


def summary(rows: list[dict]) -> None:
    """Averages, and whether the deviation changes with depth."""
    for material in ("lucite", "aluminium"):
        for energy in (100, 160, 220, "all"):
            part = [r for r in rows if r["material"] == material and energy in (r["energy_MeV"], "all")]
            if not part:
                continue
            e = np.array([r["engine_minus_measured_percent"] for r in part])
            t = np.array([r["topas_minus_measured_percent"] for r in part])
            u = np.array([r["measured_u_percent"] for r in part])
            d = np.array([r["t_rho"] for r in part])
            print(
                f"{material} {energy}: engine mean {e.mean():+.2f}% mean |dev| {np.abs(e).mean():.2f}%, slope {np.polyfit(d, e, 1)[0]:+.1f}% per t_rho; "
                f"TOPAS mean {t.mean():+.2f}% mean |dev| {np.abs(t).mean():.2f}%, slope {np.polyfit(d, t, 1)[0]:+.1f}%; "
                f"within 1 / 2 u: engine {(np.abs(e) <= u).sum()} / {(np.abs(e) <= 2 * u).sum()}, TOPAS {(np.abs(t) <= u).sum()} / {(np.abs(t) <= 2 * u).sum()} of {len(part)}"
            )


def main() -> None:
    """Lucite, then the controls, then aluminium."""
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    work = os.path.abspath(sys.argv[1])
    os.makedirs(work, exist_ok=True)
    cases = paper_cases()
    save("controls.csv", controls(cases, work))
    rows = main_table([p for p in cases if p["material"] == "lucite"], work, air=True)
    save("results.csv", rows)
    rows += main_table([p for p in cases if p["material"] == "aluminium"], work, air=False)
    save("results.csv", rows)
    summary(rows)


if __name__ == "__main__":
    main()
