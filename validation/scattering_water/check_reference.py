"""Checks reference.py against published numbers BEFORE it is used. Writes reference_checks.csv.

    uv run --no-project --with numpy --with scipy python check_reference.py

1. Scattering lengths X_S against Gottschalk (2010) Table 2.
2. Angles behind single slabs at 158.6 MeV against his Table 4 (gottschalk2010_table4.csv): the simple formulas FR and IC
   test the integration and the energy loss; dM tests the reference itself. Table 4 gives each formula as a difference
   from the Moliere/Fano/Hanson angle, so the published angle is theta_hanson x (1 + percent / 100).
3. The dM angle against the Moliere/Fano/Hanson angles and the measurements of Verbeek et al. (2021) for lucite and
   aluminium (../scattering_verbeek2021/paper_cases.csv, columns mfh_mrad and measured_mrad).
"""

import csv
import os

import numpy as np
from reference import (
    MATERIALS,
    angle_behind_slab,
    csda_range,
    moliere,
    scattering_length,
    transport,
    water_moliere,
    width_parameters,
)
from water_engine import FITS, expected_sigma, expected_sigma_shape, predicted_moliere

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE2 = {"water": 46.88, "aluminium": 28.75, "copper": 14.62, "lead": 6.62}  # g/cm2
TABLE1 = (  # material, density g/cm3, thickness cm, theta_Hanson mrad
    ("beryllium", 1.85, 0.65e-4, 0.025), ("water", 1.00, 2.35e-4, 0.051), ("air", 0.0012, 0.24, 0.056),
    ("copper", 8.96, 0.79e-4, 0.167), ("lead", 11.35, 2.11e-4, 0.483),
)  # fmt: skip


def main() -> None:
    """Runs the three checks and prints a summary."""
    rows: list[dict] = []

    def add(check: str, case: str, mine: float, published: float) -> None:
        rows.append({"check": check, "case": case, "mine": float(f"{mine:.7g}"), "published": published,
                     "difference_percent": round(100 * (mine / published - 1), 2)})  # fmt: skip

    for material, published in TABLE2.items():
        add("X_S g/cm2, Gottschalk Table 2", material, scattering_length(material), published)

    with open(os.path.join(HERE, "gottschalk2010_table4.csv")) as f:
        for r in csv.DictReader(f):
            m, fraction, hanson = r["material"], float(r["x_over_range"]), float(r["theta_hanson_mrad"])
            add("range g/cm2 at 158.6 MeV, Gottschalk Table 4", m, csda_range(m, 158.6), float(r["rho_range_g_cm2"]))
            t_cm = fraction * float(r["rho_range_g_cm2"]) / MATERIALS[m][1]
            for formula, column in (("FR", "fr_percent"), ("IC", "ic_percent"), ("dM", "dm_percent")):
                angle, e_out = angle_behind_slab(m, 158.6, t_cm, formula)
                add(f"theta_{formula} mrad, Gottschalk Table 4", f"{m} x/R {fraction}", angle, round(hanson * (1 + float(r[column]) / 100), 3))
            add("energy out MeV, Gottschalk Table 4", f"{m} x/R {fraction}", e_out, float(r["energy_out_MeV"]))

            for variant in ("fano", "bethe"):
                mine = 1e3 * moliere(m, 158.6, t_cm, variant)["theta"][-1]
                add(f"Moliere {variant} mrad, Gottschalk Table 4 theta_Hanson", f"{m} x/R {fraction}", mine, hanson)

    # 2b. Thin targets where Moliere's B is 4.5 at 158.6 MeV: Gottschalk (2010) Table 1 (thickness in cm, angle in mrad).
    for m, density, t_cm, hanson in TABLE1:
        for variant in ("fano", "bethe"):
            r = moliere(m, 158.6, t_cm, variant, density)
            add(f"Moliere {variant} B, Gottschalk Table 1 (B = 4.5)", m, r["B"][-1], 4.5)
            add(f"Moliere {variant} mrad, Gottschalk Table 1", m, 1e3 * r["theta"][-1], hanson)

    with open(os.path.join(HERE, "..", "scattering_verbeek2021", "paper_cases.csv")) as f:
        for r in csv.DictReader(f):
            case = f"{r['material']} {r['energy_MeV']} MeV {r['t_cm']} cm"
            for variant in ("fano", "bethe"):
                mine = 1e3 * moliere(r["material"], float(r["energy_MeV"]), float(r["t_cm"]), variant)["theta"][-1]
                add(f"Moliere {variant} against Moliere/Fano/Hanson, Verbeek", case, mine, float(r["mfh_mrad"]))
                add(f"Moliere {variant} against measured, Verbeek", case, mine, float(r["measured_mrad"]))
            angle, _ = angle_behind_slab(r["material"], float(r["energy_MeV"]), float(r["t_cm"]), "dM")
            add("theta_dM against Moliere/Fano/Hanson, Verbeek", case, angle, float(r["mfh_mrad"]))
            add("theta_dM against measured, Verbeek", case, angle, float(r["measured_mrad"]))
            engine, _ = angle_behind_slab(r["material"], float(r["energy_MeV"]), float(r["t_cm"]), "engine")
            add("engine formula against measured, Verbeek", case, engine, float(r["measured_mrad"]))

    # 4. WIDTHS. Checks 1 to 3 are all of angles, and could not see a wrong width (review of PR #252).
    # 4a. Known answer for the weighting: a slab with the same scattering in every layer and no energy loss. Then
    #     X_c^2 = c z^3 / 3 and the mean of ln (z - t)^2, weighted by (z - t)^2, is 2 ln z - 2/3.
    n, depth, c0, log0 = 20000, 7.0, 3e-7, -20.0
    t = (np.arange(n) + 0.5) * depth / n
    xc2, b = width_parameters(t, np.full(n, c0 * depth / n), np.full(n, c0 * depth / n * log0), depth)
    add("width: X_c^2 of an even slab, exact c z^3 / 3", "known answer", xc2, c0 * depth**3 / 3)
    add("width: b of an even slab, exact", "known answer", b, float(np.log(c0 * depth**3 / 3 / 1.167) - (log0 + 2 * np.log(depth) - 2 / 3)))
    # 4b. Known answer with energy loss: for a Gaussian law the width is the Fermi-Eyges integral, which transport()
    #     does on its own. X_c^2 must be that integral times a constant (here: formula FR, whose power is 1/pv^2 too).
    m = moliere("water", 150.0, 15.0)
    fe = transport([("water", 15.0)], 150.0, "FR")
    ratios = [width_parameters(m["t"], m["c"], m["cl"], z)[0] / float(np.interp(z, fe["z"], fe["A2"])) for z in (1.0, 5.0, 10.0, 15.0)]
    for z, ratio in zip((1.0, 5.0, 10.0, 15.0), ratios, strict=True):
        add("width: X_c^2 over the Fermi-Eyges integral, against its value at 1 cm", f"water 150 MeV {z} cm", ratio, round(ratios[0], 12))
    # 4c. Known answer for the shape and the fit: with a very large B the shape is a Gaussian of sigma X_c sqrt(B / 2).
    gauss = {"z": np.array([0.0, 30.0]), "A2": np.full(2, 0.04**2), "Xc2": np.full(2, 2 * 0.04**2 / 1e9), "B": np.full(2, 1e9)}
    for fit in FITS:
        add("width: Gaussian shape through pixels and fit, cm", f"fit {fit}", expected_sigma_shape(gauss, 5, 0.04 / 7, fit), 0.04)
    # 4d. Cyril's direct calculation from the single-scattering law (review of PR #252; cyril-9137f1ee), profile fit.
    #     Cyril's value is the first, wrong, width of this folder times the ratio Cyril gave, to 0.1%.
    with open(os.path.join(HERE, "cyril_width_check.csv")) as f:
        for r in csv.DictReader(f):
            w = predicted_moliere("water", float(r["energy_MeV"]))  # what the tables use
            one_slab = water_moliere(float(r["energy_MeV"]))  # the same theory, coded for one slab only
            z = float(r["depth_cm"])
            add("width: Hanson's width, stack code against one-slab code", f"water {r['energy_MeV']} MeV {r['depth_cm']} cm",
                float(np.sqrt(np.interp(z, w["z"], w["A2"]))), float(f"{np.sqrt(np.interp(z, one_slab['z'], one_slab['A2'])):.7g}"))  # fmt: skip
            mine = 10 * expected_sigma_shape(w, int(r["voxel"]), float(r["pixel_um"]) * 1e-4, "profile")
            cyril = float(r["first_moliere_mm"]) * (1 + float(r["direct_over_first_percent"]) / 100)
            add("width: Moliere shape, profile fit, mm, against Cyril's direct value", f"water {r['energy_MeV']} MeV {r['depth_cm']} cm", mine, round(cyril, 6))
            hanson = 10 * expected_sigma(w, int(r["voxel"]), float(r["pixel_um"]) * 1e-4, "profile")
            add("width: Hanson's width (Gaussian), profile fit, mm, against Cyril's direct value", f"water {r['energy_MeV']} MeV {r['depth_cm']} cm", hanson, round(cyril, 6))

    with open(os.path.join(HERE, "reference_checks.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    groups: dict[str, list[tuple[str, float]]] = {}
    for r in rows:
        key = r["check"] + (" " + r["case"].split()[0] if "Verbeek" in r["check"] or "Table" in r["check"] else "")
        if r["check"].startswith("width"):
            print(f"{r['check']} | {r['case']}: mine {r['mine']}, reference {r['published']}, {r['difference_percent']:+.2f}%")
        groups.setdefault(key, []).append((r["case"], r["difference_percent"]))
    for key, values in groups.items():
        d = [v for _, v in values]
        print(f"{key}: n {len(d)}, mean {sum(d) / len(d):+.2f}%, from {min(d):+.2f}% to {max(d):+.2f}%")


if __name__ == "__main__":
    main()
