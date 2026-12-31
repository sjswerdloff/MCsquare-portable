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

from reference import MATERIALS, angle_behind_slab, csda_range, moliere, scattering_length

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
        rows.append({"check": check, "case": case, "mine": round(mine, 4), "published": published,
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

    with open(os.path.join(HERE, "reference_checks.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

    groups: dict[str, list[tuple[str, float]]] = {}
    for r in rows:
        key = r["check"] + (" " + r["case"].split()[0] if "Verbeek" in r["check"] or "Table" in r["check"] else "")
        groups.setdefault(key, []).append((r["case"], r["difference_percent"]))
    for key, values in groups.items():
        d = [v for _, v in values]
        print(f"{key}: n {len(d)}, mean {sum(d) / len(d):+.2f}%, from {min(d):+.2f}% to {max(d):+.2f}%")


if __name__ == "__main__":
    main()
