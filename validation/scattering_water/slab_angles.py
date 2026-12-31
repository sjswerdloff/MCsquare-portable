"""The engine's formula against Moliere/Fano/Hanson for the angle behind the two slabs used here. Writes slab_angles.csv.

    uv run --no-project --with numpy --with scipy python slab_angles.py

Range shifter: lucite of 40 mm water-equivalent thickness. Titanium: 1 cm, behind 2 cm of water (the energy at its
front face is taken from the engine's water table). No engine runs.
"""

import csv
import os

from reference import angle_behind_slab, moliere, transport
from water_engine import HERE, rs_thickness_cm

if __name__ == "__main__":
    rows = []
    for energy in (100, 150, 200):
        at_titanium = float(transport([("water", 2.0)], energy, "engine")["E"][-1])
        for name, material, e_in, t in (("range shifter", "lucite", float(energy), rs_thickness_cm()), ("titanium", "titanium", at_titanium, 1.0)):
            reference = 1e3 * float(moliere(material, e_in, t)["theta"][-1])
            formula = angle_behind_slab(material, e_in, t, "engine")[0]
            dm = angle_behind_slab(material, e_in, t, "dM")[0]
            rows.append({
                "slab": name, "beam_MeV": energy, "energy_at_slab_MeV": round(e_in, 2), "thickness_cm": round(t, 4),
                "moliere_fano_hanson_mrad": round(reference, 3), "engine_formula_mrad": round(formula, 3), "dM_mrad": round(dm, 3),
                "formula_over_moliere_percent": round(100 * (formula / reference - 1), 2),
                "dM_over_moliere_percent": round(100 * (dm / reference - 1), 2),
                "constant_that_would_match_MeV": round(18.3 * reference / formula, 2),
            })  # fmt: skip
            print(rows[-1], flush=True)
    with open(os.path.join(HERE, "slab_angles.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
