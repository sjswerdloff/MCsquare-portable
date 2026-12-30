"""Second stage: slabs again with finer steps than the engine's default D_Max of 2 mm. Writes fine_steps.csv.

    uv run --no-project --with numpy --with scipy python run_fine_steps.py WORK_FOLDER      (the folder of run_all.py)
"""

import os
import sys

from run_all import engine_angles, paper_cases, save

CASES = (
    ("lucite", 100, 1.5, 0.05), ("lucite", 100, 1.5, 0.02), ("lucite", 100, 5.0, 0.05), ("lucite", 160, 2.16, 0.05),
    ("lucite", 160, 5.0, 0.05), ("lucite", 220, 3.0, 0.05), ("lucite", 220, 20.0, 0.05), ("aluminium", 160, 0.7, 0.05),
)  # fmt: skip

if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    work = os.path.abspath(sys.argv[1])
    table = {(p["material"], p["energy_MeV"], p["t_cm"]): p for p in paper_cases()}
    rows = []
    for material, energy, t, d_max in CASES:
        p = table[(material, energy, t)]
        base = engine_angles(p, work)["profile/paper"][0]
        value, error = engine_angles(p, work, d_max=d_max)["profile/paper"]
        rows.append({
            "material": material, "energy_MeV": energy, "t_cm": t, "d_max_cm": d_max, "default_mrad": round(base, 3),
            "fine_mrad": round(value, 3), "fine_error_mrad": round(error, 3),
            "fine_minus_default_percent": round(100 * (value / base - 1), 2),
            "fine_minus_measured_percent": round(100 * (value / p["measured_mrad"] - 1), 2),
        })  # fmt: skip
        print(rows[-1], flush=True)
        save("fine_steps.csv", rows)
