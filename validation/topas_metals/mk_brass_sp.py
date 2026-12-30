"""mk_brass_sp.py MATERIALS_DIR OUT_DIR : a what-if copy of Materials/ whose brass stopping power is the sum of its parts.

Materials/Brass/G4_Stop_Pow.dat is 4 to 8% below the mass-weighted sum of the engine's own copper and lead tables
(found in this study, when the range behind brass came out 7 mm longer than TOPAS's). OUT_DIR is a full copy of
MATERIALS_DIR in which that one file is replaced by 0.8637729 x copper + 0.1362271 x lead (Bragg's additivity rule,
the fractions of Brass/Material_Properties.dat). Used only by the "SP" engine arms, in the Studio folder. Nothing in
the repository is changed. Prints the ratio of the old table to the new at a few energies.
"""

import shutil
import sys
from pathlib import Path

import numpy as np


def main() -> int:
    """Write the copy; refuse to overwrite one."""
    src, out = Path(sys.argv[1]), Path(sys.argv[2])
    fractions = {}
    for line in (src / "Brass" / "Material_Properties.dat").read_text().splitlines():
        p = line.split()
        if p and p[0] == "Mixture_Component":
            fractions[p[2]] = float(p[3]) / 100.0
    if set(fractions) != {"copper", "lead"} or abs(sum(fractions.values()) - 1.0) > 1e-6:
        raise SystemExit(f"unexpected brass composition {fractions}")
    tables = {m: np.loadtxt(src / m / "G4_Stop_Pow.dat") for m in ("Brass", "copper", "lead")}
    energy = tables["Brass"][:, 0]
    if not all(np.array_equal(t[:, 0], energy) for t in tables.values()):
        raise SystemExit("the three tables are not on the same energies")
    new = sum(fractions[m] * tables[m][:, 1] for m in fractions)
    shutil.copytree(src, out)  # fails if OUT_DIR exists
    with open(out / "Brass" / "G4_Stop_Pow.dat", "w", newline="\n") as f:
        f.writelines(f"{e:.8f}\t {s:.8f}\n" for e, s in zip(energy, new))
    for e in (50.0, 100.0, 150.0, 200.0, 250.0):
        i = int(np.argmin(np.abs(energy - e)))
        print(f"{e:.0f} MeV: Brass file {tables['Brass'][i, 1]:.4f}, copper and lead summed {new[i]:.4f} MeV cm2/g, ratio {tables['Brass'][i, 1] / new[i]:.4f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
