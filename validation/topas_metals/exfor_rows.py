"""exfor_rows.py FOLDER OUT.txt : the measured (p,non) cross sections between 90 and 260 MeV in a folder of EXFOR tables.

FOLDER holds files downloaded unchanged from https://github.com/IAEA-NDS/exfortables_py (p/<target>/p-non/xs/*.txt),
which tabulates the EXFOR library. Each file is one EXFOR subentry: a header of "#" lines and rows of
incident energy (MeV), its uncertainty, cross section (barn), its uncertainty. This script only reads them as text
(run it with `python3 -I`); it writes one line per row in range:
    target  energy_MeV  sigma_b  error_b  first_author  year  exfor_entry  reference
"""

import sys
from pathlib import Path

LOW_MEV, HIGH_MEV = 90.0, 260.0


def main() -> int:
    """Write the rows in range and print how many files and rows were read."""
    folder, out = Path(sys.argv[1]), Path(sys.argv[2])
    lines, files = [], sorted(folder.glob("*_p-non_*.txt"))
    for path in files:
        meta = {"Entry id": "?", "First author": "?", "Year": "?", "Reference": "?", "Nuclide": "?", "Reaction code": "?"}
        columns = None
        for raw in path.read_text(errors="replace").splitlines():
            if raw.startswith("#"):
                body = raw.lstrip("# ").strip()
                for key, value in meta.items():
                    if body.startswith(key + ":") and value == "?":
                        meta[key] = body.split(":", 1)[1].strip()
                if "E_in_lab(MeV)" in raw:
                    columns = raw.lstrip("# ").split()
                continue
            p = raw.split()
            if len(p) != 4:
                continue
            if columns != ["E_in_lab(MeV)", "dE_in_lab(MeV)", "data(B)", "ddata(B)"]:
                raise SystemExit(f"{path.name}: unexpected columns {columns}")
            energy, sigma, error = float(p[0]), float(p[2]), float(p[3])
            if LOW_MEV <= energy <= HIGH_MEV:
                entry = meta["Entry id"].split()[0]
                lines.append(f"{meta['Nuclide']}\t{energy:g}\t{sigma:g}\t{error:g}\t{meta['First author']}\t{meta['Year']}\t{entry}\t{meta['Reference']}\t{meta['Reaction code']}")
    out.write_text("# target\tenergy_MeV\tsigma_b\terror_b\tfirst_author\tyear\texfor_entry\treference\treaction_code\n" + "\n".join(sorted(lines)) + "\n")
    print(f"{len(files)} files, {len(lines)} rows between {LOW_MEV:g} and {HIGH_MEV:g} MeV")
    return 0


if __name__ == "__main__":
    sys.exit(main())
