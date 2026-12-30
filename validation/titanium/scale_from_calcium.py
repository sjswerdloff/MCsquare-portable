"""Titanium's nuclear data from calcium's (issue #170). Usage: scale_from_calcium.py <Materials folder>

ICRU 63 has no titanium. The engine's titanium files were copies of calcium's, cross sections included, so titanium had
too few nuclear interactions. A nucleus's cross section grows with its area, A^(2/3), so this multiplies every
Cross_section in titanium's elastic and inelastic files by (47.867 / 40.078)^(2/3) = 1.1257. The angles, the energies and
the numbers of the secondaries stay calcium's: the engine uses them as shapes and as numbers per interaction.

Why calcium and not iron, and how it compares with Geant4 and with measurements: validation/topas_metals/REPORT.md, B.
Always starts from calcium's files, so running it twice changes nothing.
"""

import re
import sys
from pathlib import Path

FACTOR = (47.867 / 40.078) ** (2 / 3)
NOTE = "# Titanium is not in ICRU 63: calcium's data, every Cross_section x 1.1257 (validation/titanium/scale_from_calcium.py)\n"


def main() -> int:
    """Write the two files."""
    if len(sys.argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    root = Path(sys.argv[1])
    for name in ("ICRU_Nuclear_elastic.dat", "ICRU_Nuclear_inelastic.dat"):
        text = (root / "calcium" / name).read_text(encoding="utf-8")
        energies = len(re.findall(r"(?m)^Energy ", text))
        scaled, count = re.subn(r"(?m)^(Cross_section )([\d.]+)", lambda m: f"{m[1]}{float(m[2]) * FACTOR:.6f}", text)
        if count == 0 or count != energies:
            print(f"{name}: {energies} energies but {count} cross sections", file=sys.stderr)
            return 1
        (root / "titanium" / name).write_text(NOTE + scaled, encoding="utf-8")
        print(f"titanium/{name}: {count} cross sections scaled")
    return 0


if __name__ == "__main__":
    sys.exit(main())
