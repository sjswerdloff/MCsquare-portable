"""Titanium's nuclear data from calcium's and iron's (issue #170). Usage: make_titanium.py <Materials folder>

ICRU 63 has no titanium. The engine's titanium files were copies of calcium's, cross sections included, so titanium had too
few nuclear interactions. This writes titanium's two cross section files:

- Inelastic: calcium's times (47.867 / 40.078)^(2/3) = 1.1257, because a nucleus's inelastic cross section grows with its
  area. Iron's table is not used: it rises above 150 MeV, against Geant4 and the measurements.
- Elastic: between calcium's and iron's at the same energy, on a straight line of log(cross section) against log(A). In
  these tables elastic scattering grows as A^1.0 to A^1.2, faster than the area (cora-2f1e43dc, review of #184).

The angles, the energies and the numbers of the secondaries stay calcium's: the engine uses them as shapes and as numbers
per interaction. The comparison with Geant4 and measurements: validation/topas_metals/REPORT.md, part B.
Always starts from calcium's and iron's files, so running it twice changes nothing.
"""

import math
import re
import sys
from pathlib import Path

A_CALCIUM, A_TITANIUM, A_IRON = 40.078, 47.867, 55.845
AREA = (A_TITANIUM / A_CALCIUM) ** (2 / 3)
WEIGHT = math.log(A_TITANIUM / A_CALCIUM) / math.log(A_IRON / A_CALCIUM)
BLOCK = re.compile(r"(?m)^(Energy ([\d.]+)[^\n]*\nCross_section )([\d.]+)")
NOTES = {
    "elastic": "# Titanium is not in ICRU 63: cross sections between calcium's and iron's, angles calcium's (validation/titanium/make_titanium.py)\n",
    "inelastic": "# Titanium is not in ICRU 63: calcium's data, every Cross_section x 1.1257 (validation/titanium/make_titanium.py)\n",
}


def at(table: dict[float, float], energy: float) -> float:
    """A table's value; between two rows on a straight line of log against log (iron has no 11, 13, 15, 17 or 19 MeV)."""
    if energy in table:
        return table[energy]
    low, high = max(e for e in table if e < energy), min(e for e in table if e > energy)
    part = math.log(energy / low) / math.log(high / low)
    return table[low] * (table[high] / table[low]) ** part


def main() -> int:
    """Write the two files."""
    if len(sys.argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    root = Path(sys.argv[1])
    for kind, note in NOTES.items():
        name = f"ICRU_Nuclear_{kind}.dat"
        calcium = (root / "calcium" / name).read_text(encoding="utf-8")
        iron = {float(e): float(s) for _, e, s in BLOCK.findall((root / "iron" / name).read_text(encoding="utf-8"))}
        energies = [float(e) for e in re.findall(r"(?m)^Energy ([\d.]+)", calcium)]

        def titanium(match: re.Match[str], kind: str = kind, iron: dict[float, float] = iron) -> str:
            value = float(match[3])
            value = value * (at(iron, float(match[2])) / value) ** WEIGHT if kind == "elastic" else value * AREA
            return f"{match[1]}{value:.6f}"

        text, count = BLOCK.subn(titanium, calcium)
        if count == 0 or count != len(energies):
            print(f"{name}: {len(energies)} energies but {count} cross sections", file=sys.stderr)
            return 1
        (root / "titanium" / name).write_text(note + text, encoding="utf-8")
        print(f"titanium/{name}: {count} cross sections")
    return 0


if __name__ == "__main__":
    sys.exit(main())
