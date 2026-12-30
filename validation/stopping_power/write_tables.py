"""Replace the six faulty G4_Stop_Pow.dat files (issue #176) with Geant4's total stopping power.

Usage: write_tables.py <total.csv from build_and_run.sh> <Materials folder>

The layout is the engine's: 801 rows of energy (MeV) and stopping power (MeV cm2/g), 0 to 400 MeV in steps of 0.5. The row
at 0 MeV can't be calculated and is kept from the file that is replaced.
"""

import csv
import sys
from pathlib import Path

# The engine's folder: the Geant4 material. Brass and boron carbide are Geant4's own (NIST) compounds, because those are
# what the faulty tables were made from; their densities differ slightly, and stopping power per g/cm2 hardly depends on it.
SOURCE = {
    "Ti-6Al-4V": "Ti-6Al-4V",
    "ABS_Resin": "ABS_Resin",
    "Tough_water": "Tough_water",
    "tantalum": "tantalum",
    "Brass": "G4_BRASS",
    "Boron_Carbide": "G4_BORON_CARBIDE",
}
ROWS = 800


def main() -> int:
    """Write the six files; refuse a results file that isn't complete."""
    if len(sys.argv) != 3:
        print(__doc__, file=sys.stderr)
        return 2
    with Path(sys.argv[1]).open(encoding="ascii") as file:
        rows = list(csv.DictReader(file))
    if [float(row["MeV"]) for row in rows] != [0.5 * i for i in range(1, ROWS + 1)]:
        print(f"{sys.argv[1]}: expected {ROWS} rows, 0.5 to 400 MeV", file=sys.stderr)
        return 1
    for folder, column in SOURCE.items():
        path = Path(sys.argv[2]) / folder / "G4_Stop_Pow.dat"
        lines = [path.read_text(encoding="ascii").splitlines()[0]]
        for row in rows:
            value = float(row[column])
            if not 0.5 < value < 1000:  # also refuses NaN
                print(f"{column} at {row['MeV']} MeV: {row[column]} is not a stopping power", file=sys.stderr)
                return 1
            lines.append(f"{float(row['MeV']):.8f}\t {value:.8f}")
        path.write_text("\n".join(lines) + "\n", encoding="ascii")
        print(f"{path}: {len(lines)} rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
