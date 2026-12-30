"""Every element's nuclear elastic cross section, against its own angular table (issues #177 and #241).

Usage: python3 tests/test_elastic_tables.py [Materials folder]            Standard library only.
       python3 tests/test_elastic_tables.py --write ELEMENT [Materials folder]   puts the table's sum into the element's file

The engine takes the number of elastic collisions from the listed cross section, and every angle from the table below it,
which starts at 5 degrees. So the two must count the same angles. The listed value is the table's sum: a trapezoid over the
cosine of the angle, times 2 pi. ICRU 63's values for ten elements follow this within 0.33%, which is the rounding of the table.

The test then gives itself wrong values, which it must reject: 1% too high at one energy, and the old values of phosphorus and
copper at 100 MeV, which counted from 2.5 degrees.

Not seen: a table that is wrong together with its cross section.
"""

import math
import re
import sys
from itertools import pairwise
from pathlib import Path

LIMIT = 0.004
# Titanium has calcium's angles with a cross section between calcium's and iron's, on purpose: see Materials/titanium/README.txt.
OWN_RULE = {"titanium"}
ELEMENTS = {"aluminium", "calcium", "carbon", "copper", "iron", "lead", "nitrogen", "oxygen", "phosphorus", "silicon", "tantalum",
            "titanium", "tungsten"}  # fmt: skip
OLD_VALUES_AT_100_MEV = {"phosphorus": 1.231, "copper": 4.393}


def read(path: Path) -> list[tuple[float, float, list[tuple[float, float]]]]:
    """(energy in MeV, listed cross section in barn, [(angle in degrees, barn per steradian)]) for each energy of a file."""
    blocks = re.split(r"^Energy\s+", path.read_text(encoding="utf-8"), flags=re.MULTILINE)[1:]
    out = []
    for block in blocks:
        listed = re.search(r"^Cross_section\s+(\S+)", block, re.MULTILINE)
        rows = [(float(a), float(b)) for a, b in re.findall(r"^\s*(\d\S*)\s+(\d\S*)\s*$", block.split("\n", 1)[1], re.MULTILINE)]
        if listed is None or len(rows) < 2 or rows != sorted(rows) or rows[0][0] != 5 or rows[-1][0] != 180:
            raise SystemExit(f"FAIL: {path}: no cross section, or no table from 5 to 180 degrees, at {block.split()[0]} MeV")
        out.append((float(block.split()[0]), float(listed.group(1)), rows))
    return out


def table_sum(rows: list[tuple[float, float]]) -> float:
    """The cross section, in barn, of all the angles in the table."""
    total = 0.0
    for (a, x), (b, y) in pairwise(rows):
        total += 0.5 * (x + y) * (math.cos(math.radians(a)) - math.cos(math.radians(b)))
    return 2 * math.pi * total


def differences(blocks: list[tuple[float, float, list[tuple[float, float]]]]) -> list[str]:
    """One line for each energy where the listed value is not the table's sum."""
    return [f"{energy:g} MeV: listed {listed:g} b, its table {table_sum(rows):g} b"
            for energy, listed, rows in blocks if not abs(listed / table_sum(rows) - 1) <= LIMIT]  # fmt: skip


def write(path: Path) -> None:
    """Replaces every listed cross section of a file by its table's sum; changes nothing else."""
    sums = iter([table_sum(rows) for _, _, rows in read(path)])
    text = path.read_text(encoding="utf-8")
    path.write_text(re.sub(r"^(Cross_section\s+)\S+", lambda m: f"{m.group(1)}{next(sums):.6f}", text, flags=re.MULTILINE), encoding="utf-8")


def main(arguments: list[str]) -> int:
    """Checks every element, then that the check can fail."""
    if arguments[:1] == ["--write"]:
        write(Path(arguments[2] if len(arguments) > 2 else "Materials") / arguments[1] / "ICRU_Nuclear_elastic.dat")
        return 0
    materials = Path(arguments[0] if arguments else "Materials")
    files = {path.parent.name: path for path in sorted(materials.glob("*/ICRU_Nuclear_elastic.dat"))}
    failed = 0
    if set(files) != ELEMENTS:
        print(f"FAIL: elements with an elastic table: {sorted(set(files) ^ ELEMENTS)} missing or not known to this test")
        failed = 1
    for name in sorted(set(files) - OWN_RULE):
        wrong = differences(read(files[name]))
        print(f"{'FAIL' if wrong else 'PASS'}: {name}" + "".join(f"\n    {line}" for line in wrong[:5]))
        failed |= bool(wrong)
    for name, old in OLD_VALUES_AT_100_MEV.items():
        blocks = read(files[name])
        at = next(i for i, block in enumerate(blocks) if block[0] == 100)
        for what, value in (("1% too high", 1.01 * table_sum(blocks[at][2])), ("the old value", old)):
            changed = [*blocks[:at], (100.0, value, blocks[at][2]), *blocks[at + 1 :]]
            if len(differences(changed)) != len(differences(blocks)) + 1:
                print(f"FAIL: {name} with {what} at 100 MeV was not rejected")
                failed = 1
    print("FAIL" if failed else "PASS: every listed cross section fits its angular table, and wrong ones are rejected")
    return int(failed)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
