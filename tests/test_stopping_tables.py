"""Every material's stopping power table and electron density, against references that don't use that table (issue #176).

Usage: python3 tests/test_stopping_tables.py [-v] [Materials folder]     -v prints the largest difference of each material

At every row from 10 to 250 MeV:
- an element, water and boron carbide must follow the Bethe formula with its published mean excitation energy;
- a mixture must be the sum of its elements' tables by mass.
The electron density must follow from the composition.

The test then gives itself wrong tables, which it must reject: the fault of #176 (electrons above 100 keV left out), a table
too low over part of the range, one wrong by the same factor everywhere, and another material's table.

Not seen: errors smaller than the limits below (up to 2.5% for a mixture). Not checked: rows below 10 MeV, where a proton has
1.2 mm of water left, and rows above 250 MeV.
"""

import math
import re
import sys
from pathlib import Path

ELECTRON_MASS, PROTON_MASS, BETHE_K = 0.51099895, 938.27209, 0.307075  # MeV, MeV, MeV cm2/mol
AVOGADRO = 6.02214076e23
LOWEST, HIGHEST = 10.0, 250.0  # MeV
# Largest relative differences allowed, set just above what the good tables need (see -v). A mixture's own mean excitation
# energy isn't quite that of its elements (Pyrex 2.1%), and the file for brass leaves out its zinc (2.1%).
SUM_LIMIT, ABOVE_BETHE_LIMIT, DENSITY_LIMIT = 0.025, 0.01, 0.02

# Z, atomic weight, and mean excitation energy in eV (NIST/ICRU 37 and 49, as in Geant4's material database).
ELEMENTS = {
    "hydrogen": (1, 1.008, 19.2), "carbon": (6, 12.011, 81.0), "nitrogen": (7, 14.007, 82.0), "oxygen": (8, 15.999, 95.0),
    "aluminium": (13, 26.982, 166.0), "silicon": (14, 28.085, 173.0), "phosphorus": (15, 30.974, 173.0),
    "calcium": (20, 40.078, 191.0), "titanium": (22, 47.867, 233.0), "iron": (26, 55.845, 286.0), "copper": (29, 63.546, 322.0),
    "tantalum": (73, 180.948, 718.0), "tungsten": (74, 183.84, 727.0), "lead": (82, 207.2, 823.0),
}  # fmt: skip
# Compounds with a published mean excitation energy of their own: Z/A, and that energy in eV (water: ICRU 90, boron carbide: NIST).
# Water matters most, and boron carbide's file lists only carbon, a stand-in for its nuclear data.
COMPOUNDS = {"Water": (10 / 18.015, 78.0), "Boron_Carbide": ((4 * 5 + 6) / (4 * 10.811 + 12.011), 84.7)}
# Ti-6Al-4V's file gives its titanium iron's label (issue #170). Its stopping power is that of titanium. Remove with #170.
RELABELLED = {("Ti-6Al-4V", "9"): "titanium", ("Ti-6Al-4V", "10"): "iron"}

Table = dict[float, float]


def number(text: str, key: str) -> float:
    """The value after a key in Material_Properties.dat."""
    match = re.search(rf"(?m)^{key}\s+([\d.eE+-]+)", text)
    if match is None:
        raise ValueError(f"no {key}")
    return float(match.group(1))


def kinematics(energy: float) -> tuple[float, float, float]:
    """Beta squared, 2 m c2 beta2 gamma2, and the largest energy an electron can get, for a proton; MeV."""
    gamma = 1 + energy / PROTON_MASS
    beta2 = 1 - 1 / gamma**2
    momentum2 = 2 * ELECTRON_MASS * beta2 * gamma**2
    return beta2, momentum2, momentum2 / (1 + 2 * gamma * ELECTRON_MASS / PROTON_MASS + (ELECTRON_MASS / PROTON_MASS) ** 2)


def bethe(energy: float, z_over_a: float, excitation_ev: float) -> float:
    """Total electronic stopping power of a proton, MeV cm2/g; no shell or density correction."""
    beta2, momentum2, largest = kinematics(energy)
    return BETHE_K * z_over_a / beta2 * (0.5 * math.log(momentum2 * largest / (excitation_ev * 1e-6) ** 2) - beta2)


def fast_electrons(energy: float, z_over_a: float, cut: float) -> float:
    """The part of the stopping power that goes to electrons above the cut (MeV)."""
    beta2, _, largest = kinematics(energy)
    if largest <= cut:
        return 0.0
    return BETHE_K * z_over_a / (2 * beta2) * (math.log(largest / cut) - beta2 * (1 - cut / largest))


def below_bethe_limit(energy: float, z: float) -> float:
    """How far a good table may lie below the plain Bethe formula.

    The formula leaves out the shell correction, which lowers the stopping power, most for heavy elements at low energy.
    The shape is a fit just outside the engine's 14 element tables: 8% for lead at 10 MeV, 2% for copper at 250.
    """
    return 0.015 + 0.0075 * math.sqrt(z) * (10.0 / energy) ** 0.6


class Materials:
    """The materials of one folder."""

    def __init__(self, root: Path) -> None:
        """Read list.dat and every material's properties and table."""
        listing = (root / "list.dat").read_text(encoding="utf-8", errors="replace")
        self.labels = dict(re.findall(r"(?m)^(\d+)\s+(\S+)", listing))
        self.properties = {
            name: (root / name / "Material_Properties.dat").read_text(encoding="utf-8", errors="replace")
            for name in self.labels.values()
        }
        self.tables = {name: self.read(root / name / "G4_Stop_Pow.dat") for name in self.labels.values()}

    @staticmethod
    def read(path: Path) -> Table:
        """One stopping power file."""
        rows = [tuple(map(float, line.split())) for line in path.read_text(encoding="ascii").splitlines()]
        if [row[0] for row in rows] != [0.5 * i for i in range(801)] or not all(math.isfinite(v) and v >= 0 for _, v in rows):
            raise ValueError(f"{path}: not 801 finite values, 0 to 400 MeV in steps of 0.5")
        return dict(rows)

    def parts(self, name: str) -> dict[str, float]:
        """A mixture's elements and their fractions by mass; empty for an element or a compound."""
        if name in COMPOUNDS:
            return {}
        found = re.findall(r"(?m)^Mixture_Component\s+(\d+)\s+\S+\s+([\d.]+)", self.properties[name])
        parts: dict[str, float] = {}
        for label, percent in found:
            element = RELABELLED.get((name, label), self.labels[label])
            parts[element] = parts.get(element, 0.0) + float(percent) / 100
        if found and abs(sum(parts.values()) - 1) > 0.005:
            raise ValueError(f"{name}: its parts add up to {sum(parts.values()):.4f}")
        return parts

    def z_over_a(self, name: str) -> float:
        """Electrons per unit of mass, from the composition."""
        if name in COMPOUNDS:
            return COMPOUNDS[name][0]
        return sum(ELEMENTS[e][0] / ELEMENTS[e][1] * f for e, f in (self.parts(name) or {name: 1.0}).items())

    def difference(self, name: str, table: Table) -> tuple[float, float, float]:
        """The relative difference from the reference that is largest for its limit, its energy, and that limit."""
        parts = self.parts(name)
        worst = (0.0, LOWEST, SUM_LIMIT)
        for energy, stopping in table.items():
            if not LOWEST <= energy <= HIGHEST:
                continue
            if parts:
                difference = stopping / sum(self.tables[element][energy] * fraction for element, fraction in parts.items()) - 1
                limit = SUM_LIMIT
            else:
                z, excitation = (6.0, COMPOUNDS[name][1]) if name in COMPOUNDS else (ELEMENTS[name][0], ELEMENTS[name][2])
                difference = stopping / bethe(energy, self.z_over_a(name), excitation) - 1
                limit = ABOVE_BETHE_LIMIT if difference > 0 else below_bethe_limit(energy, z)
            if abs(difference) / limit > abs(worst[0]) / worst[2]:
                worst = (difference, energy, limit)
        return worst

    def faults(self, name: str, table: Table) -> list[str]:
        """What is wrong with one material holding this table."""
        wrong = []
        density = number(self.properties[name], "Electron_Density") / number(self.properties[name], "Density") / AVOGADRO
        if abs(density / self.z_over_a(name) - 1) > DENSITY_LIMIT:
            wrong.append(f"electron density is {density / self.z_over_a(name):.3f} times the one from its composition")
        difference, energy, limit = self.difference(name, table)
        if abs(difference) > limit:
            reference = "the sum of its elements" if self.parts(name) else "the Bethe formula"
            wrong.append(f"stopping power at {energy:g} MeV differs by {difference:+.1%} from {reference}; the limit is {limit:.1%}")
        return wrong


def wrong_tables(materials: Materials) -> dict[str, tuple[str, Table]]:
    """Tables that must be rejected: a description, and the material and the table it would hold."""
    cases = {}
    for name in ("Water", "Ti-6Al-4V", "copper", "Boron_Carbide"):
        good, z_over_a = materials.tables[name], materials.z_over_a(name)
        cases[f"{name} without electrons above 100 keV"] = (name, {e: s - fast_electrons(e, z_over_a, 0.1) if e else s for e, s in good.items()})
        cases[f"{name} 30% too low from 60 to 190 MeV"] = (name, {e: s * (0.7 if 60 <= e <= 190 else 1) for e, s in good.items()})
        cases[f"{name} 4% too low everywhere"] = (name, {e: s * 0.96 for e, s in good.items()})
        cases[f"{name} 4% too high everywhere"] = (name, {e: s * 1.04 for e, s in good.items()})
    cases["titanium holding carbon's table"] = ("titanium", materials.tables["carbon"])
    cases["tantalum without electrons above 100 keV"] = (
        "tantalum",
        {e: s - fast_electrons(e, materials.z_over_a("tantalum"), 0.1) if e else s for e, s in materials.tables["tantalum"].items()},
    )
    return cases


def main() -> int:
    """Check every material in list.dat, then the test itself."""
    arguments = [a for a in sys.argv[1:] if a != "-v"]
    root = Path(arguments[0]) if arguments else Path(__file__).resolve().parent.parent / "Materials"
    materials = Materials(root)
    if len(materials.labels) < 79:
        print(f"FAIL: only {len(materials.labels)} materials in {root / 'list.dat'}")
        return 1
    failures = 0
    for label, name in materials.labels.items():
        if "-v" in sys.argv:
            worst, at, limit = materials.difference(name, materials.tables[name])
            print(f"{label:>3} {name:28s} {worst:+.2%} at {at:g} MeV, limit {limit:.1%}")
        for line in materials.faults(name, materials.tables[name]):
            print(f"FAIL: {label} {name}: {line}")
            failures += 1
    cases = wrong_tables(materials)
    for description, (name, table) in cases.items():
        if not materials.faults(name, table):
            print(f"FAIL: this test accepts a wrong table: {description}")
            failures += 1
    print(f"{len(materials.labels)} materials and {len(cases)} wrong tables checked, {failures} faults")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
