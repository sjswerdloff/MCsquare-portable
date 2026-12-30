"""Every material's stopping power table and electron density, against physics that doesn't use the table.

Usage: python3 tests/test_stopping_tables.py [Materials folder]

1. Shape. The Bethe formula with the material's electron density is fitted to the table at 10 MeV, by its mean excitation
   energy, and must then give the table at 200 MeV. Issue #176: six tables left out the knock-on electrons above 100 keV,
   which the engine takes out itself. They were right at 10 MeV and 8 to 11% low at 200.
2. Electron density. It must follow from the composition.

What it can't see: a table that is wrong by the same factor at every energy, up to the size the fitted excitation energy
can absorb. That is why the fitted value has limits too.
"""

import math
import re
import sys
from pathlib import Path

ELECTRON_MASS, PROTON_MASS, BETHE_K = 0.51099895, 938.27209, 0.307075  # MeV, MeV, MeV cm2/mol
AVOGADRO = 6.02214076e23
SHAPE_LIMIT, DENSITY_LIMIT = 0.03, 0.02
# The real values run from 19 eV (hydrogen) to 823 eV (lead); the fit at 10 MeV, without shell correction, lies higher.
EXCITATION_LIMITS_EV = (15.0, 1100.0)

# Z and atomic weight of the elements that the engine's materials are made of.
ELEMENTS = {
    "hydrogen": (1, 1.008), "carbon": (6, 12.011), "nitrogen": (7, 14.007), "oxygen": (8, 15.999), "aluminium": (13, 26.982),
    "silicon": (14, 28.085), "phosphorus": (15, 30.974), "calcium": (20, 40.078), "titanium": (22, 47.867), "iron": (26, 55.845),
    "copper": (29, 63.546), "tungsten": (74, 183.84), "tantalum": (73, 180.948), "lead": (82, 207.2),
}  # fmt: skip
# Its component (carbon) only stands in for its nuclear data; its electron density is that of B4C.
FORMULAS = {"Boron_Carbide": (4 * 5 + 6) / (4 * 10.811 + 12.011)}


def number(text: str, key: str) -> float:
    """The value after a key in Material_Properties.dat."""
    match = re.search(rf"(?m)^{key}\s+([\d.eE+-]+)", text)
    if match is None:
        raise ValueError(f"no {key}")
    return float(match.group(1))


def bethe(energy: float, z_over_a: float, excitation: float) -> float:
    """Total electronic stopping power of a proton, MeV cm2/g; energies in MeV; no shell or density correction."""
    gamma = 1 + energy / PROTON_MASS
    beta2 = 1 - 1 / gamma**2
    momentum2 = 2 * ELECTRON_MASS * beta2 * gamma**2
    largest = momentum2 / (1 + 2 * gamma * ELECTRON_MASS / PROTON_MASS + (ELECTRON_MASS / PROTON_MASS) ** 2)
    return BETHE_K * z_over_a / beta2 * (0.5 * math.log(momentum2 * largest / excitation**2) - beta2)


def fit_excitation(stopping: float, energy: float, z_over_a: float) -> float:
    """The mean excitation energy (MeV) that gives this stopping power."""
    low, high = 1e-7, 1e-2
    for _ in range(80):
        middle = math.sqrt(low * high)
        low, high = (middle, high) if bethe(energy, z_over_a, middle) > stopping else (low, middle)
    return low


def check(root: Path, labels: dict[str, str], name: str) -> list[str]:
    """What is wrong with one material, one line each."""
    text = (root / name / "Material_Properties.dat").read_text(encoding="utf-8", errors="replace")
    z_over_a = number(text, "Electron_Density") / number(text, "Density") / AVOGADRO
    wrong = []

    parts = re.findall(r"(?m)^Mixture_Component\s+(\d+)\s+\S+\s+([\d.]+)", text)
    if name in FORMULAS:
        expected = FORMULAS[name]
    elif parts:
        expected = sum(ELEMENTS[labels[label]][0] / ELEMENTS[labels[label]][1] * float(percent) / 100 for label, percent in parts)
    else:
        expected = ELEMENTS[name][0] / ELEMENTS[name][1]
    if abs(z_over_a / expected - 1) > DENSITY_LIMIT:
        wrong.append(f"electron density is {z_over_a / expected:.3f} times the one from its composition")

    table = {}
    for line in (root / name / "G4_Stop_Pow.dat").read_text(encoding="ascii").splitlines():
        energy, stopping = map(float, line.split())
        table[energy] = stopping
    if len(table) != 801 or not all(math.isfinite(v) and v >= 0 for v in table.values()):
        return [*wrong, "stopping power table is not 801 finite values"]
    excitation = fit_excitation(table[10.0], 10.0, expected)
    if not EXCITATION_LIMITS_EV[0] < excitation * 1e6 < EXCITATION_LIMITS_EV[1]:
        wrong.append(f"stopping power at 10 MeV needs a mean excitation energy of {excitation * 1e6:.0f} eV")
    shape = table[200.0] / bethe(200.0, expected, excitation)
    if abs(shape - 1) > SHAPE_LIMIT:
        wrong.append(f"stopping power at 200 MeV is {shape:.3f} times the one that follows from 10 MeV")
    return wrong


def main() -> int:
    """Check every material in list.dat."""
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent / "Materials"
    labels = dict(re.findall(r"(?m)^(\d+)\s+(\S+)", (root / "list.dat").read_text(encoding="utf-8", errors="replace")))
    if len(labels) < 79:
        print(f"FAIL: only {len(labels)} materials in {root / 'list.dat'}")
        return 1
    failures = 0
    for label, name in labels.items():
        for line in check(root, labels, name):
            print(f"FAIL: {label} {name}: {line}")
            failures += 1
    print(f"{len(labels)} materials checked, {failures} faults")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
