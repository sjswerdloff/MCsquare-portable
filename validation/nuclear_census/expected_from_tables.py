"""What one primary proton does in water, from the engine's data tables alone: no steps and no random numbers.

    python3 expected_from_tables.py [MATERIALS_DIR]      (standard library only)

F_k(T) is the mean number of events of kind k that a proton of energy T still has ahead of it (or its remaining path):

    dF_k/dT = [ s_k - s_inel F_k - s_H (F_k(T) - mean of F_k over 0..T) ] / S

with s the cross sections per cm and S the total stopping power. An inelastic interaction ends the proton. After an elastic
collision with hydrogen its energy is uniform between 0 and T. Neglected: straggling, and the energy an oxygen nucleus takes
away in an elastic collision.

"as the engine" repeats it with the engine's own handling between 7 and 8 MeV (issue #154, item 2): its table of totals has
an empty row at 7 MeV, so the total climbs in a straight line from zero there to its value at 8 MeV, and an elastic collision is
chosen before an inelastic one.

How close is close enough: a transport code on these tables should agree whatever its steps, but not exactly. The C itself is
up to 0.25% below on hydrogen and inelastic, and up to 0.4% below on oxygen elastic with its own 7 to 8 MeV handling. So look
for a fault when a count is off by 0.5% or more and by several standard errors, not below that.
"""

import math
import re
import sys
from bisect import bisect_right
from pathlib import Path

ME, MP, RE, N_AVO = 0.5109989, 938.272046, 2.8179403e-13, 6.0221415e23  # src/include/define.h; MeV and cm
TE_MIN, E_CUT, STEP = 0.05, 0.5, 0.02  # the engine's defaults for Te_Min and E_Cut_Pro; energy step of the integration, MeV
NAMES = ("hydrogen", "oxygen elastic", "inelastic", "path, cm", "hard ionisations")
# Per primary proton, from results.md: the C, 10 runs of 1e6.
CENSUS = {100: (0.02877, 0.22789, 0.08920), 150: (0.04065, 0.25110, 0.15796), 200: (0.05202, 0.25455, 0.23684)}


def value(path: Path, key: str) -> float:
    return float(re.search(rf"(?m)^{key}\s+([\d.eE+-]+)", path.read_text(errors="replace")).group(1))


def cross_sections(path: Path) -> list[tuple[float, float]]:
    found = re.findall(r"(?m)^Energy\s+([\d.]+).*\n\s*Cross_section\s+([\d.eE+-]+)", path.read_text(errors="replace"))
    return [(float(e), float(s)) for e, s in found]


def at(table: list[tuple[float, float]], x: float) -> float:
    i = min(max(bisect_right(table, (x, math.inf)) - 1, 0), len(table) - 2)
    (a, fa), (b, fb) = table[i], table[i + 1]
    return fa + (fb - fa) * (x - a) / (b - a)


class Water:
    def __init__(self, materials: Path) -> None:
        text = (materials / "Water/G4_Stop_Pow.dat").read_text(errors="replace")
        self.stop = [(float(a), float(b)) for a, b in re.findall(r"(?m)^\s*([\d.]+)\s+([\d.eE+-]+)", text)]
        self.elastic = cross_sections(materials / "oxygen/ICRU_Nuclear_elastic.dat")
        self.inelastic = cross_sections(materials / "oxygen/ICRU_Nuclear_inelastic.dat")
        properties = (materials / "Water/Material_Properties.dat").read_text(errors="replace")
        share = {n: float(f) / 100 for n, f in re.findall(r"(?m)^Mixture_Component\s+\d+\s+(\w+)\s+([\d.]+)", properties)}
        self.hydrogen = share["hydrogen"]
        self.per_barn = share["oxygen"] * N_AVO * 1e-24 / value(materials / "oxygen/Material_Properties.dat", "Atomic_Weight")
        self.electrons = value(materials / "Water/Material_Properties.dat", "Electron_Density")

    def nuclear(self, t: float) -> tuple[float, float, float]:
        """Per cm: elastic on hydrogen (total_Nuclear_cross_section's formula), elastic and inelastic on oxygen."""
        hydrogen = self.hydrogen * (0.315 * t**-1.126 + 3.78e-6 * t) / 0.1119 if t > 10 else 0.0
        if t < 7:
            return hydrogen, 0.0, 0.0
        return hydrogen, self.per_barn * at(self.elastic, t), self.per_barn * at(self.inelastic, t)

    def nuclear_as_engine(self, t: float) -> tuple[float, float, float]:
        """The same with the engine's straight line from zero at 7 MeV to the total at 8 MeV, elastic chosen first."""
        hydrogen, elastic, inelastic = self.nuclear(t)
        if not 7 <= t < 8:
            return hydrogen, elastic, inelastic
        total = (t - 7) * sum(self.nuclear(8.0))
        return hydrogen, min(elastic, total), min(inelastic, max(0.0, total - elastic))

    def hard_ionisation(self, t: float) -> float:
        """Per cm, energy transfers above TE_MIN: cross_section_ionization's formula."""
        e = t + MP
        g = e / MP
        beta2 = 1 - 1 / g**2
        most = 2 * ME * MP**2 * (g * g - 1) / (MP**2 + ME**2 + 2 * g * ME * MP)
        if most <= TE_MIN:
            return 0.0
        shape = (1 / TE_MIN - 1 / most) - beta2 / most * math.log(most / TE_MIN) + (most - TE_MIN) / (2 * e * e)
        return 2 * math.pi * RE**2 * ME * self.electrons / beta2 * shape


def expected(water: Water, beam: float, nuclear: bool = True, as_engine: bool = False) -> list[float]:
    rates = water.nuclear_as_engine if as_engine else water.nuclear
    f, area = [0.0] * len(NAMES), [0.0] * len(NAMES)  # area: the integral of F from 0 to T
    for i in range(round(E_CUT / STEP), round(beam / STEP)):
        t = (i + 0.5) * STEP
        s_h, s_e, s_i = rates(t) if nuclear else (0.0, 0.0, 0.0)
        own = (s_h, s_e, s_i, 1.0, water.hard_ionisation(t))
        for k, s_k in enumerate(own):
            new = f[k] + STEP * (s_k - s_i * f[k] - s_h * (f[k] - area[k] / t)) / at(water.stop, t)
            area[k] += STEP * (f[k] + new) / 2
            f[k] = new
    return f


def main() -> None:
    default = Path(__file__).resolve().parents[2] / "Materials"
    water = Water(Path(sys.argv[1]) if len(sys.argv) > 1 else default)
    print("| Water, per primary proton | " + " | ".join(NAMES) + " |\n|" + "---|" * (len(NAMES) + 1))
    for beam, census in CENSUS.items():
        on, off, engine = expected(water, beam), expected(water, beam, nuclear=False), expected(water, beam, as_engine=True)
        print(f"| {beam} MeV, tables | " + " | ".join(f"{v:.5f}" for v in on) + " |")
        print(f"| {beam} MeV, the C | " + " | ".join(f"{v:.5f}" for v in census) + " | | |")
        print(f"| {beam} MeV, C / tables | " + " | ".join(f"{c / v:.4f}" for c, v in zip(census, on)) + " | | |")
        print(f"| {beam} MeV, tables as the engine | " + " | ".join(f"{v:.5f}" for v in engine) + " |")
        print(f"| {beam} MeV, C / tables as the engine | " + " | ".join(f"{c / v:.4f}" for c, v in zip(census, engine)) + " | | |")
        print(f"| {beam} MeV, tables, nuclear off | | | | {off[3]:.5f} | {off[4]:.5f} |")


if __name__ == "__main__":
    main()
