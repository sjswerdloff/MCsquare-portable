"""What a listed energy means in MCsquare's ICRU 63 tables of secondary protons (issue #151): edge or centre of a bin?

Usage: icru_energy_convention.py ICRU_Nuclear_inelastic.dat EVALUATION.endf

Oxygen: Materials/oxygen/ICRU_Nuclear_inelastic.dat with p-008_O_016.endf; carbon the same with p-006_C_012.endf. The
evaluations are in https://www.nndc.bnl.gov/endf-b8.0/zips/ENDF-B-VIII.0_protons.zip. They come from the same LANL
calculations as ICRU 63 (the proton multiplicities are equal), on a finer grid, and say how to read them: each value
holds from its listed energy up to the next (LEP = 1).

The evaluation's spectrum is sampled, moved from the centre-of-mass frame to the laboratory, and binned on the table's
grid with the listed energy taken as lower edge, centre and upper edge. The reading that fits is the table's.
"""

import bisect
import itertools
import math
import random
import re
import sys
from pathlib import Path

INCIDENT_MEV = (100.0, 150.0)
SAMPLES = 2_000_000
# The proton separation energy enters the slope of the angular distribution weakly. 2 and 8 MeV bracket it.
SEPARATION_MEV = (2.0, 8.0)
PROTON = 1001


class EndfSection:
    """One section of an ENDF-6 file, read record by record (six fields of 11 characters on a line)."""

    def __init__(self, path, file_number, section):
        lines = Path(path).read_text(errors="replace").splitlines()
        self.lines = iter([x for x in lines if x[70:72].strip() == str(file_number) and x[72:75].strip() == str(section)])

    def record(self):
        line = next(self.lines)
        return [self.number(line[k : k + 11]) for k in range(0, 66, 11)]

    @staticmethod
    def number(text):
        text = text.replace(" ", "")
        return float(re.sub(r"(?<=[\d.])([+-]\d+)$", r"e\1", text)) if text else 0.0  # ENDF writes 1.5+8 for 1.5e+8

    def values(self, count):
        found = []
        while len(found) < count:
            found += self.record()
        return found[:count]


def evaluation_spectrum(path, incident):
    """Rows (energy in MeV, probability density, pre-equilibrium fraction r) in the centre-of-mass frame, and the target mass."""
    section = EndfSection(path, 6, 5)
    head = section.record()
    for _ in range(int(head[4])):  # one block for each product
        product, _, _, law, ranges, points = section.record()
        section.values(2 * int(ranges))  # two lists, each starting on its own line: how to interpolate the yield,
        section.values(2 * int(points))  # and the yield against incident energy. Not needed here.
        if law != 1:
            continue
        _, _, angular, interpolation, ranges, energies = section.record()
        section.values(2 * int(ranges))
        for _ in range(int(energies)):
            _, energy, _, _, count, rows = section.record()
            data = section.values(int(count))
            width = int(count) // int(rows)
            if product == PROTON and energy == incident * 1e6:
                if (angular, interpolation) != (2, 1):
                    sys.exit("expected Kalbach angles (LANG 2) and a histogram in energy (LEP 1)")
                return [(data[k] / 1e6, data[k + 1], data[k + 2]) for k in range(0, len(data), width)], head[1]
    sys.exit(f"no proton spectrum at {incident} MeV in {path}")


def laboratory_energies(rows, incident, target_mass, separation):
    """Samples the spectrum and Kalbach's angular distribution (Phys. Rev. C 37, 2350, 1988); laboratory energies in MeV."""
    generator = random.Random(5)
    cumulative = [0.0]
    for (low, density, _), (high, _, _) in itertools.pairwise(rows):
        cumulative.append(cumulative[-1] + density * (high - low))
    entrance = incident * target_mass / (1 + target_mass) + separation
    frame = incident / (1 + target_mass) ** 2  # energy of a proton that moves with the centre of mass
    energies = []
    for _ in range(SAMPLES):
        row = min(bisect.bisect_left(cumulative, generator.random() * cumulative[-1], 1), len(rows) - 1) - 1
        energy = rows[row][0] + generator.random() * (rows[row + 1][0] - rows[row][0])
        ratio = (energy * (1 + 1 / target_mass) + separation) / entrance
        x1, x3 = min(entrance, 130) * ratio, min(entrance, 41) * ratio
        slope = 0.04 * x1 + 1.8e-6 * x1**3 + 6.7e-7 * x3**4
        # cosh(slope mu) + r sinh(slope mu) is exp(slope mu) with the weight (1 + r)/2 and exp(-slope mu) with the rest
        uniform = generator.random()
        cosine = 1 + math.log(uniform + (1 - uniform) * math.exp(-2 * slope)) / slope
        if generator.random() > (1 + rows[row][2]) / 2:
            cosine = -cosine
        energies.append(energy + frame + 2 * cosine * math.sqrt(energy * frame))
    return energies


def table_spectrum(path, incident):
    """The table's cross section x multiplicity (b) and its rows (energy in MeV, b/MeV) for secondary protons."""
    text = re.split(r"^Energy (?=[\d.]+\s)", Path(path).read_text(errors="replace"), flags=re.MULTILINE)
    block = next(b for b in text if re.match(rf"{incident:g}\s", b))
    protons = block.split("Differential_cross_section proton")[1].split("Multiplicity")[0]
    fields = [line.split() for line in protons.splitlines()[1:]]  # the first is the rest of the heading
    rows = [(float(f[0]), float(f[1])) for f in fields if len(f) > 5 and f[0] != "#"]
    cross_section = float(re.search(r"Cross_section ([\d.]+)", block)[1])
    return cross_section * float(re.search(r"Multiplicity proton ([\d.]+)", block)[1]), rows


def binned(energies, first_edge, width, count, total):
    counts = [0] * count
    for energy in energies:
        k = math.floor((energy - first_edge) / width)
        if 0 <= k < count:
            counts[k] += 1
    return [c * total / len(energies) / width for c in counts]


def main():
    table_path, evaluation_path = sys.argv[1:]
    for incident in INCIDENT_MEV:
        rows, target_mass = evaluation_spectrum(evaluation_path, incident)
        total, table = table_spectrum(table_path, incident)
        width = table[1][0] - table[0][0]
        listed = [value for _, value in table]
        print(
            f"{incident:g} MeV: the table's rows add up to {sum(listed) * width / total:.3f} of cross section x multiplicity"
        )
        for separation in SEPARATION_MEV:
            energies = laboratory_energies(rows, incident, target_mass, separation)
            print(
                f"  separation energy {separation:g} MeV: mean proton energy in the evaluation {sum(energies) / SAMPLES:.2f} MeV"
            )
            for name, first_edge in (("lower edge", 0.0), ("centre", -width / 2), ("upper edge", -width)):
                model = binned(energies, first_edge, width, len(table), total)
                misfit = math.sqrt(sum((model[k] - listed[k]) ** 2 for k in range(1, 12)) * 11) / sum(listed[1:12])
                # The mean is that of the table read this way: a bin's mean energy is its middle.
                mean = sum((energy + first_edge + width / 2) * value for energy, value in table) / sum(listed)
                print(
                    f"    listed energy = {name:10s}: misfit of rows 1-11 {100 * misfit:4.1f}%, mean of the table {mean:.2f} MeV"
                )


if __name__ == "__main__":
    main()
