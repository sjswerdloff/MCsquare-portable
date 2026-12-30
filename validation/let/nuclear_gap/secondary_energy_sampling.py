"""secondary_energy_sampling.py ICRU_Nuclear_inelastic.dat [INCIDENT_MEV ...]: how the engine draws a secondary proton's energy.

The file lists, for each incident energy, the emission spectrum (b/MeV) at equally spaced proton energies E_0 = 0 ... E_n.
Compute_Nuclear_Inelastic_proton (src/compute_nuclear_interaction.c) adds the listed values up, draws a uniform number on
the total, finds the interval i..i+1 that holds it (Binary_Search) and places the energy linearly inside that interval. The
chance of the interval E_i..E_i+1 is therefore the listed value at its UPPER end, E_i+1. Read as a curve through the listed
points, the chance should be the area under it: the mean of the values at the two ends. The engine's rule is the same
spectrum moved down by half a grid step. This prints both, without running the engine: it only reads the table.
No physics constant is used here.
"""
import sys


def mean_energy(chance, E):
    """Mean energy when interval i..i+1 of the grid E has the (unnormalised) chance[i] and the energy is uniform inside it."""
    return sum(c * (E[i] + E[i + 1]) / 2 for i, c in enumerate(chance)) / sum(chance)


def proton_spectra(path):
    """{incident energy: (multiplicity, [E], [value])} from the engine's data file."""
    out = {}
    with open(path) as f:
        lines = f.read().splitlines()
    for k, ln in enumerate(lines):
        t = ln.split()
        if t[:1] == ["Energy"]:
            incident = float(t[1])
        if t[:2] == ["Multiplicity", "proton"]:
            mult = float(t[2])
        if t[:2] == ["Differential_cross_section", "proton"]:
            rows = [r.split() for r in lines[k + 2:k + 2 + int(t[2])]]
            out[incident] = (mult, [float(r[0]) for r in rows], [float(r[1]) for r in rows])
    return out


if __name__ == "__main__":
    spectra = proton_spectra(sys.argv[1])
    wanted = [float(x) for x in sys.argv[2:]] or [50.0, 100.0, 150.0]
    print("| incident, MeV | grid step, MeV | protons in the first interval: engine | area under the curve | mean proton energy, MeV: engine | area | difference |\n|---|---|---|---|---|---|---|")
    for inc in wanted:
        mult, E, v = spectra[inc]
        n = len(E)
        step = E[1] - E[0]
        assert all(abs(E[i + 1] - E[i] - step) < 1e-9 for i in range(n - 1)), "grid not uniform"
        engine = [v[i + 1] for i in range(n - 1)]
        area = [(v[i] + v[i + 1]) / 2 for i in range(n - 1)]
        print(f"| {inc:g} | {step:g} | {engine[0] / sum(engine):.3f} | {area[0] / sum(area):.3f} | {mean_energy(engine, E):.2f} | {mean_energy(area, E):.2f} | {mean_energy(engine, E) - mean_energy(area, E):+.2f} |")
