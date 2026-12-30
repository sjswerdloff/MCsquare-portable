"""What the engine's own scattering formula gives when it is integrated by hand, without the engine.

src/compute_EM_interaction.c, Compute_MS_Fippel: a step s turns the proton by a normally distributed angle of width
18.3 MeV / (p v) x sqrt(s / X0), in a random direction around the track. Seen from one side (the projected angle that the
paper measures) the square of that is halved. Energy loss: the engine's own stopping-power table. No straggling.
"""

import os

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FOLDER = {"lucite": "PMMA", "aluminium": "aluminium"}
RADIATION_LENGTH = {"lucite": 40.549999, "aluminium": 24.0111}  # g/cm2, Material_Properties.dat
PROTON = 938.272046


def stopping(material: str) -> tuple[np.ndarray, np.ndarray]:
    """The table the engine uses: energy (MeV) and stopping power (MeV cm2/g)."""
    a = np.loadtxt(os.path.join(REPO, "Materials", FOLDER[material], "G4_Stop_Pow.dat"))
    return a[:, 0], a[:, 1]


def slab(material: str, energy: float, g_cm2: float, steps: int = 20000) -> tuple[float, float]:
    """Projected exit angle (mrad) and exit energy (MeV) behind a slab of the given mass thickness."""
    e_table, s_table = stopping(material)
    h = g_cm2 / steps
    e, a = energy, 0.0
    for _ in range(steps):
        middle = e - 0.5 * h * np.interp(e, e_table, s_table)
        pv = middle * (middle + 2 * PROTON) / (middle + PROTON)
        a += 0.5 * (18.3 / pv) ** 2 * h / RADIATION_LENGTH[material]
        e -= h * np.interp(middle, e_table, s_table)
    return 1e3 * float(np.sqrt(a)), float(e)


def csda_range(material: str, energy: float) -> float:
    """Range in g/cm2 from the engine's table, down to 0.5 MeV."""
    e_table, s_table = stopping(material)
    e = np.linspace(0.5, energy, 200001)
    y = 1 / np.interp(e, e_table, s_table)
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(e)))
