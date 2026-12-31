"""Beam width from multiple scattering, calculated without the engine, for a stack of flat layers.

Two scattering powers T (the growth of the mean square projected angle for each cm), both put through the same
Fermi-Eyges integrals:

  engine   the engine's formula: T = 1/2 (18.3 MeV / pv)^2 / X0, X0 the radiation length in the engine's material file
           (src/compute_EM_interaction.c, Compute_MS_Fippel; the 1/2 turns a space angle into a projected one).
  dM       the INDEPENDENT reference: Gottschalk's "differential Moliere" scattering power,
           T = f_dM (15.0 MeV / pv)^2 / X_S, a fit to Moliere theory with Fano's correction and Hanson's Gaussian width.
           B. Gottschalk, "On the scattering power of radiotherapy protons", Med. Phys. 37, 352 (2010),
           arXiv:0908.1413: Eq. 23 and 25 (scattering length X_S), Eq. 39 and 40 (T_dM and f_dM).

Fermi-Eyges moments (B. Gottschalk, "Techniques of proton radiotherapy: transport theory", arXiv:1204.4470, Eq. 21-23
and 54-56): A0 = <angle^2>, A1 = <x angle>, A2 = <x^2>. The width of the beam at depth z is sqrt(A2).

Energy against depth comes from the engine's own stopping-power tables, so that only the scattering differs.
Not included: energy straggling, nuclear interactions, and the fact that an energy map weights protons by energy loss.
"""

import os

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PROTON = 938.272046  # MeV
ALPHA = 1 / 137.035999
AVOGADRO = 6.02214076e23
R_ELECTRON = 2.8179403e-13  # cm
E_S = 15.0  # MeV, Gottschalk (2010) Eq. 19
ENGINE_CONSTANT = 18.3  # MeV, CONST_MS_Fippel

# Folder in Materials/, density (g/cm3), and the elements as (Z, A, fraction by mass).
MATERIALS: dict[str, tuple[str, float, tuple[tuple[int, float, float], ...]]] = {
    "water": ("Water", 1.0, ((1, 1.008, 0.111894), (8, 15.999, 0.888106))),
    "lucite": ("PMMA", 1.19, ((1, 1.008, 0.080538), (6, 12.011, 0.599848), (8, 15.999, 0.319614))),
    "titanium": ("titanium", 4.54, ((22, 47.867, 1.0),)),
    "aluminium": ("aluminium", 2.70, ((13, 26.982, 1.0),)),
    "copper": ("copper", 8.96, ((29, 63.546, 1.0),)),
    "lead": ("lead", 11.35, ((82, 207.2, 1.0),)),
}


def pv(energy: np.ndarray | float) -> np.ndarray | float:
    """Momentum times speed (MeV) of a proton of the given kinetic energy (MeV)."""
    return energy * (energy + 2 * PROTON) / (energy + PROTON)


def stopping(material: str) -> tuple[np.ndarray, np.ndarray]:
    """The engine's table: energy (MeV) and mass stopping power (MeV cm2/g)."""
    a = np.loadtxt(os.path.join(REPO, "Materials", MATERIALS[material][0], "G4_Stop_Pow.dat"))
    return a[:, 0], a[:, 1]


def radiation_length(material: str) -> float:
    """Radiation length (g/cm2) as the engine reads it from Material_Properties.dat."""
    with open(os.path.join(REPO, "Materials", MATERIALS[material][0], "Material_Properties.dat")) as f:
        for line in f:
            if line.startswith("Radiation_Length"):
                return float(line.split()[1])
    raise ValueError(f"no Radiation_Length for {material}")


def scattering_length(material: str) -> float:
    """Gottschalk's scattering length X_S (g/cm2): Eq. 23 for each element, Eq. 25 (Bragg rule) for the compound."""
    inverse = 0.0
    for z, a, w in MATERIALS[material][2]:
        inverse += w * ALPHA * AVOGADRO * R_ELECTRON**2 * z**2 / a * (2 * np.log(33219 * (a * z) ** (-1 / 3)) - 1)
    return 1 / inverse


def f_dm(pv_here: float, pv_start: float) -> float:
    """Gottschalk (2010) Eq. 40: the single-scattering correction. It depends on how far pv has fallen from its start."""
    lost = np.log10(max(1 - (pv_here / pv_start) ** 2, 1e-12))
    return max(0.5244 + 0.1975 * lost + 0.2320 * np.log10(pv_here) - 0.0098 * np.log10(pv_here) * lost, 0.0)


def csda_range(material: str, energy: float) -> float:
    """Range (g/cm2) from the engine's table, from 0.5 MeV up."""
    e_table, s_table = stopping(material)
    e = np.linspace(0.5, energy, 200001)
    y = 1 / np.interp(e, e_table, s_table)
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(e)))


def transport(layers: list[tuple[str | None, float]], energy: float, formula: str, step_g_cm2: float = 0.002) -> dict[str, np.ndarray]:
    """Carries an ideal pencil beam through the layers. Returns depth z (cm), energy E and the moments A0, A1, A2.

    layers: (material or None for empty space, thickness in cm), from upstream to downstream.
    formula: "engine" or "dM" (see the top of this file); "IC" and "FR" are the two simple formulas of Gottschalk (2010)
    (Eq. 24 and Eq. 20), used only to check this code against his Table 4.
    Midpoint rule; each layer has at least 400 steps. A proton below 1 MeV stops: the rest of the stack is not followed.
    """
    pv_start = float(pv(energy))
    e, z, a0, a1, a2 = float(energy), 0.0, 0.0, 0.0, 0.0
    out = [(z, e, a0, a1, a2)]
    for material, thickness in layers:
        if material is None:
            n, density = 1, 0.0
        else:
            density = MATERIALS[material][1]
            n = max(400, int(np.ceil(thickness * density / step_g_cm2)))
            e_table, s_table = stopping(material)
            x0, xs = radiation_length(material), scattering_length(material)
        dz = thickness / n
        for _ in range(n):
            t = 0.0
            if material is not None:
                middle = e - 0.5 * dz * density * np.interp(e, e_table, s_table)
                if middle <= 1.0:
                    return {k: np.array(v) for k, v in zip(("z", "E", "A0", "A1", "A2"), zip(*out, strict=True), strict=True)}
                p = float(pv(middle))
                if formula == "engine":
                    t = 0.5 * (ENGINE_CONSTANT / p) ** 2 * density / x0
                elif formula == "dM":
                    t = f_dm(p, pv_start) * (E_S / p) ** 2 * density / xs
                elif formula == "IC":
                    t = (E_S / p) ** 2 * density / xs
                elif formula == "FR":
                    t = (E_S / p) ** 2 * density / x0
                else:
                    raise ValueError(formula)
                e -= dz * density * np.interp(middle, e_table, s_table)
            a2 += (2 * a1 + (a0 + t / 3 * dz) * dz) * dz
            a1 += (a0 + t / 2 * dz) * dz
            a0 += t * dz
            z += dz
            out.append((z, e, a0, a1, a2))
    return {k: np.array(v) for k, v in zip(("z", "E", "A0", "A1", "A2"), zip(*out, strict=True), strict=True)}


def angle_behind_slab(material: str, energy: float, thickness_cm: float, formula: str) -> tuple[float, float]:
    """Projected angle (mrad) and energy (MeV) behind one slab."""
    r = transport([(material, thickness_cm)], energy, formula)
    return 1e3 * float(np.sqrt(r["A0"][-1])), float(r["E"][-1])


# ---------------------------------------------------------------------------------------------------------------------
# Moliere theory for one slab of one material, with Hanson's Gaussian width.
#
# Thin slab of one element: B. Gottschalk, "Radiotherapy proton interactions in matter", arXiv:1804.00022, Eq. 10-19
# and 24. For light elements he names two variants (his section 4.2) and gives no formulas for the second:
#   Bethe   Z(Z+1) in place of Z^2.
#   Fano    Z^2, and a correction to b for scattering by the atomic electrons: b grows by D / Z, with
#           D = ln(1130 Z^(-4/3) / (1/beta^2 - 1)) + u - beta^2 / 2.
# The Fano term, the sum over the elements of a compound and the integral over a thick slab follow
# B. Gottschalk et al., Nucl. Instr. Meth. B74, 467 (1993). THAT PAPER COULD NOT BE OPENED FOR THIS WORK: these three
# parts are written from memory and were then pinned with published numbers (a first version, with Z(Z+1) and D/(Z+1),
# missed Gottschalk's Table 1 by 35% in B for water and was thrown out). They count only as far as check_reference.py
# reproduces published numbers with them.
# ---------------------------------------------------------------------------------------------------------------------
HBAR_C = 197.3269804e-13  # MeV cm
ELECTRON = 0.51099895  # MeV
U_IN = {1: 3.6, 3: 4.6, 8: 5.0}  # Fano's constant (as a positive number) for hydrogen, lithium, oxygen; 5.8 for the others
ELEMENTS_ONLY = {  # thin targets of Gottschalk (2010) Table 1 that have no stopping table here: (Z, A, fraction by mass)
    "beryllium": ((4, 9.0122, 1.0),),
    "air": ((7, 14.007, 0.7553), (8, 15.999, 0.2318), (18, 39.948, 0.0128)),
}


def _reduced_thickness(b: float) -> float:
    """Root B of B - ln B = b (the larger one)."""
    big = max(b, 1.5)
    for _ in range(60):
        big = b + np.log(big)
    return float(big)


def moliere(material: str, energy: float, thickness_cm: float, variant: str = "fano", density: float | None = None) -> dict[str, np.ndarray]:
    """Hanson's angle (rad) against depth in ONE slab: z (cm), E (MeV), theta (rad), B.

    variant: "fano" or "bethe". A material from ELEMENTS_ONLY is treated as a thin target without energy loss, and needs
    its density.
    """
    if material in MATERIALS:
        rho, elements = MATERIALS[material][1], MATERIALS[material][2]
        e_table, s_table = stopping(material)
    else:
        rho, elements, e_table, s_table = float(density), ELEMENTS_ONLY[material], np.array([0.0, 1e4]), np.array([0.0, 0.0])
    n = max(2000, int(np.ceil(thickness_cm * rho / 0.002)))
    dz = thickness_cm / n
    e = float(energy)
    chi_c2 = 0.0
    log_sum = 0.0  # sum of chi_c2 pieces times the logarithm of the screening angle
    out = []
    for k in range(n):
        middle = e - 0.5 * dz * rho * np.interp(e, e_table, s_table)
        if middle <= 1.0:
            break
        beta2 = middle * (middle + 2 * PROTON) / (middle + PROTON) ** 2
        pc2 = middle * (middle + 2 * PROTON)
        p_v = middle * (middle + 2 * PROTON) / (middle + PROTON)
        for z, a, w in elements:
            charge2 = z * z if variant == "fano" else z * (z + 1)
            piece = w * 4 * np.pi * AVOGADRO * ALPHA**2 * HBAR_C**2 * charge2 / a * rho * dz / p_v**2
            chi_a2 = (ALPHA * ELECTRON * z ** (1 / 3) / 0.885) ** 2 / pc2 * (1.13 + 3.76 * (ALPHA * z) ** 2 / beta2)
            log_a = np.log(chi_a2)
            if variant == "fano":
                d = np.log(1130 * z ** (-4 / 3) / (1 / beta2 - 1)) + U_IN.get(z, 5.8) - beta2 / 2
                log_a -= d / z
            chi_c2 += piece
            log_sum += piece * log_a
        e -= dz * rho * np.interp(middle, e_table, s_table)
        b = np.log(chi_c2 / 1.167) - log_sum / chi_c2
        big = _reduced_thickness(b) if b > 1.0 else np.nan
        theta = np.sqrt(chi_c2 * (big - 1.2) / 2) if big > 1.2 else np.nan
        out.append(((k + 1) * dz, e, theta, big))
    return {name: np.array(v) for name, v in zip(("z", "E", "theta", "B"), zip(*out, strict=True), strict=True)}


def water_moliere(energy: float, variant: str = "fano") -> dict[str, np.ndarray]:
    """A pencil beam in water with the scattering power taken from Moliere theory: z, E, A0, A1, A2.

    T(z) is the growth of Hanson's angle squared with the thickness of the slab above z (Gottschalk 2010, Eq. 11),
    which is the right scattering power for a single material. It is then put through the Fermi-Eyges integrals.
    The first 2 micrometres, where Moliere theory does not hold (B below 4.5), are taken as a straight line from zero.
    """
    m = moliere("water", energy, 1.02 * csda_range("water", energy), variant)
    ok = np.isfinite(m["theta"]) & (m["B"] >= 4.5)
    z = np.concatenate([[0.0], m["z"][ok]])
    a0 = np.maximum.accumulate(np.concatenate([[0.0], m["theta"][ok] ** 2]))
    e = np.concatenate([[energy], m["E"][ok]])
    dz = np.diff(z)
    t = np.diff(a0) / dz
    a1 = np.zeros_like(z)
    a2 = np.zeros_like(z)
    for i in range(len(dz)):
        a2[i + 1] = a2[i] + (2 * a1[i] + (a0[i] + t[i] / 3 * dz[i]) * dz[i]) * dz[i]
        a1[i + 1] = a1[i] + (a0[i] + t[i] / 2 * dz[i]) * dz[i]
    return {"z": z, "E": e, "A0": a0, "A1": a1, "A2": a2}
