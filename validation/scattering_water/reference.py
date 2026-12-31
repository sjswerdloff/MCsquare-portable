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

The reference for WIDTHS is Moliere theory itself (lower half of this file): water_moliere() for water alone and
stack_moliere() for a stack give the width from the whole thickness at once, and moliere_shape() the real, not quite
Gaussian, shape for the fit.
"""

import functools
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
        step_c, step_cl = 0.0, 0.0  # this step's share of chi_c^2, and the same times the logarithm of the screening angle
        for z, a, w in elements:
            charge2 = z * z if variant == "fano" else z * (z + 1)
            piece = w * 4 * np.pi * AVOGADRO * ALPHA**2 * HBAR_C**2 * charge2 / a * rho * dz / p_v**2
            chi_a2 = (ALPHA * ELECTRON * z ** (1 / 3) / 0.885) ** 2 / pc2 * (1.13 + 3.76 * (ALPHA * z) ** 2 / beta2)
            log_a = np.log(chi_a2)
            if variant == "fano":
                d = np.log(1130 * z ** (-4 / 3) / (1 / beta2 - 1)) + U_IN.get(z, 5.8) - beta2 / 2
                log_a -= d / z
            step_c += piece
            step_cl += piece * log_a
        chi_c2 += step_c
        log_sum += step_cl
        e -= dz * rho * np.interp(middle, e_table, s_table)
        b = np.log(chi_c2 / 1.167) - log_sum / chi_c2
        big = _reduced_thickness(b) if b > 1.0 else np.nan
        theta = np.sqrt(chi_c2 * (big - 1.2) / 2) if big > 1.2 else np.nan
        out.append(((k + 1) * dz, e, theta, big, (k + 0.5) * dz, step_c, step_cl))
    return {name: np.array(v) for name, v in zip(("z", "E", "theta", "B", "t", "c", "cl"), zip(*out, strict=True), strict=True)}


def width_parameters(t: np.ndarray, c: np.ndarray, cl: np.ndarray, z: float) -> tuple[float, float]:
    """Moliere's two parameters for the sideways POSITION at depth z, from the scattering in the layers above it.

    A deflection chi at depth t moves the proton by chi (z - t) at depth z. So the position follows the same law as the
    angle, with every layer's share c of chi_c^2 weighted by (z - t)^2, and its screening angle multiplied by (z - t):
        X_c^2 = sum c (z - t)^2,      ln X_a^2 = sum c (z - t)^2 [ln chi_a^2 + ln (z - t)^2] / X_c^2.
    t, c, cl: middle of each layer, its c, and c times ln chi_a^2 (as moliere() returns them).
    Returns X_c^2 (cm2) and b = ln(X_c^2 / (1.167 X_a^2)). The logarithm is taken once, for the whole thickness: it
    is NOT a local scattering power (a first version here integrated the growth of Hanson's angle squared as if it
    were one, and gave widths 2.3 to 2.7% too small; found by Cyril in the review of PR #252).
    """
    above = t < z
    lever2 = (z - t[above]) ** 2
    xc2 = float(np.sum(c[above] * lever2))
    log_xa2 = float(np.sum(cl[above] * lever2 + c[above] * lever2 * np.log(lever2))) / xc2
    return xc2, float(np.log(xc2 / 1.167) - log_xa2)


@functools.lru_cache(maxsize=8)
def water_moliere(energy: float, variant: str = "fano", grid_cm: float = 0.01) -> dict[str, np.ndarray]:
    """A pencil beam in water by Moliere theory, every grid_cm of depth: z, E, A0, A2, and Xc2, B for the shape.

    A0 is Hanson's angle squared. A2 is Hanson's width squared of the POSITION distribution, X_c^2 (B - 1.2) / 2, with
    X_c and B from width_parameters(). Depth 0 has zero width; below grid_cm the width is taken as a straight line.
    """
    m = moliere("water", energy, 1.02 * csda_range("water", energy), variant)
    dz = m["z"][0]
    every = max(1, round(grid_cm / dz))
    rows = [(0.0, float(energy), 0.0, 0.0, 0.0, np.nan)]
    for i in range(every - 1, len(m["z"]), every):
        xc2, b = width_parameters(m["t"], m["c"], m["cl"], float(m["z"][i]))
        big = _reduced_thickness(b)
        rows.append((float(m["z"][i]), float(m["E"][i]), float(m["theta"][i] ** 2), xc2 * (big - 1.2) / 2, xc2, big))
    out = {name: np.array(v) for name, v in zip(("z", "E", "A0", "A2", "Xc2", "B"), zip(*rows, strict=True), strict=True)}
    out["B"][0] = out["B"][1]
    return out


def stack_moliere(layers: tuple[tuple[str | None, float], ...], energy: float, start_cm: float, grid_cm: float = 0.01) -> dict[str, np.ndarray]:
    """The same width for a STACK of layers (material or None for empty space, thickness in cm): z, A2, Xc2, B.

    z counts from start_cm (the phantom's entrance face) and the grid begins there. Every layer above a depth adds its
    scattering with its own screening angle and its own distance to that depth, as in width_parameters(); a gap only
    adds distance. For water alone this is water_moliere(). The stack ends where the proton falls below 1 MeV.
    """
    t, c, cl = [], [], []
    front, e, end = 0.0, float(energy), 0.0
    for material, thickness in layers:
        if material is not None:
            m = moliere(material, e, thickness)
            t.append(front + m["t"])
            c.append(m["c"])
            cl.append(m["cl"])
            e, end = float(m["E"][-1]), front + float(m["z"][-1])
            if m["z"][-1] < thickness - 1e-9:
                break
        front += thickness
        end = max(end, front)
    t, c, cl = np.concatenate(t), np.concatenate(c), np.concatenate(cl)
    rows = []
    for z in np.arange(start_cm, end, grid_cm):
        if not np.any(t < z):
            rows.append((z - start_cm, 0.0, 0.0, np.nan))
            continue
        xc2, b = width_parameters(t, c, cl, float(z))
        big = _reduced_thickness(b)
        rows.append((z - start_cm, xc2 * (big - 1.2) / 2, xc2, big))
    out = {name: np.array(v) for name, v in zip(("z", "A2", "Xc2", "B"), zip(*rows, strict=True), strict=True)}
    out["B"] = np.where(np.isfinite(out["B"]), out["B"], out["B"][np.isfinite(out["B"])][0])
    return out


def moliere_shape(reduced: np.ndarray, big: float) -> np.ndarray:
    """Moliere's distribution with its first two corrections (Gottschalk, arXiv:1804.00022, Eq. 21-23), not normalised.

    reduced: the radius divided by X_c sqrt(B) (or the angle by chi_c sqrt(B)). f = f0 + f1 / B + f2 / B^2, with
    f_n = 1/n! integral y dy J0(reduced y) exp(-y^2/4) [(y^2/4) ln(y^2/4)]^n, here by direct summation over y.
    """
    table_x, f0, f1, f2 = _shape_tables()
    return np.interp(reduced, table_x, f0 + f1 / big + f2 / big**2)


@functools.lru_cache(maxsize=1)
def _shape_tables() -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """The three functions of moliere_shape() on a grid of the reduced radius from 0 to 14, worked out once."""
    from scipy.special import j0

    y = (np.arange(6000) + 0.5) * 0.003  # to y = 18, where exp(-y^2/4) is 1e-35
    u = y**2 / 4
    weight = y * np.exp(-u) * 0.003
    table_x = np.linspace(0.0, 14.0, 1401)
    bessel = j0(np.outer(table_x, y))
    return table_x, bessel @ weight, bessel @ (weight * u * np.log(u)), bessel @ (weight * (u * np.log(u)) ** 2) / 2
