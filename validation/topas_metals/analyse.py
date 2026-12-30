"""analyse.py : writes results.md next to this file from data/geant4_xs.txt, data/slab_profiles.npz and Materials/.

Everything compared is fixed in PLAN.md. Inputs:
  data/geant4_xs.txt      the "print" and "count" lines of xs.cc (batch_xs.sh)
  data/slab_profiles.npz  the reduced engine and TOPAS runs of the slab and water cases (collect.py)
  ../../Materials         the engine's ICRU 63 tables and atomic weights

A standard error of a count n is its square root. A standard error of a mean over seeds is the standard deviation of
the seeds over the root of their number. Exits non-zero if an expected run is missing.

Usage:
    uv run --no-project --with numpy python analyse.py
"""

import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
MATERIALS = HERE.parents[1] / "Materials"
sys.path.insert(0, str(HERE.parent))
from idd_r80 import r80

ENERGIES = (100.0, 130.0, 150.0, 170.0, 200.0, 225.0, 250.0)
NAMES = {"O": "oxygen", "Al": "aluminium", "Ca": "calcium", "Ti": "titanium", "Fe": "iron", "Cu": "copper", "Pb": "lead"}
FRONT_MM, RING_END_MM = 20, 178


# ---------------------------------------------------------------- the engine's ICRU tables
def icru_table(element: str, kind: str) -> tuple[np.ndarray, np.ndarray]:
    """Energies (MeV) and listed cross sections (barn) of Materials/<element>/ICRU_Nuclear_<kind>.dat."""
    energies, values = [], []
    for line in (MATERIALS / element / f"ICRU_Nuclear_{kind}.dat").read_text().splitlines():
        p = line.split()
        if len(p) >= 2 and p[0] == "Energy":
            energies.append(float(p[1]))
        elif len(p) >= 2 and p[0] == "Cross_section":
            values.append(float(p[1]))
    if len(energies) != len(values) or not energies:
        raise SystemExit(f"{element} {kind}: {len(energies)} energies, {len(values)} cross sections")
    return np.array(energies), np.array(values)


def icru(element: str, kind: str, energy: float) -> float:
    """The listed value at an energy, interpolated in a straight line between rows as the engine does; NaN outside."""
    e, v = icru_table(element, kind)
    return float(np.interp(energy, e, v)) if e[0] <= energy <= e[-1] else math.nan


def solid_angle(theta_deg: float) -> float:
    """Solid angle of the cone of half-angle theta."""
    return 2 * math.pi * (1 - math.cos(math.radians(theta_deg)))


def icru_elastic_from_5deg(element: str, energy: float, first_bin: int = 0) -> float:
    """Integral of the element's elastic angular table over the bins the engine samples (5 to 180 degrees), barn.

    The bins are the engine's (data_nuclear.c): 5 to 7.5, then 5 degrees wide round each listed angle, then 177.5 to 180.
    Bins before first_bin are left out (first_bin 1: from 7.5 degrees). Interpolated in energy between the two rows
    round it; NaN outside the table."""
    rows: dict[float, float] = {}
    current, on, i, total = None, False, 0, 0.0
    for line in (MATERIALS / element / "ICRU_Nuclear_elastic.dat").read_text().splitlines():
        p = line.split("#")[0].split()
        if len(p) >= 2 and p[0] == "Energy":
            if current is not None:
                rows[current] = total
            current, on, i, total = float(p[1]), False, 0, 0.0
        elif p and p[0] == "Differential_cross_section":
            on = True
        elif on and len(p) == 2 and i < 36:
            angle, value = float(p[0]), float(p[1])
            if angle != (i + 1) * 5.0:
                raise SystemExit(f"{element}: unexpected angle {angle}")
            lo = 5.0 if i == 0 else angle - 2.5
            hi = 180.0 if i == 35 else angle + 2.5
            total += value * (solid_angle(hi) - solid_angle(lo)) if i >= first_bin else 0.0
            i += 1
    rows[current] = total
    e = np.array(sorted(rows))
    return float(np.interp(energy, e, [rows[k] for k in e])) if e[0] <= energy <= e[-1] else math.nan


def atomic_weight(element: str) -> float:
    """Atomic_Weight of Materials/<element>/Material_Properties.dat."""
    for line in (MATERIALS / element / "Material_Properties.dat").read_text().splitlines():
        p = line.split()
        if len(p) >= 2 and p[0] == "Atomic_Weight":
            return float(p[1])
    raise SystemExit(f"{element}: no Atomic_Weight")


def copper_elastic(choice: str, energy: float) -> float:
    """Copper's elastic cross section in the engine (line) or with the 150 MeV value held (hold), barn."""
    e, v = icru_table("copper", "elastic")
    if energy <= e[-1]:
        return float(np.interp(energy, e, v))
    if choice == "hold":
        return float(v[-1])
    return max(0.0, float(v[-2] + (v[-1] - v[-2]) * (energy - e[-2]) / (e[-1] - e[-2])))


# ---------------------------------------------------------------- Geant4's cross sections
def read_xs(name: str = "geant4_xs.txt") -> tuple[dict, dict]:
    """direct[(list, symbol, energy)] = (elastic, inelastic) in barn; counts[name] = the key=value pairs of a count line."""
    direct: dict[tuple[str, str, float], tuple[float, float]] = {}
    counts: dict[tuple[str, str, float, float], dict[str, float]] = {}
    for line in (HERE / "data" / name).read_text().splitlines():
        p = line.split()
        if p[0] == "print":
            key = (p[1], p[2], float(p[4]))
            value = (float(p[5]), float(p[6]))
            if direct.setdefault(key, value) != value:
                raise SystemExit(f"two different direct values for {key}")
        elif p[0] == "count":
            pairs = dict(x.split("=", 1) for x in p[1:])
            row = {k: float(v) for k, v in pairs.items() if k not in ("list", "element")}
            counts[(pairs["list"], pairs["element"], row["E_MeV"], row["areal_g_cm2"])] = row
    return direct, counts


def counted(row: dict[str, float]) -> dict[str, tuple[float, float]]:
    """Cross sections in barn, with standard errors, from one thin-target run.

    Total nuclear = -ln(1 - first events / protons) / atoms per barn, shared between elastic and inelastic in the
    proportion of the first events. Beyond-angle values are counts / (protons x atoms per barn)."""
    n, x = row["protons"], row["atoms_per_barn"]
    first = row["n_el_first"] + row["n_inel_first"]
    total = -math.log(1 - first / n) / x
    out = {}
    for name, k in (("elastic", "n_el_first"), ("inelastic", "n_inel_first")):
        out[name] = (total * row[k] / first, total * math.sqrt(row[k]) / first)
    for angle in ("2.5", "5", "7.5", "10", "15", "20"):
        for name, k in ((f"el{angle}", f"exit_el_{angle}"), (f"coul{angle}", f"exit_noel_{angle}")):
            out[name] = (row[k] / (n * x), math.sqrt(row[k]) / (n * x))
    return out


def pm(value: float, se: float, digits: int = 3) -> str:
    """value ± standard error."""
    return f"{value:.{digits}f} ± {se:.{digits}f}"


def cross_sections(md: list[str]) -> None:
    """Sections 1 to 5 of results.md."""
    direct, counts = read_xs()

    md += ["## 1. Checks of the Geant4 cross-section method", "",
           "Direct: `G4HadronicProcessStore`, per atom. Thin target: first nuclear event of each of 1e7 protons in 0.2 g/cm2 (integral approach off).",
           "z = (thin target - direct) / standard error. List `bic`.", "",
           "| Element | MeV | Elastic direct, b | Elastic thin target, b | z | Inelastic direct, b | Inelastic thin target, b | z | Mean energy leaving the foil, MeV |",
           "|---|---|---|---|---|---|---|---|---|"]
    def check1(direct_values: dict, count_rows: dict, table: list[str] | None) -> str:
        """z of every thin-target value against the direct one; fills the table if given; returns the summary."""
        zs = []
        for symbol in ("O", "Ca", "Ti", "Fe", "Cu"):
            for energy in ENERGIES:
                row = count_rows[("bic", symbol, energy, 0.2)]
                c, d = counted(row), direct_values[("bic", symbol, energy)]
                z_el, z_in = (c["elastic"][0] - d[0]) / c["elastic"][1], (c["inelastic"][0] - d[1]) / c["inelastic"][1]
                zs += [z_el, z_in]
                if table is None:
                    continue
                table.append(f"| {symbol} | {energy:.0f} | {d[0]:.4f} | {pm(*c['elastic'], 4)} | {z_el:+.1f} | {d[1]:.4f} | {pm(*c['inelastic'], 4)} | {z_in:+.1f} | {row['mean_exit_MeV']:.2f} |")
                if row["n_el_killed"] or row["n_other"] or row["n_inel_null"] or row["n_el_null"]:
                    raise SystemExit(f"{symbol} {energy}: unexpected events {row['n_el_killed']} {row['n_other']} {row['n_inel_null']} {row['n_el_null']}")
        z = np.array(zs)
        return (f"{z.size} comparisons, largest |z| {np.abs(z).max():.1f}, {int((np.abs(z) > 3).sum())} beyond 3, {int((np.abs(z) > 2).sum())} beyond 2 "
                f"(about {0.0455 * z.size:.0f} expected by chance); mean z {z.mean():+.2f}, root mean square {math.sqrt((z ** 2).mean()):.2f} (1 expected)")

    md += ["", f"**Check 1 (direct against thin target):** {check1(direct, counts, md)}. No step limited by a nuclear process was without effect.",
           (f"**The first attempt failed this check:** {check1(*read_xs('geant4_xs_first.txt'), None)}. It counted steps by process name with Geant4's "
           "integral approach on, which ends some steps with no interaction (see `xs.cc`); it is kept in `data/geant4_xs_first.txt`."), ""]
    first_direct, first_counts = read_xs("geant4_xs_first.txt")
    over = max(counted(row)["elastic"][0] / first_direct[(key[0], key[1], key[2])][0] for key, row in first_counts.items())
    md += [f"Largest overcount of the first attempt, elastic, thin target / direct: {over:.3f}.", ""]

    md += ["**Check 2 (Geant4 against the engine's ICRU table where it is complete), inelastic:**", "",
           "| Element | MeV | Geant4, b | ICRU, b | Geant4 / ICRU |", "|---|---|---|---|---|"]
    worst = []
    for symbol, energies in (("O", ENERGIES), ("Cu", (100.0, 130.0, 150.0))):
        for energy in energies:
            g, i = direct[("bic", symbol, energy)][1], icru(NAMES[symbol], "inelastic", energy)
            worst.append(abs(g / i - 1))
            md.append(f"| {symbol} | {energy:.0f} | {g:.4f} | {i:.4f} | {g / i:.3f} |")
    md += ["", f"Largest difference {100 * max(worst):.1f}%; {sum(w > 0.10 for w in worst)} of {len(worst)} points beyond 10%.", ""]

    full, half = counted(counts[("bic", "Cu", 200.0, 0.2)]), counted(counts[("bic", "Cu", 200.0, 0.1)])
    md += ["**Check 3 (copper at 200 MeV, foil of half the thickness):**", "",
           "| Foil, g/cm2 | Elastic, b | Inelastic, b | Nuclear elastic, leaving beyond 5 degrees, b | Coulomb alone, beyond 5 degrees, b | Coulomb alone, beyond 10 degrees, b |", "|---|---|---|---|---|---|",
           f"| 0.2 | {pm(*full['elastic'], 4)} | {pm(*full['inelastic'], 4)} | {pm(*full['el5'], 4)} | {pm(*full['coul5'], 4)} | {pm(*full['coul10'], 4)} |",
           f"| 0.1 | {pm(*half['elastic'], 4)} | {pm(*half['inelastic'], 4)} | {pm(*half['el5'], 4)} | {pm(*half['coul5'], 4)} | {pm(*half['coul10'], 4)} |", ""]

    lists = max(abs(direct[("bert", s, e)][k] - direct[("bic", s, e)][k]) for s in NAMES for e in ENERGIES for k in (0, 1))
    md += [f"**The two lists:** the largest difference between `bert` and `bic` direct values over all elements and energies is {lists:.2g} b.", ""]
    for symbol in ("Cu", "Ti"):
        b, a = counted(counts[("bert", symbol, 200.0, 0.2)]), counted(counts[("bic", symbol, 200.0, 0.2)])
        md.append(f"Thin target at 200 MeV, {symbol}: `bert` elastic {pm(*b['elastic'], 4)}, inelastic {pm(*b['inelastic'], 4)} b; `bic` {pm(*a['elastic'], 4)}, {pm(*a['inelastic'], 4)} b.")
    md.append("")

    md += ["## 2. Copper", "",
           "Geant4 (`bic`): direct values; \"beyond 5 degrees\" from the thin target (direction on leaving the foil, laboratory angle).",
           "Engine: every elastic event is drawn from 5 degrees up (centre of mass), so its listed value acts as a cross section beyond 5 degrees.", "",
           "| MeV | Inelastic: Geant4 | ICRU | Geant4 / ICRU | Elastic, all angles: Geant4 | Nuclear elastic beyond 5 degrees: Geant4 | Coulomb alone beyond 5 degrees: Geant4 | Both beyond 5 degrees: Geant4 | Engine, line | Engine, hold | ICRU angular table summed from 5 degrees |",
           "|---|---|---|---|---|---|---|---|---|---|---|"]
    for energy in ENERGIES:
        d, c = direct[("bic", "Cu", energy)], counted(counts[("bic", "Cu", energy, 0.2)])
        i = icru("copper", "inelastic", energy)
        both = (c["el5"][0] + c["coul5"][0], math.hypot(c["el5"][1], c["coul5"][1]))
        tab = icru_elastic_from_5deg("copper", energy)
        md.append(f"| {energy:.0f} | {d[1]:.4f} | {i:.4f} | {d[1] / i:.3f} | {d[0]:.4f} | {pm(*c['el5'], 4)} | {pm(*c['coul5'], 4)} | {pm(*both, 4)} | "
                  f"{copper_elastic('line', energy):.3f} | {copper_elastic('hold', energy):.3f} | {'none' if math.isnan(tab) else f'{tab:.3f}'} |")
    md += ["", "**Beyond wider angles.** A proton must turn by about 8 degrees or more in the brass to reach the ring of section 6. Engine: listed value x the share of its",
           "angular table beyond the angle (the 150 MeV table above 150 MeV). Geant4: thin target, nuclear elastic and Coulomb together.", "",
           "| MeV | Beyond 7.5 degrees: Geant4 | Engine, line | Engine, hold | Beyond 12.5 degrees (Geant4: 10 and 15): Geant4 at 10 | Geant4 at 15 | Engine, line | Engine, hold |", "|---|---|---|---|---|---|---|---|"]
    for energy in ENERGIES:
        c = counted(counts[("bic", "Cu", energy, 0.2)])
        table_energy = min(energy, 150.0)
        whole = icru_elastic_from_5deg("copper", table_energy)
        share7, share12 = icru_elastic_from_5deg("copper", table_energy, 1) / whole, icru_elastic_from_5deg("copper", table_energy, 2) / whole
        g = {a: (c[f"el{a}"][0] + c[f"coul{a}"][0], math.hypot(c[f"el{a}"][1], c[f"coul{a}"][1])) for a in ("7.5", "10", "15")}
        md.append(f"| {energy:.0f} | {pm(*g['7.5'], 4)} | {copper_elastic('line', energy) * share7:.3f} | {copper_elastic('hold', energy) * share7:.3f} | "
                  f"{pm(*g['10'], 4)} | {pm(*g['15'], 4)} | {copper_elastic('line', energy) * share12:.3f} | {copper_elastic('hold', energy) * share12:.3f} |")
    md.append("")

    md += ["## 3. What \"elastic\" means on each side", "",
           "ICRU listed: the `Cross_section` line of the engine's file. ICRU from 5 degrees: its angular table summed over the engine's bins.",
           "Geant4 all angles: the `hadElastic` cross section (nuclear; Coulomb scattering is in the electromagnetic processes).", "",
           "| Element | MeV | ICRU listed, b | ICRU from 5 degrees, b | Listed / from 5 degrees | Geant4, all angles, b | Geant4 nuclear beyond 5 degrees, b | Geant4 Coulomb alone beyond 5 degrees, b |",
           "|---|---|---|---|---|---|---|---|"]
    for symbol in ("O", "Ca", "Ti", "Fe", "Cu"):
        for energy in (100.0, 150.0, 200.0, 250.0):
            name = NAMES[symbol]
            listed = icru(name, "elastic", energy)
            tab = icru_elastic_from_5deg(name, energy)
            d, c = direct[("bic", symbol, energy)], counted(counts[("bic", symbol, energy, 0.2)])
            cells = ["none", "none", ""] if math.isnan(listed) else [f"{listed:.3f}", f"{tab:.3f}", f"{listed / tab:.2f}"]
            md.append(f"| {symbol}{' (calcium file)' if symbol == 'Ti' else ''} | {energy:.0f} | " + " | ".join(cells) + f" | {d[0]:.4f} | {pm(*c['el5'], 4)} | {pm(*c['coul5'], 4)} |")
    md += ["", "Copper's listed value over its own table from 5 degrees, at every row of the file from 50 MeV: "
           + ", ".join(f"{e:.0f} MeV {icru('copper', 'elastic', e) / icru_elastic_from_5deg('copper', e):.2f}" for e in icru_table("copper", "elastic")[0] if e >= 50) + ".", ""]

    a_ti, a_ca, a_fe = atomic_weight("titanium"), atomic_weight("calcium"), atomic_weight("iron")
    choices = (("Calcium as it is", "calcium", 1.0), ("Iron as it is, per unit mass", "iron", a_ti / a_fe),
               ("Calcium x A^(2/3)", "calcium", (a_ti / a_ca) ** (2 / 3)), ("Iron x A^(2/3)", "iron", (a_ti / a_fe) ** (2 / 3)))
    md += ["## 4. Titanium", "", f"Atomic weights from the engine's files: Ti {a_ti}, Ca {a_ca}, Fe {a_fe}. Barn per titanium atom; in brackets, choice / Geant4 - 1.", ""]
    for kind, k in (("inelastic", 1), ("elastic", 0)):
        md += [f"**{kind.capitalize()}**" + (" (listed values; see section 3 for what they mean)" if kind == "elastic" else ""), "",
               "| MeV | Geant4 Ti | " + " | ".join(c[0] for c in choices) + " |", "|---|---|" + "---|" * len(choices)]
        worst = [0.0] * len(choices)
        for energy in ENERGIES:
            g = direct[("bic", "Ti", energy)][k]
            cells = []
            for j, (_, name, factor) in enumerate(choices):
                v = icru(name, kind, energy) * factor
                worst[j] = max(worst[j], abs(v / g - 1))
                cells.append(f"{v:.4f} ({100 * (v / g - 1):+.1f}%)")
            md.append(f"| {energy:.0f} | {g:.4f} | " + " | ".join(cells) + " |")
        md.append("| **largest error** | | " + " | ".join(f"**{100 * w:.1f}%**" for w in worst) + " |")
        md.append("")
        if kind == "inelastic":
            order = np.argsort(worst)
            md += [(f"**Rule for B:** smallest largest error: **{choices[order[0]][0]}** ({100 * worst[order[0]]:.1f}%), then {choices[order[1]][0]} "
                   f"({100 * worst[order[1]]:.1f}%). Margin {100 * (worst[order[1]] - worst[order[0]]):.1f} points."), ""]
            margin, first, second = worst[order[1]] - worst[order[0]], choices[order[0]][0], choices[order[1]][0]
    md += ["**Controls: Geant4 against the engine's ICRU table for the two donors, and titanium's thin-target check**", "",
           "| MeV | Ca inelastic: Geant4 | ICRU | Geant4 / ICRU | Fe inelastic: Geant4 | ICRU | Geant4 / ICRU | Ca elastic: Geant4 | ICRU listed | Fe elastic: Geant4 | ICRU listed |",
           "|---|---|---|---|---|---|---|---|---|---|---|"]
    ratios = []
    for energy in ENERGIES:
        ca, fe = direct[("bic", "Ca", energy)], direct[("bic", "Fe", energy)]
        ica, ife = icru("calcium", "inelastic", energy), icru("iron", "inelastic", energy)
        ratios += [ca[1] / ica, fe[1] / ife]
        md.append(f"| {energy:.0f} | {ca[1]:.4f} | {ica:.4f} | {ca[1] / ica:.3f} | {fe[1]:.4f} | {ife:.4f} | {fe[1] / ife:.3f} | {ca[0]:.4f} | {icru('calcium', 'elastic', energy):.4f} | "
                  f"{fe[0]:.4f} | {icru('iron', 'elastic', energy):.4f} |")
    g_rise = direct[("bic", "Fe", 250.0)][1] / direct[("bic", "Fe", 150.0)][1]
    i_rise = icru("iron", "inelastic", 250.0) / icru("iron", "inelastic", 150.0)
    verdict = "yes" if abs(g_rise / i_rise - 1) < 0.05 else "no" if abs(g_rise - 1) < 0.05 else "in between"
    md += ["", f"Largest disagreement between Geant4 and ICRU on the donors' own inelastic values: {100 * max(abs(r - 1) for r in ratios):.1f}%.",
           f"**Iron's rise from 150 to 250 MeV:** ICRU x{i_rise:.3f}, Geant4 x{g_rise:.3f}. Does Geant4 show it: **{verdict}**.", "",
           "Geant4's inelastic values over A^(2/3) (barn), a check of the scaling itself: "
           + "; ".join(f"{s} " + ", ".join(f"{direct[('bic', s, e)][1] / g4_a(counts, s) ** (2 / 3):.4f}" for e in (100.0, 150.0, 200.0, 250.0)) for s in ("Ca", "Ti", "Fe", "Cu")) + " (100, 150, 200, 250 MeV).", ""]

    disagreement = max(abs(r - 1) for r in ratios)
    ca_worst, fe_worst = max(abs(r - 1) for r in ratios[0::2]), max(abs(r - 1) for r in ratios[1::2])
    robust = margin >= disagreement
    md += [(f"**The plan's limit on the rule for B:** the winner's margin ({100 * margin:.1f} points, {first} over {second}) is "
            f"{'not smaller' if robust else 'smaller'} than the largest disagreement between Geant4 and ICRU on the donors ({100 * disagreement:.1f}%). "
            f"Verdict by the plan: **{'robust' if robust else 'NOT ROBUST'}**. By donor: calcium disagrees by at most {100 * ca_worst:.1f}%, iron by at most {100 * fe_worst:.1f}%."), ""]

    scale = (a_ti / a_ca) ** (2 / 3)
    md += ["**Elastic beyond 5 degrees, per titanium atom, against Geant4's titanium** (nuclear elastic, thin target). Engine side: the donor's angular table",
           "summed from 5 degrees. In brackets, value / Geant4 - 1. The last two columns are the donors against Geant4 for their own element.", "",
           f"| MeV | Geant4 Ti, b | Alloy today (iron, per unit mass) | Calcium as it is | Calcium x {scale:.3f} | Calcium's table / Geant4 Ca - 1 | Iron's table / Geant4 Fe - 1 |",
           "|---|---|---|---|---|---|---|"]
    for energy in (100.0, 150.0, 200.0, 250.0):
        g = {s: counted(counts[("bic", s, energy, 0.2)])["el5"] for s in ("Ti", "Ca", "Fe")}
        ca5, fe5 = icru_elastic_from_5deg("calcium", energy), icru_elastic_from_5deg("iron", energy)
        cells = [f"{v:.3f} ({100 * (v / g['Ti'][0] - 1):+.0f}%)" for v in (fe5 * a_ti / a_fe, ca5, ca5 * scale)]
        md.append(f"| {energy:.0f} | {pm(*g['Ti'], 4)} | " + " | ".join(cells) + f" | {100 * (ca5 / g['Ca'][0] - 1):+.0f}% | {100 * (fe5 / g['Fe'][0] - 1):+.0f}% |")
    md.append("")


    exfor = HERE / "data" / "exfor_p_non_90_260MeV.txt"
    symbols = {"20-CA-0": "Ca", "22-TI-0": "Ti", "26-FE-0": "Fe", "29-CU-0": "Cu"}
    grid = (50.0, *ENERGIES)
    md += ["## 5. Published measurements of the reaction cross section, 90 to 260 MeV", "",
           "Rows of the EXFOR library as tabulated by IAEA-NDS (`data/exfor_p_non_90_260MeV.txt`, written by `exfor_rows.py`). Geant4: the direct",
           "inelastic value, interpolated in a straight line between the energies printed (50, 100, 130, 150, 170, 200, 225, 250 MeV).",
           "ICRU: the engine's file for that element (for titanium, the calcium file it holds).", "",
           "| Target | MeV | Measured, b | First author, year | EXFOR entry | Geant4, b | Geant4 / measured | ICRU file, b | ICRU / measured |", "|---|---|---|---|---|---|---|---|---|"]
    rows = [line.split("\t") for line in exfor.read_text().splitlines() if not line.startswith("#")]
    for target, energy, sigma, error, author, year, entry, _reference, _code in sorted(rows, key=lambda r: (r[0], float(r[1]))):
        symbol, e, s, ds = symbols[target], float(energy), float(sigma), float(error)
        g = float(np.interp(e, grid, [direct[("bic", symbol, x)][1] for x in grid]))
        i = icru(NAMES[symbol], "inelastic", e)
        md.append(f"| {symbol} | {e:g} | {s:.3f} ± {ds:.3f}{' (no error given)' if ds == 0 else ''} | {author}, {year} | {entry} | {g:.3f} | {g / s:.3f} | {i:.3f} | {i / s:.3f} |")
    md.append("")
    for target, energy, sigma, error, *_ in rows:
        if target == "22-TI-0":
            e, s, ds = float(energy), float(sigma), float(error)
            md += [f"**The four choices against the one titanium measurement** ({e:g} MeV, {s:.3f} ± {ds:.3f} b): "
                   + "; ".join(f"{label} {icru(name, 'inelastic', e) * factor:.3f} b ({(icru(name, 'inelastic', e) * factor - s) / ds:+.1f} standard errors)" for label, name, factor in choices) + ".", ""]
    w = (a_fe - a_ti) / (a_fe - a_ca)
    rebuilt = max(abs((w * direct[("bic", "Ca", e)][1] * (a_ti / a_ca) ** (2 / 3) + (1 - w) * direct[("bic", "Fe", e)][1] * (a_ti / a_fe) ** (2 / 3)) / direct[("bic", "Ti", e)][1] - 1) for e in ENERGIES)
    md += [(f"**Geant4 has no table for titanium.** Its Barashenkov tables hold Z = 2, 4, 6, 7, 8, 11, 13, 14, 20, 26, 29, 42, 48, 50, 74, 82, 92 "
           "(`G4ComponentBarNucleonNucleusXsc.cc`); a nucleus between two of them gets both neighbours' values scaled by A^(2/3) and weighted by distance in A. "
           f"Rebuilt here from Geant4's own calcium and iron values with the engine's atomic weights, that rule gives Geant4's titanium inelastic value within {100 * rebuilt:.2f}% at all seven energies."), ""]


def g4_a(counts: dict, symbol: str) -> float:
    """Geant4's atomic mass of a natural element, as printed by the thin-target run."""
    return counts[("bic", symbol, 200.0, 0.2)]["A"]


# ---------------------------------------------------------------- the slab
def mean_se(values: list[float]) -> tuple[float, float]:
    """Mean and its standard error."""
    v = np.asarray(values, dtype=float)
    return float(v.mean()), float(v.std(ddof=1) / math.sqrt(v.size))


def quantities(run: dict[str, np.ndarray], suffix: str = "") -> dict[str, float]:
    """T, F, P, R (fixed window), R80 and R to the run's own R80, from the profiles of one run."""
    whole, ring = run["all" + suffix], run["ring" + suffix]
    depth = np.arange(whole.size) + FRONT_MM + 0.5
    out = {"T": float(whole.sum()), "F": float(whole[:10].sum()), "P": float(whole.max()), "R": float(ring[: RING_END_MM - FRONT_MM].sum())}
    if int(np.argmax(whole)) < whole.size - 5:
        value, multiple = r80(depth, whole)
        if value is None or multiple:
            raise SystemExit("R80 not found, or found more than once")
        out["R80"] = float(value)
        out["Rown"] = float(ring[: math.floor(value) - FRONT_MM].sum())
    return out


LABELS = {"T": "T: all the water behind the first 20 mm, MeV", "F": "F: first 10 mm of that water, MeV", "P": "P: highest 1 mm slice, MeV",
          "R": "**R: ring 20-50 mm, depth 20-178 mm, MeV**", "R80": "R80, mm from the entry face", "Rown": "Ring 20-50 mm, depth 20 mm to the arm's own R80, MeV"}


def slab(md: list[str]) -> None:
    """Section 6 of results.md."""
    data = np.load(HERE / "data" / "slab_profiles.npz")
    runs: dict[str, dict[int, dict[str, np.ndarray]]] = {}
    for key in data.files:
        run, profile = key.split("/")
        arm, seed = run.rsplit("_s", 1)
        runs.setdefault(arm, {}).setdefault(int(seed), {})[profile] = data[key]
    expected = {"c_line_slab": 10, "c_hold_slab": 10, "c_line_water": 10, "c_hold_water": 10, "bic_slab": 8, "bert_slab": 8, "bic_water": 4}
    for arm, n in expected.items():
        if len(runs.get(arm, {})) < n:
            raise SystemExit(f"{arm}: {len(runs.get(arm, {}))} runs, expected at least {n}")
    q = {arm: {seed: quantities(r) for seed, r in seeds.items()} for arm, seeds in runs.items()}
    for arm in [a for a in runs if not a.startswith("c_")]:
        q[arm + "+ng"] = {seed: quantities(r, "_unf") for seed, r in runs[arm].items()}

    def stat(arm: str, key: str) -> tuple[float, float]:
        return mean_se([v[key] for v in q[arm].values()])

    def paired(a: str, b: str, key: str) -> tuple[float, float]:
        return mean_se([q[a][s][key] - q[b][s][key] for s in sorted(q[a])])

    names = {"c_line": "Engine, line", "c_hold": "Engine, hold", "c_lineSP": "Engine, line, brass stopping power summed",
             "c_holdSP": "Engine, hold, brass stopping power summed", "bic": "TOPAS `bic`", "bert": "TOPAS `bert`", "noel": "TOPAS `noel`",
             "opt4": "TOPAS `opt4`", "bic+ng": "TOPAS `bic`, neutrons and gammas included"}
    md += ["## 6. Dose behind 20 mm of brass at 200 MeV", "", "Energy per primary. Engine: 1e6 primaries a seed. TOPAS: 500000 histories a seed.", ""]
    sp = {m: np.loadtxt(MATERIALS / m / "G4_Stop_Pow.dat") for m in ("Brass", "copper", "lead")}
    summed = 0.8637729 * sp["copper"][:, 1] + 0.1362271 * sp["lead"][:, 1]  # the fractions of Brass/Material_Properties.dat
    md += ["**Brass's stopping power file over the mass-weighted sum of the copper and lead files** (`G4_Stop_Pow.dat`): "
           + ", ".join(f"{e:.0f} MeV {sp['Brass'][int(2 * e), 1] / summed[int(2 * e)]:.3f}" for e in (50.0, 100.0, 150.0, 200.0, 250.0)) + ".", ""]
    for case, keys in (("water", ("T", "F", "R")), ("slab", ("T", "F", "P", "R", "R80", "Rown"))):
        arms = [a for a in names if f"{a.split('+')[0]}_{case}" in runs]
        md += [f"**{case.capitalize()} case** (mean ± standard error over seeds)", "",
               "| Arm | Seeds | " + " | ".join(LABELS[k] for k in keys) + " |", "|---|---|" + "---|" * len(keys)]
        for a in arms:
            full = f"{a.split('+')[0]}_{case}" + ("+ng" if "+" in a else "")
            md.append(f"| {names[a]} | {len(q[full])} | " + " | ".join(pm(*stat(full, k), 4 if k != "R80" else 3) for k in keys) + " |")
        md.append("")

    same = all(np.array_equal(runs["c_line_water"][s]["all"], runs["c_hold_water"][s]["all"]) for s in runs["c_line_water"])
    dt, dr = paired("c_hold_water", "c_line_water", "T"), paired("c_hold_water", "c_line_water", "R")
    md += [(f"**Engine, water case, hold against line** (no copper, so the two engines must agree): the profiles are {'identical in every seed' if same else 'not identical bit for bit'}; "
           f"hold - line, same seeds: T {dt[0]:+.4f} ± {dt[1]:.4f} MeV, R {dr[0]:+.5f} ± {dr[1]:.5f} MeV. The runs use 4 threads, which are not reproducible bit for bit; "
           "with 1 thread `../copper_elastic` found the two byte-identical."), ""]

    t_e, t_t, t_u = stat("c_line_water", "T"), stat("bic_water", "T"), stat("bic_water+ng", "T")
    r_e, r_t = stat("c_line_water", "R"), stat("bic_water", "R")
    water_gap = r_e[0] - r_t[0]
    verdict = "within" if abs(t_e[0] / t_t[0] - 1) <= 0.01 else "**outside**"
    md += [(f"**Control 1 (water, T):** engine / `bic` = {t_e[0] / t_t[0]:.4f}, {verdict} the 1% limit; against `bic` with neutrons and gammas included {t_e[0] / t_u[0]:.4f}. "
           "R80 cannot be read: the range of 200 MeV protons is beyond the 220 mm block."),
           "Engine / `bic` by depth, water case, whole cross-section: "
           + ", ".join(f"{lo + FRONT_MM}-{lo + FRONT_MM + 40} mm {np.mean([r['all'][lo:lo + 40].sum() for r in runs['c_line_water'].values()]) / np.mean([r['all'][lo:lo + 40].sum() for r in runs['bic_water'].values()]):.4f}"
                       for lo in range(0, 200, 40)) + ".",
           f"**Control 2 (water, R):** engine - `bic` = {water_gap:+.4f} ± {math.hypot(r_e[1], r_t[1]):.4f} MeV ({100 * water_gap / r_t[0]:+.1f}% of `bic`).", ""]

    # ../copper_elastic/results.md (laptop, same seeds), percent of MAIN's value: (hold - fix, its error, fix - main).
    d_laptop = {"R": (21.45, 0.07, -23.95), "P": (-2.08, 0.03, -6.73)}
    cells = []
    for k, (d, se, fix) in d_laptop.items():
        here_d = paired("c_hold_slab", "c_line_slab", k)
        base = stat("c_line_slab", k)[0]
        scale = 100 / (100 + fix)  # percent of main -> percent of line
        cells.append(f"{k}: here {100 * here_d[0] / base:+.2f} ± {100 * here_d[1] / base:.2f}% of line; laptop {d * scale:+.2f} ± {se * scale:.2f}% of line "
                     f"(from {d:+.2f}% of main; line - main was {fix:+.2f}% of main)")
    md += ["**Control 5 (hold - line here against the laptop's, same seeds):** " + "; ".join(cells) + ".", ""]

    for pair, title in ((("c_line", "c_hold"), "as planned"), (("c_lineSP", "c_holdSP"), "added: brass stopping power summed from copper and lead")):
        line, hold = (f"{p}_slab" for p in pair)
        if line not in runs:
            continue
        md += [f"**Decision table, {title}** (MeV per primary; ± standard error)", "",
               "| Quantity | line | hold | D = hold - line (same seeds) | `bic` | `bert` | `bert` - `bic` | line - `bic` | hold - `bic` |", "|---|---|---|---|---|---|---|---|---|"]
        for k in ("R", "Rown", "P", "T", "F", "R80"):
            lv, hv, bv, tv = stat(line, k), stat(hold, k), stat("bic_slab", k), stat("bert_slab", k)
            d = paired(hold, line, k)
            n = 4 if k != "R80" else 3
            md.append(f"| {LABELS[k].replace('**', '')} | {pm(*lv, n)} | {pm(*hv, n)} | {pm(*d, n)} | {pm(*bv, n)} | {pm(*tv, n)} | {pm(tv[0] - bv[0], math.hypot(tv[1], bv[1]), n)} | "
                      f"{pm(lv[0] - bv[0], math.hypot(lv[1], bv[1]), n)} | {pm(hv[0] - bv[0], math.hypot(hv[1], bv[1]), n)} |")
        lv, hv, bv, tv = stat(line, "R"), stat(hold, "R"), stat("bic_slab", "R"), stat("bert_slab", "R")
        d = abs(hv[0] - lv[0])
        se = max(math.hypot(lv[1], bv[1]), math.hypot(hv[1], bv[1]))
        spread = abs(tv[0] - bv[0])
        decidable = d > 3 * se and d > spread and d > abs(water_gap)
        nearer = "line" if abs(lv[0] - bv[0]) < abs(hv[0] - bv[0]) else "hold"
        outside = min(abs(lv[0] - bv[0]), abs(hv[0] - bv[0])) if not min(lv[0], hv[0]) <= bv[0] <= max(lv[0], hv[0]) else 0.0
        md += ["", f"Rule for A on R: |D| = {d:.4f}; 3 standard errors = {3 * se:.4f}; spread between the lists = {spread:.4f}; water-case difference = {abs(water_gap):.4f}. "
               f"|D| is {'larger than all three' if decidable else 'NOT larger than all three'}. Nearer to `bic`: **{nearer}** "
               f"(line {100 * (lv[0] / bv[0] - 1):+.1f}%, hold {100 * (hv[0] / bv[0] - 1):+.1f}% of `bic`). "
               + (f"`bic` lies outside the two candidates by {outside:.4f} MeV, {'more' if outside > d else 'less'} than |D|." if outside else "`bic` lies between the two candidates."),
               f"Relative standard error of R: `bic` {100 * bv[1] / bv[0]:.2f}%, `bert` {100 * tv[1] / tv[0]:.2f}% (limit 1%).", ""]

    md += ["**Ring by depth** (20-50 mm from the axis, 20 mm depth bands, MeV per primary x 1000; depth from the entry face)", ""]
    arms = [a for a in ("c_line_slab", "c_hold_slab", "c_lineSP_slab", "c_holdSP_slab", "bic_slab", "bert_slab", "noel_slab", "opt4_slab") if a in runs]
    md += ["| Depth, mm | " + " | ".join(names[a.replace("_slab", "")] for a in arms) + " |", "|---|" + "---|" * len(arms)]
    for lo in range(0, 180, 20):
        cells = [pm(*mean_se([1000 * r["ring"][lo : lo + 20].sum() for r in runs[a].values()]), 1) for a in arms]
        md.append(f"| {lo + FRONT_MM}-{lo + FRONT_MM + 20} | " + " | ".join(cells) + " |")
    md.append("")
    if "c_lineSP_slab" in runs:

        def band(arm: str, lo: int, hi: int) -> float:
            """Mean ring energy of an arm between two depths (mm from the entry face)."""
            return float(np.mean([r["ring"][lo - FRONT_MM : hi - FRONT_MM].sum() for r in runs[arm].values()]))

        md += ["**The ring's agreement is a sum of differences that cancel with depth.** Engine, line, brass stopping power summed, against `bic`: "
               + "; ".join(f"{lo}-{hi} mm {100 * (band('c_lineSP_slab', lo, hi) / band('bic_slab', lo, hi) - 1):+.1f}%" for lo, hi in ((20, 40), (80, 120), (160, 180), (20, 178))) + ".", ""]


def main() -> int:
    """Write results.md."""
    md = ["# Results: copper above 150 MeV and titanium against TOPAS/Geant4", "",
          "Written by `analyse.py`; do not edit. What is compared, and the rules, are in `PLAN.md`. Geant4 11.3.2, OpenTOPAS 4.3.0.", ""]
    cross_sections(md)
    slab(md)
    (HERE / "results.md").write_text("\n".join(md).rstrip("\n") + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
