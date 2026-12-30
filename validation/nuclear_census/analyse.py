"""analyse.py RUNS_DIR STEP1_DIR OUT_DIR: reduces the census runs to the tables of REPORT.md.

Reads runs/CASE_ENERGY_{on,off}_sSEED/census.json and census_profiles.f64 (written by an engine built with
-DNUCLEAR_CENSUS), and runs/grid_CASE_ENERGY/ for the check against the engine's own energy grid. Writes
OUT_DIR/results.md and OUT_DIR/results.json. Every "x +- y" is the mean over the seeds and its standard error,
std(ddof=1)/sqrt(n). Exits non-zero if a control fails.
"""

import itertools
import json
import sys
from pathlib import Path

import numpy as np

CASES = [("water", 100), ("water", 150), ("water", 200), ("layered", 150)]
SEEDS = range(101, 111)
CATS = ["PRIM", "SECP", "DEUT", "ALPHA"]
CAT_LABEL = {"PRIM": "primary proton", "SECP": "secondary proton", "DEUT": "deuteron", "ALPHA": "alpha"}
KINDS = ["PP", "EL", "INEL", "NULL"]
TYPES = ["p", "d", "a"]
MASS = {"p": 1.0, "d": 2.0, "a": 4.0}
CHARGE = {"p": 1.0, "d": 1.0, "a": 2.0}
NR = 101
failures: list[str] = []


def check(ok: bool, what: str) -> None:
    """Records a failed control; the script exits non-zero at the end if any failed."""
    if not ok:
        failures.append(what)


def pm(values: np.ndarray, digits: int = 4) -> str:
    """Mean and standard error of per-seed values, as text."""
    values = np.asarray(values, dtype=float)
    se = values.std(ddof=1) / np.sqrt(len(values)) if len(values) > 1 else float("nan")
    return f"{values.mean():.{digits}f} ± {se:.{digits}f}"


def load(runs: Path, case: str, energy: int, arm: str) -> list[dict]:
    """Loads the census of every seed of one arm, with its profile array [5, depth, r] in MeV."""
    out = []
    for seed in SEEDS:
        folder = runs / f"{case}_{energy}_{arm}_s{seed}"
        census = json.loads((folder / "census.json").read_text())
        ny = census["grid"][1]
        profile = np.fromfile(folder / "census_profiles.f64", "<f8").reshape(5, ny, NR)[:, ::-1, :]  # depth = ny-1-iy
        census["profile"] = profile
        out.append(census)
    return out


def per_primary(runs_: list[dict], group: str, key: str) -> np.ndarray:
    return np.array([r[group][key] / r["counts"]["FAMILIES"] for r in runs_])


def proton_range_table(step1: Path) -> tuple[np.ndarray, np.ndarray]:
    """CSDA range of a proton in water (mm) from the engine's stopping-power table, integrated from 0.5 MeV up.

    Below the first tabulated point (0.5 MeV, also the engine's energy cut) the remaining range is under 0.01 mm
    and is left out.
    """
    table = np.loadtxt(step1 / "engine" / "Materials" / "Water" / "G4_Stop_Pow.dat")
    energy, stop = table[1:, 0], table[1:, 1]  # MeV, MeV cm2/g; the first row is 0, 0
    inverse = 1.0 / stop
    range_cm = np.concatenate([[0.0], np.cumsum(0.5 * (inverse[1:] + inverse[:-1]) * np.diff(energy))])
    return energy, 10.0 * range_cm


def threshold_energy(kind: str, limit_mm: float, energy: np.ndarray, range_mm: np.ndarray) -> float:
    """Birth energy (MeV) at which a particle's CSDA range in water equals limit_mm: R = (m/z^2) R_p(T/m)."""
    scale = MASS[kind] / CHARGE[kind] ** 2
    return MASS[kind] * float(np.interp(limit_mm / scale, range_mm, energy))


def share_below(hist: np.ndarray, value_in_bins: float) -> float:
    """Fraction of a histogram below a value given in bin units, linear inside the bin."""
    total = hist.sum()
    if total == 0:
        return float("nan")
    whole = int(np.floor(value_in_bins))
    return float((hist[:whole].sum() + hist[whole] * (value_in_bins - whole)) / total)


def quantile(hist: np.ndarray, q: float, width: float) -> float:
    """Quantile of a histogram with bins of the given width, linear inside the bin."""
    cumulative = np.cumsum(hist) / hist.sum()
    k = int(np.searchsorted(cumulative, q))
    below = cumulative[k - 1] if k > 0 else 0.0
    return width * (k + (q - below) / max(cumulative[k] - below, 1e-300))


def r80_mm(idd: np.ndarray) -> float:
    """Depth past the peak where the depth profile of energy falls to 80% of its maximum, linear between bin centres."""
    peak = int(np.argmax(idd))
    level = 0.8 * idd[peak]
    k = peak
    while idd[k + 1] >= level:
        k += 1
    return k + 0.5 + (idd[k] - level) / (idd[k] - idd[k + 1])


def controls(on: list[dict], off: list[dict], name: str) -> list[str]:
    """Checks that could fail. Returns the lines for the report."""
    lines = []
    zero_keys_c = [
        k
        for k in off[0]["counts"]
        if k.startswith(("NUC_", "BIRTH_", "LOCAL_N", "FAMSUM", "END_SECP", "END_DEUT", "END_ALPHA"))
    ]
    zero_keys_c += ["STEPS_SECP", "STEPS_DEUT", "STEPS_ALPHA", "END_PRIM_INEL"]
    zero_keys_s = [
        k
        for k in off[0]["sums"]
        if k.startswith(
            (
                "NUC",
                "LOC_",
                "UNSC",
                "XFER",
                "BIRTH",
                "SC_CONT_S",
                "SC_CONT_D",
                "SC_CONT_A",
                "SC_HARD_S",
                "SC_HARD_D",
                "SC_HARD_A",
            )
        )
    ]
    worst_off = max(max(abs(r["counts"][k]) for k in zero_keys_c) for r in off)
    worst_off = max(worst_off, max(max(abs(r["sums"][k]) for k in zero_keys_s) for r in off))
    check(worst_off == 0, f"{name}: nuclear off gives a non-zero nuclear counter")
    positive = min(r["counts"]["NUC_PRIM_INEL"] for r in on)
    check(positive > 0, f"{name}: nuclear on gives no inelastic interaction (positive control)")
    lines.append(
        f"nuclear off: largest of {len(zero_keys_c) + len(zero_keys_s)} nuclear counters and sums over 10 runs = {worst_off:g}; "
        f"nuclear on, smallest inelastic count in a run = {positive}"
    )

    worst = {
        "family sums": 0,
        "pops": 0,
        "ends": 0,
        "steps": 0,
        "open families": 0,
        "anomalous lanes": 0,
        "families vs engine": 0,
        "family histogram": 0,
    }
    worst_local = 0.0
    worst_profile = 0.0
    for r in on + off:
        c, s = r["counts"], r["sums"]
        nuc = {k: sum(c[f"NUC_{cat}_{k}"] for cat in CATS) for k in KINDS}
        births = c["BIRTH_P"] + c["BIRTH_D"] + c["BIRTH_A"]
        ends = sum(v for k, v in c.items() if k.startswith("END_"))
        worst["family sums"] = max(
            worst["family sums"],
            abs(c["FAMSUM_SEC"] - births),
            abs(c["FAMSUM_INEL"] - nuc["INEL"]),
            abs(c["FAMSUM_EL"] - nuc["EL"]),
            abs(c["FAMSUM_PP"] - nuc["PP"]),
            abs(c["FAMSUM_NULL"] - nuc["NULL"]),
        )
        worst["pops"] = max(worst["pops"], abs(c["POPS"] - c["FAMILIES"] - births), abs(c["POPS_PRIM"] - c["FAMILIES"]))
        worst["ends"] = max(worst["ends"], abs(ends - c["POPS"]))
        worst["steps"] = max(worst["steps"], abs(c["LANE_STEPS"] - sum(c[f"STEPS_{cat}"] for cat in CATS)))
        worst["open families"] = max(worst["open families"], c["FAM_OPEN"])
        worst["anomalous lanes"] = max(worst["anomalous lanes"], c["ANOMALY_LANE"])
        worst["families vs engine"] = max(worst["families vs engine"], abs(c["FAMILIES"] - r["primaries_reported_by_engine"]))
        worst["family histogram"] = max(
            worst["family histogram"],
            abs(sum(r["fam_size"]) - c["FAMILIES"]),
            abs(sum(k * v for k, v in enumerate(r["fam_size"])) - births),
        )
        local = sum(v for k, v in s.items() if k.startswith("LOC_"))
        worst_local = max(worst_local, abs(local - s["NUC_LOCAL"]) / c["FAMILIES"])
        scored = sum(v for k, v in s.items() if k.startswith("SC_")) + s["NUC_LOCAL"]
        worst_profile = max(worst_profile, abs(r["profile"].sum() - scored) / c["FAMILIES"])
    for what, value in worst.items():
        check(value == 0, f"{name}: {what} differ by {value}")
    check(worst_local < 1e-6, f"{name}: on-the-spot nuclear energy, parts against total: {worst_local} MeV per primary")
    check(worst_profile < 1e-6, f"{name}: profile sum against scored energy: {worst_profile} MeV per primary")
    lines.append("independent sums, largest difference over 20 runs: " + "; ".join(f"{k} {v}" for k, v in worst.items()))
    lines.append(
        f"on-the-spot nuclear energy, six parts summed where they arise against the total summed from the return value: "
        f"{worst_local:.2e} MeV per primary; depth-radius tallies against the scored totals: {worst_profile:.2e} MeV per primary"
    )
    return lines


def grid_check(runs: Path, step1: Path, case: str, energy: int) -> str:
    """Census scored energy against the engine's own Energy grid, same run."""
    folder = runs / f"grid_{case}_{energy}"
    census = json.loads((folder / "census.json").read_text())
    n = census["counts"]["FAMILIES"]
    s = census["sums"]
    scored = (sum(v for k, v in s.items() if k.startswith("SC_")) + s["NUC_LOCAL"]) / n
    line = f"census scored {scored:.5f} MeV per primary"
    energy_raw = folder / "Energy.raw"
    if energy_raw.exists():
        grid = np.fromfile(energy_raw, "<f4").astype(np.float64).sum() / 1e6  # eV per primary -> MeV per primary
        line += f"; engine Energy grid {grid:.5f}; difference {scored - grid:+.5f} ({(scored - grid) / grid * 100:+.4f}%)"
        check(
            abs(scored - grid) / grid < 1e-3, f"{case} {energy}: census scored energy and engine grid differ by more than 0.1%"
        )
    else:
        line += "; engine grids already removed (figure recorded in REPORT.md)"
    return line


def main() -> None:
    runs, step1, out_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
    energy_grid, range_mm = proton_range_table(step1)
    md: list[str] = []
    results: dict = {}

    for case, energy in CASES:
        name = f"{case} {energy} MeV"
        on, off = load(runs, case, energy, "on"), load(runs, case, energy, "off")
        n_total = sum(r["counts"]["FAMILIES"] for r in on)
        res: dict = {"primaries_on": n_total}
        results[name] = res
        md.append(f"\n## {name}\n")
        md.append(
            f"{len(on)} runs with nuclear on and {len(off)} with nuclear off, {on[0]['counts']['FAMILIES']} primaries each, {on[0]['threads']} threads.\n"
        )

        md.append("**Controls**\n")
        for line in controls(on, off, name):
            md.append(f"- {line}")
        md.append(f"- {grid_check(runs, step1, case, energy)}")

        # 1. interactions
        md.append(
            "\n**Nuclear interactions per primary** (calls of `Compute_Nuclear_interaction`; count = events simulated, weighted = sum of the projectile's weight)\n"
        )
        md.append(
            "| Projectile | Elastic on hydrogen | Elastic on a heavier nucleus | Inelastic | No interaction | Inelastic, weighted |"
        )
        md.append("|---|---|---|---|---|---|")
        for cat in CATS:
            cells = [pm(per_primary(on, "counts", f"NUC_{cat}_{k}"), 5) for k in KINDS]
            md.append(
                f"| {CAT_LABEL[cat]} | " + " | ".join(cells) + f" | {pm(per_primary(on, 'sums', f'NUCW_{cat}_INEL'), 5)} |"
            )
        tot = {k: sum(per_primary(on, "counts", f"NUC_{cat}_{k}") for cat in CATS) for k in KINDS}
        md.append("| all | " + " | ".join(pm(tot[k], 5) for k in KINDS) + " | |")
        res["elastic_per_primary"] = pm(tot["PP"] + tot["EL"], 5)
        res["inelastic_per_primary"] = pm(tot["INEL"], 5)
        md.append(
            f"\nElastic, both kinds, all projectiles: {res['elastic_per_primary']}. Inelastic, all projectiles: {res['inelastic_per_primary']}."
        )

        # 1. secondaries
        md.append("\n**Secondaries followed per primary**\n")
        md.append("| Type | Followed (count) | Sum of weights | Mean weight | Share born in generation 1 / 2 / 3 / 4+ |")
        md.append("|---|---|---|---|---|")
        for t, key in zip(TYPES, ["P", "D", "A"]):
            count = per_primary(on, "counts", f"BIRTH_{key}")
            weight = per_primary(on, "sums", f"BIRTH_W_{key}")
            gen = np.sum([r[f"birth_gen_{t}"] for r in on], axis=0).astype(float)
            g = gen / gen.sum()
            md.append(
                f"| {t} | {pm(count, 5)} | {pm(weight, 5)} | {weight.mean() / count.mean():.4f} | "
                f"{g[1]:.4f} / {g[2]:.4f} / {g[3]:.5f} / {g[4:].sum():.6f} |"
            )
        pp = per_primary(on, "counts", "BIRTH_P_FROM_PP")
        all_sec = sum(per_primary(on, "counts", f"BIRTH_{k}") for k in "PDA")
        res["secondaries_per_primary"] = pm(all_sec, 5)
        md.append(
            f"\nOf the secondary protons, {pm(pp, 5)} per primary are recoil protons of elastic scattering on hydrogen. All types together: {res['secondaries_per_primary']} per primary."
        )

        fam = np.sum([r["fam_size"] for r in on], axis=0)
        fam_gen = np.sum([r["fam_gen"] for r in on], axis=0)
        peak = np.sum([r["fam_peak_live"] for r in on], axis=0)
        maxima = {k: max(r["maxima"][k] for r in on) for k in on[0]["maxima"]}
        res["maxima"] = maxima
        md.append(f"\n**Family of one primary** ({n_total} families). Size = secondaries followed, the primary not counted.\n")
        md.append("| Size | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10+ | max seen |")
        md.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        md.append(
            "| Families | "
            + " | ".join(str(int(v)) for v in fam[:10])
            + f" | {int(fam[10:].sum())} | {maxima['MAX_FAM_SIZE']} |"
        )
        md.append("| Share | " + " | ".join(f"{v / n_total:.2e}" for v in fam[:10]) + f" | {fam[10:].sum() / n_total:.2e} | |")
        md.append("\n| Deepest generation in the family | 0 | 1 | 2 | 3 | 4 | 5 | 6+ | max seen |")
        md.append("|---|---|---|---|---|---|---|---|---|")
        md.append(
            "| Families | "
            + " | ".join(str(int(v)) for v in fam_gen[:6])
            + f" | {int(fam_gen[6:].sum())} | {maxima['MAX_FAM_GEN']} |"
        )
        md.append(
            "\n| Most members alive at once (waiting or in flight, primary included) | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8+ | max seen |"
        )
        md.append("|---|---|---|---|---|---|---|---|---|---|")
        md.append(
            "| Families | "
            + " | ".join(str(int(v)) for v in peak[1:8])
            + f" | {int(peak[8:].sum())} | {maxima['MAX_FAM_PEAK_LIVE']} |"
        )
        md.append(
            f"\nMost inelastic interactions in one family: {maxima['MAX_FAM_INEL']}; most elastic: {maxima['MAX_FAM_EL']}."
        )

        # 2. buffer
        stack = np.sum([r["stack"] for r in on], axis=0)
        waiting = np.sum([r["sec_waiting"] for r in on], axis=0)
        stack_off = max(r["maxima"]["MAX_STACK"] for r in off)
        md.append(
            "\n**Buffer `HadronToSimulate[150]`** (one per thread; primaries wait in it too, 16 are generated at a time)\n"
        )
        md.append(
            f"- Largest number waiting at once: {maxima['MAX_STACK']} of 150 (nuclear off: {stack_off}). Highest slot written: {maxima['MAX_SLOT_WRITTEN']}. "
            f"Pushes to slot 150 or beyond: {sum(r['counts']['PUSH_AT_OR_PAST_150'] for r in on)}."
        )
        md.append(
            f"- Largest number of secondaries waiting at once (buffer minus waiting primaries): {maxima['MAX_SEC_WAITING']}."
        )
        cumulative = np.cumsum(waiting) / waiting.sum()
        md.append(
            "- Secondaries waiting, sampled after every vector step: none "
            + f"{waiting[0] / waiting.sum():.4f}"
            + " of steps; "
            + ", ".join(
                f"{q} quantile = {int(np.searchsorted(cumulative, float(q)))}" for q in ("0.99", "0.999", "0.9999", "0.999999")
            )
            + "."
        )
        md.append(
            "- Buffer depth after a vector step, share of steps: "
            + ", ".join(f"≥{k}: {stack[k:].sum() / stack.sum():.2e}" for k in (16, 18, 20, 24, 28, 32))
            + "."
        )

        # 3. birth energy and range
        md.append("\n**Secondaries at birth**\n")
        md.append(
            "| Type | Mean energy, MeV | Quantiles 10% / 50% / 90% / 99%, MeV | Max, MeV | Energy at which the range in water is 1 mm, MeV | Share with range in water under 1 mm | Share whose track was under 1 mm | Share that ended within 1 mm of birth | Median track, mm |"
        )
        md.append("|---|---|---|---|---|---|---|---|---|")
        for t, key in zip(TYPES, ["P", "D", "A"]):
            hist = np.sum([r[f"birth_T_{t}"] for r in on], axis=0).astype(float)
            mean_T = np.array([r["sums"][f"BIRTH_T_{key}"] / r["counts"][f"BIRTH_{key}"] for r in on])
            threshold = threshold_energy(t, 1.0, energy_grid, range_mm)
            csda = np.array([share_below(np.array(r[f"birth_T_{t}"], float), threshold / 0.25) for r in on])
            path = np.array([share_below(np.array(r[f"path_fine_{t}"], float), 20.0) for r in on])
            disp = np.array([share_below(np.array(r[f"disp_fine_{t}"], float), 20.0) for r in on])
            path_coarse = np.sum([r[f"path_coarse_{t}"] for r in on], axis=0).astype(float)
            path_fine = np.sum([r[f"path_fine_{t}"] for r in on], axis=0).astype(float)
            median = (
                quantile(path_fine, 0.5, 0.05)
                if path_fine[:-1].sum() > 0.5 * path_fine.sum()
                else quantile(path_coarse, 0.5, 1.0)
            )
            quantiles = " / ".join(f"{quantile(hist, q, 0.25):.2f}" for q in (0.1, 0.5, 0.9, 0.99))
            md.append(
                f"| {t} | {pm(mean_T, 3)} | {quantiles} | {max(r['max_birth_T_MeV'][TYPES.index(t)] for r in on):.1f} | {threshold:.2f} | "
                f"{pm(csda)} | {pm(path)} | {pm(disp)} | {median:.2f} |"
            )
            res[f"share_range_under_1mm_{t}"] = pm(csda)
        md.append(
            "\nHow secondaries ended (share of each type): "
            + "; ".join(
                f"{CAT_LABEL[cat]}: stopped {sum(r['counts'][f'END_{cat}_STOP'] for r in on) / max(1, sum(sum(r['counts'][f'END_{cat}_{e}'] for e in ('STOP', 'INEL', 'ESC')) for r in on)):.4f}, "
                f"inelastic {sum(r['counts'][f'END_{cat}_INEL'] for r in on) / max(1, sum(sum(r['counts'][f'END_{cat}_{e}'] for e in ('STOP', 'INEL', 'ESC')) for r in on)):.4f}, "
                f"left the grid {sum(r['counts'][f'END_{cat}_ESC'] for r in on) / max(1, sum(sum(r['counts'][f'END_{cat}_{e}'] for e in ('STOP', 'INEL', 'ESC')) for r in on)):.5f}"
                for cat in CATS
            )
            + "."
        )

        # 4. energy budget
        md.append("\n**Energy per primary, MeV**\n")
        md.append("| Where it goes | Nuclear on | Share of beam | Nuclear off |")
        md.append("|---|---|---|---|")
        e_in = per_primary(on, "sums", "E_IN")

        def row(
            label: str, keys: list[str], on: list[dict] = on, off: list[dict] = off, e_in: np.ndarray = e_in
        ) -> np.ndarray:
            v_on = sum(per_primary(on, "sums", k) for k in keys)
            v_off = sum(per_primary(off, "sums", k) for k in keys)
            md.append(f"| {label} | {pm(v_on)} | {v_on.mean() / e_in.mean() * 100:.3f}% | {pm(v_off)} |")
            return v_on

        md.append(f"| Beam energy at generation | {pm(e_in, 5)} | 100% | {pm(per_primary(off, 'sums', 'E_IN'), 5)} |")
        parts = [
            row("Scored by primary protons", ["SC_CONT_PRIM", "SC_HARD_PRIM"]),
            row("Scored by secondary protons", ["SC_CONT_SECP", "SC_HARD_SECP"]),
            row("Scored by deuterons", ["SC_CONT_DEUT", "SC_HARD_DEUT"]),
            row("Scored by alphas", ["SC_CONT_ALPHA", "SC_HARD_ALPHA"]),
            row("Scored on the spot at a nuclear interaction", ["NUC_LOCAL"]),
        ]
        row('  of which: inelastic, "recoils" fraction', ["LOC_INEL_RECOIL"])
        row("  of which: elastic, recoil of the struck nucleus", ["LOC_EL_RECOIL"])
        row("  of which: secondaries under the energy cut", ["LOC_PP_SUBCUT", "LOC_INEL_P", "LOC_INEL_D", "LOC_INEL_A"])
        parts.append(
            row(
                "Not scored: removed at inelastic interactions (neutrons, gammas, binding; by difference at each interaction)",
                [f"UNSC_{c}" for c in CATS],
            )
        )
        parts.append(row("Not scored: carried out of the grid", [f"ESC_{c}" for c in CATS]))
        residual = e_in - sum(parts)
        md.append(
            f"| Residual (beam minus all of the above) | {residual.mean():.2e} (largest run {np.abs(residual).max():.2e}) | | |"
        )
        res["residual_MeV"] = float(np.abs(residual).max())
        res["unscored_MeV"] = pm(parts[5])
        check(np.abs(residual).max() < 1e-4, f"{name}: energy residual {np.abs(residual).max()} MeV per primary")
        xfer = [pm(per_primary(on, "sums", f"XFER_{k}")) for k in "PDA"]
        md.append(
            f"\nEnergy given to followed secondaries at birth, MeV per primary: protons {xfer[0]}, deuterons {xfer[1]}, alphas {xfer[2]}."
        )
        unsc = {c: per_primary(on, "sums", f"UNSC_{c}") for c in CATS}
        md.append(
            "Removed at inelastic interactions, by projectile: "
            + ", ".join(f"{CAT_LABEL[c]} {pm(unsc[c])}" for c in CATS)
            + "."
        )
        hard = ", ".join(f"{CAT_LABEL[c]} {pm(per_primary(on, 'sums', f'SC_HARD_{c}'))}" for c in CATS)
        md.append(
            f"Part of the scored energy that goes through the second scoring call of a step (delta electron, or what a particle has left under the cut after one), MeV per primary: {hard}."
        )

        # 5. dose shares
        total_idd = np.mean([r["profile"].sum(axis=(0, 2)) / r["counts"]["FAMILIES"] for r in on], axis=0)
        r80 = r80_mm(total_idd)
        res["r80_mm"] = r80
        md.append(
            f"\n**Share of deposited energy by particle type against depth** (all radii; R80 of the energy profile = {r80:.2f} mm, peak bin {int(np.argmax(total_idd))}-{int(np.argmax(total_idd)) + 1} mm)\n"
        )
        md.append(
            "| Depth, mm | MeV per primary in the band | Primary | Secondary proton | Deuteron | Alpha | Nuclear, on the spot |"
        )
        md.append("|---|---|---|---|---|---|---|")
        edges = [round(r80 * k / 10) for k in range(10)] + [
            int(np.floor(r80)) - 5,
            int(np.floor(r80)) + 1,
            int(np.floor(r80)) + 6,
            int(np.floor(r80)) + 31,
            on[0]["grid"][1],
        ]
        edges = sorted(set(edges))
        for lo, hi in itertools.pairwise(edges):
            band = np.array([r["profile"][:, lo:hi, :].sum(axis=(1, 2)) / r["counts"]["FAMILIES"] for r in on])  # [seed, cat]
            if band.sum() == 0:
                continue  # nothing is deposited in this band
            shares = band / band.sum(axis=1, keepdims=True)
            md.append(
                f"| {lo}-{hi} | {pm(band.sum(axis=1))} | "
                + " | ".join(pm(shares[:, k] * 100, 3) + "%" for k in range(5))
                + " |"
            )
        if case == "layered":
            md.append("\nBy layer:\n")
            md.append(
                "| Layer, depth in mm | MeV per primary in the layer | Primary | Secondary proton | Deuteron | Alpha | Nuclear, on the spot |"
            )
            md.append("|---|---|---|---|---|---|---|")
            layers = [
                ("water", 0, 40),
                ("bone", 40, 50),
                ("water", 50, 60),
                ("lung", 60, 120),
                ("water", 120, 140),
                ("air", 140, 150),
                ("water", 150, 350),
            ]
            for material, lo, hi in layers:
                band = np.array([r["profile"][:, lo:hi, :].sum(axis=(1, 2)) / r["counts"]["FAMILIES"] for r in on])
                shares = band / band.sum(axis=1, keepdims=True)
                md.append(
                    f"| {material} {lo}-{hi} | {pm(band.sum(axis=1), 5)} | "
                    + " | ".join(pm(shares[:, k] * 100, 3) + "%" for k in range(5))
                    + " |"
                )
        mid = round(r80 / 2)
        md.append(
            f"\n**Share by particle type against distance from the beam axis, depth {mid - 2}-{mid + 3} mm (mid-range)**\n"
        )
        md.append(
            "| Radius, mm | Share of the slab's energy in this ring | Primary | Secondary proton | Deuteron | Alpha | Nuclear, on the spot |"
        )
        md.append("|---|---|---|---|---|---|---|")
        for lo, hi in [(0, 5), (5, 10), (10, 15), (15, 20), (20, 30), (30, 50), (50, 100), (100, 101)]:
            ring = np.array([r["profile"][:, mid - 2 : mid + 3, lo:hi].sum(axis=(1, 2)) for r in on])
            slab = np.array([r["profile"][:, mid - 2 : mid + 3, :].sum() for r in on])
            if ring.sum(axis=1).min() == 0:
                continue  # nothing is deposited in this ring in at least one run
            shares = ring / ring.sum(axis=1, keepdims=True)
            label = f"{lo}-{hi}" if hi <= 100 else "100 and beyond"
            md.append(
                f"| {label} | {pm(ring.sum(axis=1) / slab, 6)} | "
                + " | ".join(pm(shares[:, k] * 100, 2) + "%" for k in range(5))
                + " |"
            )
        whole = np.array([r["profile"].sum(axis=(1, 2)) for r in on])
        shares = whole / whole.sum(axis=1, keepdims=True)
        md.append(
            "\nWhole grid: "
            + ", ".join(
                f"{label} {pm(shares[:, k] * 100, 3)}%"
                for k, label in enumerate(["primary", "secondary proton", "deuteron", "alpha", "nuclear on the spot"])
            )
            + "."
        )
        res["dose_share_percent"] = {
            label: pm(shares[:, k] * 100, 3)
            for k, label in enumerate(["primary", "secondary proton", "deuteron", "alpha", "nuclear on the spot"])
        }

        # 6. steps
        md.append("\n**Particle steps per primary** (one lane of one call of `hadron_step`)\n")
        md.append("| Particle | Nuclear on | Nuclear off |")
        md.append("|---|---|---|")
        for cat in CATS:
            md.append(
                f"| {CAT_LABEL[cat]} | {pm(per_primary(on, 'counts', f'STEPS_{cat}'), 3)} | {pm(per_primary(off, 'counts', f'STEPS_{cat}'), 3)} |"
            )
        steps_on, steps_off = per_primary(on, "counts", "LANE_STEPS"), per_primary(off, "counts", "LANE_STEPS")
        md.append(f"| all | {pm(steps_on, 3)} | {pm(steps_off, 3)} |")
        vec_on, vec_off = per_primary(on, "counts", "VECTOR_STEPS"), per_primary(off, "counts", "VECTOR_STEPS")
        res["steps_on_over_off"] = float(steps_on.mean() / steps_off.mean())
        res["steps_on"] = pm(steps_on, 3)
        res["steps_off"] = pm(steps_off, 3)
        md.append(
            f"\nOn over off, all particles: {steps_on.mean() / steps_off.mean():.4f}. Secondaries are {(1 - per_primary(on, 'counts', 'STEPS_PRIM').mean() / steps_on.mean()) * 100:.2f}% of the steps with nuclear on."
        )
        md.append(
            f"Calls of `hadron_step` (16 lanes each) per primary: on {pm(vec_on, 3)}, off {pm(vec_off, 3)}; mean lanes busy per call: on {steps_on.mean() / vec_on.mean():.3f}, off {steps_off.mean() / vec_off.mean():.3f}."
        )

    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "results.md").write_text("\n".join(md) + "\n")
    (out_dir / "results.json").write_text(json.dumps(results, indent=1) + "\n")
    if failures:
        sys.exit("CONTROL FAILED:\n" + "\n".join(failures))
    print("all controls passed")


if __name__ == "__main__":
    main()
