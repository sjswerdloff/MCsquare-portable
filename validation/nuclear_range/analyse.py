"""Dose effect of each nuclear-range fix against the unfixed engine (validation/nuclear_range/PLAN.md).

Reads the reduced runs that campaign.sh leaves in RESULTS_DIR (one .npz from reduce.py and one census .json per run,
named <arm>_<energy>_s<seed>), and writes results.md and results.json next to this file. Arms: base, f1 (top of the
range), f2 (bottom), f3 (no nuclear interactions for deuterons and alphas), all (the three together).

A difference is the mean over seeds of (arm minus base) for the same seed; its standard error is the standard deviation
of those differences over the root of their number. Exits non-zero if a control fails.

Usage:
    python analyse.py RESULTS_DIR [FIRST_SEED LAST_SEED [OUT_DIR]]     (default seeds 101 to 130, written next to this file)
"""

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from idd_r80 import r80  # the repository's R80 rule

ENERGIES = (150, 250)
ARMS = ("f1", "f2", "f3", "all")
ARM_LABEL = {"base": "Base", "f1": "Fix 1, top", "f2": "Fix 2, bottom", "f3": "Fix 3, ions", "all": "All three"}
SEEDS = tuple(range(101, 131))  # main() replaces this when a seed range is given
PRIMARIES = 1_000_000
# "Matters for dose", fixed in PLAN.md: percent of the base value, or mm for R80.
MATTERS = {"idd_total": 0.1, "idd_entry": 0.1, "idd_mid": 0.1, "idd_peak": 0.1, "ring": 1.0, "r80": 0.02}
QUANTITY_LABEL = {
    "idd_total": "Depth dose, whole",
    "idd_entry": "Depth dose, first 10 mm",
    "idd_mid": "Depth dose, 10 mm at half range",
    "idd_peak": "Depth dose, peak height",
    "ring": "Ring 20 to 50 mm, entry to R80",
    "r80": "R80",
}
PROJECTILES = (("PRIM", "Primary proton"), ("SECP", "Secondary proton"), ("DEUT", "Deuteron"), ("ALPHA", "Alpha"))
KINDS = (("PP", "elastic on hydrogen"), ("EL", "elastic on a heavier nucleus"), ("INEL", "inelastic"), ("NULL", "selected, none happened"))

failures: list[str] = []


def check(ok: bool, message: str) -> None:
    """Record a failed control."""
    if not ok:
        failures.append(message)


def load(results: Path, arm: str, energy: int) -> list[dict] | None:
    """All seeds of one arm, or None if the arm was not run at this energy."""
    runs = []
    for seed in SEEDS:
        stem = results / f"{arm}_{energy}_s{seed}"
        if not stem.with_suffix(".npz").exists():
            continue
        dose = np.load(stem.with_suffix(".npz"))
        census = json.loads(stem.with_suffix(".json").read_text())
        check(census["seed"] == seed and census["nuclear_on"] == 1, f"{stem.name}: wrong seed or nuclear off")
        check(census["primaries_reported_by_engine"] == PRIMARIES, f"{stem.name}: primaries {census['primaries_reported_by_engine']}")
        runs.append({"seed": seed, "idd": dose["idd"], "ring": dose["ring"], "radial": dose["radial"], "census": census})
    if not runs:
        return None
    check(len(runs) == len(SEEDS), f"{arm} {energy}: {len(runs)} of {len(SEEDS)} seeds")
    return runs


def run_r80(idd: np.ndarray) -> float:
    """R80 in mm from the entry face; depth bin k is centred on k + 0.5 mm."""
    value, multiple = r80(np.arange(idd.size) + 0.5, idd)
    if value is None or multiple:
        raise SystemExit("R80 not found, or found more than once")
    return value


def quantities(run: dict, ref_r80: float) -> dict[str, float]:
    """The planned dose quantities of one run. ref_r80 is the base's mean R80 at this energy, which fixes the regions."""
    idd, ring = run["idd"], run["ring"]
    half = round(ref_r80 / 2)
    return {
        "idd_total": float(idd.sum()),
        "idd_entry": float(idd[:10].sum()),
        "idd_mid": float(idd[half - 5 : half + 5].sum()),
        "idd_peak": float(idd.max()),
        "ring": float(ring[: int(np.floor(ref_r80))].sum()),
        "r80": run_r80(idd),
    }


def balance(census: dict) -> dict[str, float]:
    """Energy per primary in MeV: beam, scored, carried out of the grid, removed unscored, and what is left over."""
    s, n = census["sums"], census["counts"]["FAMILIES"]
    scored = sum(v for k, v in s.items() if k.startswith("SC_")) + s["NUC_LOCAL"]
    escaped = sum(v for k, v in s.items() if k.startswith("ESC_"))
    removed = sum(v for k, v in s.items() if k.startswith("UNSC_"))
    out = {"beam": s["E_IN"] / n, "scored": scored / n, "escaped": escaped / n, "removed": removed / n}
    out["residual"] = out["beam"] - out["scored"] - out["escaped"] - out["removed"]
    for key in ("PRIM", "SECP", "DEUT", "ALPHA"):
        out[f"removed_{key}"] = s[f"UNSC_{key}"] / n
    return out


def interactions(census: dict) -> dict[str, float]:
    """Interactions per primary, by projectile and kind (particles as followed, not weighted)."""
    c = census["counts"]
    return {f"{p}_{k}": c[f"NUC_{p}_{k}"] / c["FAMILIES"] for p, _ in PROJECTILES for k, _ in KINDS}


def mean_se(values: np.ndarray) -> tuple[float, float]:
    """Mean and its standard error."""
    values = np.asarray(values, dtype=float)
    return float(values.mean()), float(values.std(ddof=1) / np.sqrt(values.size))


def paired(arm: list[dict], base: list[dict], key_fn) -> tuple[float, float]:
    """Mean and standard error of (arm minus base) over the seeds both have."""
    by_seed = {r["seed"]: r for r in base}
    return mean_se(np.array([key_fn(r) - key_fn(by_seed[r["seed"]]) for r in arm]))


def verdict(diff: float, se: float, matters: float) -> tuple[str, str]:
    """(how to read the difference, whether it reaches 'matters for dose')."""
    if se == 0:
        return ("identical in every seed" if diff == 0 else "differs, no spread"), "no" if abs(diff) < matters else "yes"
    ratio = abs(diff) / se
    if ratio > 3:
        reading = "seen"
    elif ratio > 2:
        reading = "seen, marginal (2 to 3 standard errors)"
    else:
        reading = f"not seen, smaller than {abs(diff) + 2 * se:.2g}"
    # Against the limit, with 2 standard errors either way.
    if abs(diff) - 2 * se > matters:
        reach = "yes"
    elif abs(diff) + 2 * se < matters:
        reach = "no"
    else:
        reach = "cannot say"
    return reading, reach


def main() -> int:
    """Write results.md and results.json; return 1 if a control failed."""
    global SEEDS
    results = Path(sys.argv[1])
    if len(sys.argv) > 3:
        SEEDS = tuple(range(int(sys.argv[2]), int(sys.argv[3]) + 1))
    here = Path(sys.argv[4]) if len(sys.argv) > 4 else Path(__file__).resolve().parent
    md: list[str] = ["# Results: nuclear range and ions", "",
                     f"Written by `analyse.py`. Uncertainties are standard errors over {len(SEEDS)} seeds ({SEEDS[0]} to {SEEDS[-1]}) of 1e6 primaries.", ""]
    out: dict = {}
    for energy in ENERGIES:
        base = load(results, "base", energy)
        if base is None:
            raise SystemExit(f"no base runs at {energy} MeV in {results}")
        ref_r80 = float(np.mean([run_r80(r["idd"]) for r in base]))
        for r in base:
            r["q"] = quantities(r, ref_r80)
        res = out[str(energy)] = {"base_r80_mm": ref_r80, "arms": {}}
        md += [f"## Water, {energy} MeV", ""]
        base_q = {k: mean_se(np.array([r["q"][k] for r in base])) for k in MATTERS}
        md += [f"Base R80 {base_q['r80'][0]:.4f} ± {base_q['r80'][1]:.4f} mm. Relative standard error of one base quantity: "
               + ", ".join(f"{QUANTITY_LABEL[k].lower()} {100 * base_q[k][1] / base_q[k][0]:.4f}%" for k in MATTERS if k != "r80") + ".", ""]

        loaded = {a: load(results, a, energy) for a in ARMS}
        arms = {a: runs for a, runs in loaded.items() if runs is not None}  # fix 1 is not run at 150 MeV
        md += ["### Dose", "", "Difference from the base, in percent of the base (R80 in mm).", "",
               "| Fix | Quantity | Difference | Standard error | Reading | Reaches \"matters for dose\" |", "|---|---|---|---|---|---|"]
        for arm, runs in arms.items():
            for r in runs:
                r["q"] = quantities(r, ref_r80)
            res["arms"][arm] = {}
            for k, limit in MATTERS.items():
                scale = 1.0 if k == "r80" else 100.0 / base_q[k][0]
                d, se = paired(runs, base, lambda r, k=k: r["q"][k])
                d, se = d * scale, se * scale
                reading, reach = verdict(d, se, limit)
                unit = " mm" if k == "r80" else "%"
                md.append(f"| {ARM_LABEL[arm]} | {QUANTITY_LABEL[k]} | {d:+.4f}{unit} | {se:.4f}{unit} | {reading}{unit if 'smaller' in reading else ''} | {reach} (limit {limit}{unit}) |")
                res["arms"][arm][k] = {"difference": d, "standard_error": se, "unit": unit.strip(), "reading": reading, "reaches_matters": reach}
        md.append("")

        # Not in the plan: the depth dose band by band, so that nothing between the planned regions is hidden.
        md += ["### Depth dose in 10 mm bands (descriptive, not in the plan)", "",
               "Difference from the base in percent of the base's dose in the band ± standard error. Bands up to the base R80.", "",
               "| Depth, mm | " + " | ".join(ARM_LABEL[a] for a in arms) + " |", "|---|" + "---|" * len(arms)]
        for b in range(int(np.ceil(ref_r80 / 10))):
            cells = []
            for runs in arms.values():
                ref = np.mean([r["idd"][10 * b : 10 * b + 10].sum() for r in base])
                d, se = paired(runs, base, lambda r, b=b: r["idd"][10 * b : 10 * b + 10].sum())
                cells.append(f"{100 * d / ref:+.3f} ± {100 * se / ref:.3f}")
            md.append(f"| {10 * b}-{10 * b + 10} | " + " | ".join(cells) + " |")
        md.append("")

        md += ["### Depth dose in 1 mm slices, first 15 mm (descriptive, not in the plan)", "",
               "Difference from the base in percent of the base's dose in the slice ± standard error.", "",
               "| Depth, mm | " + " | ".join(ARM_LABEL[a] for a in arms) + " |", "|---|" + "---|" * len(arms)]
        for k in range(15):
            ref = np.mean([r["idd"][k] for r in base])
            cells = []
            for runs in arms.values():
                d, se = paired(runs, base, lambda r, k=k: r["idd"][k])
                cells.append(f"{100 * d / ref:+.2f} ± {100 * se / ref:.2f}")
            md.append(f"| {k}-{k + 1} | " + " | ".join(cells) + " |")
        md.append("")

        md += ["### Energy balance, MeV per primary", "", "| | " + " | ".join(ARM_LABEL[a] for a in ("base", *arms)) + " |",
               "|---|" + "---|" * (1 + len(arms))]
        every = {"base": base, **arms}
        bal = {a: [balance(r["census"]) for r in runs] for a, runs in every.items()}
        rows = (("beam", "Beam"), ("scored", "Scored"), ("escaped", "Carried out of the grid"), ("removed", "Removed unscored at inelastic interactions"),
                ("removed_PRIM", "of which by primary protons"), ("removed_SECP", "of which by secondary protons"),
                ("removed_DEUT", "of which by deuterons"), ("removed_ALPHA", "of which by alphas"))
        for key, label in rows:
            cells = []
            for a in every:
                m, se = mean_se(np.array([b[key] for b in bal[a]]))
                cells.append(f"{m:.4f} ± {se:.4f}")
            md.append(f"| {label} | " + " | ".join(cells) + " |")
        worst = {a: max(abs(b["residual"]) for b in bal[a]) for a in every}
        md.append("| Beam minus the three, largest of the runs | " + " | ".join(f"{worst[a]:.1e}" for a in every) + " |")
        md.append("")
        for a in every:
            check(worst[a] < 1e-4, f"{a} {energy}: energy residual {worst[a]} MeV per primary")
        res["balance"] = {a: {k: mean_se(np.array([b[k] for b in bal[a]])) for k in bal[a][0]} | {"largest_residual": worst[a]} for a in every}
        md += ["Scored and removed, difference from the base:", ""]
        for a, runs in arms.items():
            by_seed = {r["seed"]: balance(r["census"]) for r in base}
            parts = []
            for key in ("scored", "removed", "escaped"):
                d, se = mean_se(np.array([balance(r["census"])[key] - by_seed[r["seed"]][key] for r in runs]))
                parts.append(f"{key} {d:+.4f} ± {se:.4f}")
            md.append(f"- {ARM_LABEL[a]}: " + ", ".join(parts) + " MeV per primary")
        md.append("")

        md += ["### Interactions per primary", ""]
        inter = {a: [interactions(r["census"]) for r in runs] for a, runs in every.items()}
        res["interactions"] = {}
        for p, p_label in PROJECTILES:
            md += [f"**{p_label}**", "", "| Kind | " + " | ".join(ARM_LABEL[a] for a in every) + " |", "|---|" + "---|" * len(every)]
            for k, k_label in KINDS:
                cells = []
                for a in every:
                    m, se = mean_se(np.array([i[f"{p}_{k}"] for i in inter[a]]))
                    res["interactions"].setdefault(a, {})[f"{p}_{k}"] = [m, se]
                    cells.append(f"{m:.5f} ± {se:.5f}")
                md.append(f"| {k_label} | " + " | ".join(cells) + " |")
            md.append("")
        md += ["Primary proton, difference from the base (same seeds):", ""]
        for a, runs in arms.items():
            by_seed = {r["seed"]: interactions(r["census"]) for r in base}
            parts = []
            for k, k_label in KINDS[:3]:
                d, se = mean_se(np.array([interactions(r["census"])[f"PRIM_{k}"] - by_seed[r["seed"]][f"PRIM_{k}"] for r in runs]))
                res["interactions"][a][f"PRIM_{k}_minus_base"] = [d, se]
                parts.append(f"{k_label} {d:+.5f} ± {se:.5f}")
            md.append(f"- {ARM_LABEL[a]}: " + "; ".join(parts))
        md.append("")

    md += ["## Controls", ""]
    md.append("All passed." if not failures else "FAILED: " + "; ".join(failures))
    (here / "results.md").write_text("\n".join(md) + "\n")
    (here / "results.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    for message in failures:
        print("CONTROL FAILED:", message)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
