"""Dose effect of the copper elastic fix against main (validation/copper_elastic/PLAN.md).

Reads the reduced runs that campaign.sh leaves in RESULTS_DIR (<arm>_<case>_s<seed>.npz from reduce.py) and writes
results.md and results.json next to this file. Arms: main; fix (copper's elastic cross section above 150 MeV on the
straight line through its last two points, not below zero: what the branch ships); hold (the 150 MeV value held).
Cases: slab (20 mm of brass, water behind) and edge (brass thicker than the range on one side of the axis).

A difference is the mean over seeds of (one arm minus another) for the same seed; its standard error is the standard
deviation of those differences over the root of their number. Exits non-zero if runs are missing.

Usage:
    python analyse.py RESULTS_DIR
"""

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from idd_r80 import r80  # the repository's R80 rule

SEEDS = tuple(range(201, 211))
ARMS = ("main", "fix", "hold")
PAIRS = (("fix", "main", "Fix minus main"), ("hold", "main", "Held value minus main"), ("hold", "fix", "Held value minus fix"))
SLAB_MM, BLOCK_MM = 20, 60  # depth of brass in the two cases
# Sizes fixed in PLAN.md for "the choice of cross section matters": percent, or mm for R80.
MATTERS = {"depth": 0.5, "wide": 2.0, "r80": 0.05}
QUANTITIES = {
    "slab": (
        ("total", "Dose in the water behind the brass", "depth"),
        ("first10", "First 10 mm of water", "depth"),
        ("peak", "Peak height", "depth"),
        ("ring", "Ring 20 to 50 mm, back of the brass to R80", "wide"),
        ("r80", "R80", "r80"),
    ),
    "edge": (
        ("total", "Dose on the open side", "depth"),
        ("peak", "Peak height, open side", "depth"),
        ("ring", "Open side 20 to 50 mm from the axis, entry to R80", "wide"),
        ("behind", "Dose in the water behind the brass", "wide"),
        ("r80", "R80, open side", "r80"),
    ),
}


def run_r80(profile: np.ndarray) -> float:
    """R80 in mm from the entry face; depth bin k is centred on k + 0.5 mm."""
    value, multiple = r80(np.arange(profile.size) + 0.5, profile)
    if value is None or multiple:
        raise SystemExit("R80 not found, or found more than once")
    return value


def water_profile(case: str, run: dict) -> np.ndarray:
    """The depth dose the range is read from: behind the slab (zero in the brass), or the open side of the edge."""
    if case == "slab":
        profile = run["all"].copy()
        profile[:SLAB_MM] = 0.0
        return profile
    return run["open"]


def quantities(case: str, run: dict, ref_r80: float) -> dict[str, float]:
    """The planned quantities of one run; ref_r80 (main's mean R80) fixes where the ring ends."""
    end = int(np.floor(ref_r80))
    profile = water_profile(case, run)
    if case == "slab":
        return {"total": float(profile.sum()), "first10": float(run["all"][SLAB_MM : SLAB_MM + 10].sum()), "peak": float(profile.max()),
                "ring": float(run["ring"][SLAB_MM:end].sum()), "r80": run_r80(profile)}
    return {"total": float(profile.sum()), "peak": float(profile.max()), "ring": float(run["ring_open"][:end].sum()),
            "behind": float(run["blocked"][BLOCK_MM:].sum()), "r80": run_r80(profile)}


def mean_se(values: np.ndarray) -> tuple[float, float]:
    """Mean and its standard error."""
    values = np.asarray(values, dtype=float)
    return float(values.mean()), float(values.std(ddof=1) / np.sqrt(values.size))


def reading(diff: float, se: float, unit: str) -> str:
    """Seen (beyond 2 standard errors), marginal (2 to 3), or not seen with its bound."""
    ratio = abs(diff) / se if se > 0 else np.inf
    if ratio > 3:
        return "seen"
    if ratio > 2:
        return "seen, marginal (2 to 3 standard errors)"
    return f"not seen, smaller than {abs(diff) + 2 * se:.2g}{unit}"


def main() -> int:
    """Write results.md and results.json; return 1 if a run is missing."""
    results = Path(sys.argv[1])
    here = Path(__file__).resolve().parent
    md = ["# Results: elastic scattering on copper above 150 MeV", "",
          f"Written by `analyse.py`. 200 MeV, {len(SEEDS)} seeds ({SEEDS[0]} to {SEEDS[-1]}) of 1e6 primaries; ± is a standard error.", ""]
    out: dict = {}
    missing = 0
    for case, rows in QUANTITIES.items():
        runs: dict[str, dict[int, dict]] = {}
        for arm in ARMS:
            runs[arm] = {}
            for seed in SEEDS:
                path = results / f"{arm}_{case}_s{seed}.npz"
                if not path.exists():
                    missing += 1
                    continue
                runs[arm][seed] = dict(np.load(path))
        if missing:
            continue
        ref_r80 = float(np.mean([run_r80(water_profile(case, r)) for r in runs["main"].values()]))
        q = {arm: {seed: quantities(case, r, ref_r80) for seed, r in runs[arm].items()} for arm in ARMS}
        out[case] = {"main_r80_mm": ref_r80}
        md += [f"## {case.capitalize()}", "", f"Main R80 {ref_r80:.3f} mm from the entry face.", "",
               "Every percentage is of MAIN's value, whichever two engines are compared (R80 in mm).", "",
               "| Quantity | " + " | ".join(label for _, _, label in PAIRS) + " | Does the choice of cross section matter? |", "|---|---|---|---|---|"]
        for key, label, kind in rows:
            base = float(np.mean([v[key] for v in q["main"].values()]))
            scale, unit = (1.0, " mm") if key == "r80" else (100.0 / base, "%")
            cells = []
            for a, b, pair_label in PAIRS:
                d, se = mean_se(np.array([q[a][s][key] - q[b][s][key] for s in SEEDS]))
                d, se = d * scale, se * scale
                cells.append(f"{d:+.3f} ± {se:.3f}{unit} ({reading(d, se, unit)})")
                out[case].setdefault(key, {})[pair_label] = {"difference": d, "standard_error": se, "unit": unit.strip()}
                if a == "hold" and b == "fix":
                    limit = MATTERS[kind]
                    verdict = "yes" if abs(d) - 2 * se > limit else "no" if abs(d) + 2 * se < limit else "cannot say"
                    cells.append(f"{verdict} (limit {limit}{unit})")
            md.append(f"| {label} | " + " | ".join(cells) + " |")
        md.append("")
        # Descriptive: the depth dose in the water, 10 mm bands, fix minus main and hold minus fix.
        profile = {arm: {s: water_profile(case, r) for s, r in runs[arm].items()} for arm in ARMS}
        start = SLAB_MM if case == "slab" else 0
        md += ["Depth dose in the water in 10 mm bands (descriptive), percent of main's dose in the band:", "",
               "| Depth, mm | Fix minus main | Held value minus fix |", "|---|---|---|"]
        for lo in range(start, int(np.ceil(ref_r80)), 10):
            ref = float(np.mean([profile["main"][s][lo : lo + 10].sum() for s in SEEDS]))
            cells = []
            for a, b in (("fix", "main"), ("hold", "fix")):
                d, se = mean_se(np.array([profile[a][s][lo : lo + 10].sum() - profile[b][s][lo : lo + 10].sum() for s in SEEDS]))
                cells.append(f"{100 * d / ref:+.2f} ± {100 * se / ref:.2f}")
            md.append(f"| {lo}-{lo + 10} | " + " | ".join(cells) + " |")
        md.append("")
    if missing:
        print(f"{missing} runs missing in {results}")
        return 1
    (here / "results.md").write_text("\n".join(md).rstrip("\n") + "\n")
    (here / "results.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
