"""Prints the tables of README.md from the CSV files beside this script.

    uv run --no-project --with numpy python summarise.py [FIT]        FIT is profile (default) or 2.5
"""

import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
DEPTHS = {"water": (0.5, 1.1, 1.9, 3.1, 5.1, 10.1, 20.1), "rs": (0.1, 1.1, 3.1, 5.1, 10.1), "ti": (1.9, 3.1, 3.5, 4.1, 5.1, 10.1)}


def read(name: str, fit: str | None = None) -> list[dict]:
    """Rows of one CSV, of one fit if given."""
    path = os.path.join(HERE, name)
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return [r for r in csv.DictReader(f) if fit is None or r["fit"] == fit]


def pct(a: str, b: str) -> str:
    """a against b in percent; empty if b is missing."""
    return f"{100 * (float(a) / float(b) - 1):+.1f}%" if b else ""


def peak(rows: list[dict]) -> dict:
    """The row of the depth voxel with the most energy."""
    return max(rows, key=lambda r: float(r["depth_energy_rel"]))


def widths(fit: str) -> None:
    """Water, range shifter and titanium at the default step limit."""
    for group in ("water", "rs", "ti"):
        rows = read(f"widths_{group}.csv", fit)
        reference = "moliere_mm"
        print(f"\n### {group} (fit {fit}; reference {reference})\n")
        print("| MeV | Depth cm | As is mm | Trial mm | Trial / as is | As is / ref | Trial / ref | Formula / ref | dM / ref | Constant MeV |\n|---|---|---|---|---|---|---|---|---|---|")
        for energy in ("100", "150", "200"):
            part = [r for r in rows if r["energy_MeV"] == energy]
            if not part:
                continue
            top = peak(part)
            for r in part:
                z = float(r["depth_cm"])
                if z in DEPTHS[group] and z < float(top["depth_cm"]) or r is top:
                    mark = " (peak)" if r is top else ""
                    print(
                        f"| {energy} | {z}{mark} | {float(r['asis_mm']):.4g} | {float(r['trial_mm']):.4g} | "
                        f"{float(r['trial_over_asis_percent']):+.2f} ± {float(r['err_percent']):.2f}% | {pct(r['asis_mm'], r[reference])} | "
                        f"{pct(r['trial_mm'], r[reference])} | {pct(r['formula_mm'], r[reference])} | {pct(r['dM_mm'], r[reference])} | "
                        f"{18.3 * float(r[reference]) / float(r['formula_mm']):.1f} |"
                    )


def steps(fit: str) -> None:
    """Step limit 0.2 cm against 0.05 cm at 150 MeV."""
    fine = read("widths_steps.csv", fit)
    print(f"\n### steps, 150 MeV (fit {fit}): width at 0.05 cm over width at 0.2 cm, and each against the formula\n")
    print("| Setup | Depth cm | As is: change | Trial: change | As is 0.2 / formula | As is 0.05 / formula | Trial 0.2 / formula | Trial 0.05 / formula |\n|---|---|---|---|---|---|---|---|")
    for group in ("water", "rs", "ti"):
        coarse = {r["voxel"]: r for r in read(f"widths_{group}.csv", fit) if r["energy_MeV"] == "150"}
        part = [r for r in fine if r["setup"] == group]
        if not part:
            continue
        top = peak(part)
        for r in part:
            z = float(r["depth_cm"])
            if z in DEPTHS[group] and z < float(top["depth_cm"]) or r is top:
                c = coarse[r["voxel"]]
                print(
                    f"| {group} | {z}{' (peak)' if r is top else ''} | {pct(r['asis_mm'], c['asis_mm'])} | {pct(r['trial_mm'], c['trial_mm'])} | "
                    f"{pct(c['asis_mm'], c['formula_mm'])} | {pct(r['asis_mm'], r['formula_mm'])} | {pct(c['trial_mm'], c['formula_mm'])} | {pct(r['trial_mm'], r['formula_mm'])} |"
                )


def nuclear(fit: str) -> None:
    """Nuclear interactions off, 150 MeV water."""
    off = read("widths_nuclear.csv", fit)
    on = {r["voxel"]: r for r in read("widths_water.csv", fit) if r["energy_MeV"] == "150"}
    if not off:
        return
    print(f"\n### nuclear interactions off, water 150 MeV (fit {fit})\n")
    print("| Depth cm | As is: on / off | Trial: on / off | Trial off / formula | Trial / as is, off |\n|---|---|---|---|---|")
    top = peak(off)
    for r in off:
        z = float(r["depth_cm"])
        if z in DEPTHS["water"] and z < float(top["depth_cm"]) or r is top:
            o = on[r["voxel"]]
            print(
                f"| {z}{' (peak)' if r is top else ''} | {pct(o['asis_mm'], r['asis_mm'])} | {pct(o['trial_mm'], r['trial_mm'])} | "
                f"{pct(r['trial_mm'], r['formula_mm'])} | {float(r['trial_over_asis_percent']):+.2f} ± {float(r['err_percent']):.2f}% |"
            )


def field() -> None:
    """The 5 x 5 cm field."""
    rows = read("field.csv")
    if not rows:
        return
    print("\n### field 5 x 5 cm, 150 MeV\n")
    print("| Setup | Quantity | Depth cm | As is | Trial | Trial / as is |\n|---|---|---|---|---|---|")
    for setup in ("water", "rs", "ti"):
        part = [r for r in rows if r["setup"] == setup]
        for quantity in ("penumbra_direct_mm", "penumbra_fit_mm"):
            for r in [r for r in part if r["quantity"] == quantity]:
                print(f"| {setup} | {quantity} | {r['depth_cm']} | {r['asis']} ± {r['asis_err']} | {r['trial']} ± {r['trial_err']} | {float(r['trial_over_asis_percent']):+.2f} ± {float(r['err_percent']):.2f}% |")
        axis = [r for r in part if r["quantity"] == "axis_energy_rel_to_peak"]
        worst = max(axis, key=lambda r: abs(float(r["trial_over_asis_percent"])))
        top = max(axis, key=lambda r: float(r["asis"]))
        mean = sum(float(r["trial_over_asis_percent"]) for r in axis) / len(axis)
        typical = sum(float(r["err_percent"]) for r in axis) / len(axis)
        over = sum(abs(float(r["trial_over_asis_percent"])) > 2 * float(r["err_percent"]) for r in axis)
        print(
            f"| {setup} | central axis | {len(axis)} voxels | mean difference {mean:+.3f}%, typical error {typical:.3f}% | "
            f"largest {float(worst['trial_over_asis_percent']):+.2f} ± {float(worst['err_percent']):.2f}% at {worst['depth_cm']} cm; {over} beyond 2 errors | "
            f"at the peak ({top['depth_cm']} cm) {float(top['trial_over_asis_percent']):+.2f} ± {float(top['err_percent']):.2f}% |"
        )


if __name__ == "__main__":
    chosen = sys.argv[1] if len(sys.argv) > 1 else "profile"
    widths(chosen)
    if "widths" not in sys.argv:
        steps(chosen)
        nuclear(chosen)
        field()
