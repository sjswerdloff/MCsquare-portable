"""analyse_slow_ions.py SLOW_DIR OWN_DIR: tables for REPORT.md section 8 (issue #147), as markdown on stdout.

SLOW_DIR holds c/CASE_nucN_sSEED_VARIANT[TAG].npz written by run_slow_ions.sh; OWN_DIR holds own_s[1-4].npz (own_letd.py).
Variants: A before; B ordinary slow steps from the integral, alphas still charge 2; C the alpha's last step from ASTAR only;
D the change as committed. The variants of a seed share nearly all their histories (7 threads are not bit-reproducible: the
depth-dose differs by 5e-5 between variants, 1e-3 between seeds), so a difference between two variants is taken seed by seed
(paired) and its standard error is that of the 4 differences. Brackets: standard error of the mean, in units of
the last digit. LET in keV/um. "R80 + x": x mm beyond the depth where the depth-dose falls to 80% of its peak.
"""
import glob
import sys

import numpy as np

SLOW, OWN = sys.argv[1:3]
RINGS = ["0-2", "2-5", "5-10", "10-20", "20-40"]


def ratio(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(b > 0, a / b, np.nan)


def c_run(f):
    z = np.load(f)
    p = {"idd": z["e_all"], "all": ratio(z["le_all"], z["e_all"]), "axis": ratio(z["le_axis"], z["e_axis"])}
    for i, r in enumerate(RINGS):
        p["ring " + r] = ratio(z["le_ring"][:, i], z["e_ring"][:, i])
    return p


def own_run(f):
    z = np.load(f)
    return {"idd": z["e_all"], "all": ratio(z["a_all"], z["e_all"]) / 10}


def arm(case, nuc, variant, tag=""):
    files = [f"{SLOW}/c/{case}_nuc{nuc}_s{s}_{variant}{tag}.npz" for s in (1, 2, 3, 4)]
    return [c_run(f) for f in files]


def r80(idd):
    top = idd.max()
    k = max(i for i in range(len(idd) - 1) if idd[i] >= 0.8 * top)
    return k + 0.5 + (idd[k] - 0.8 * top) / (idd[k] - idd[k + 1])


def at(p, region, depth):
    x = depth - 0.5
    i = int(np.floor(x))
    return p[region][i] + (p[region][i + 1] - p[region][i]) * (x - i)


def cell(v, dec=3):
    v = np.array(v, float)
    return f"{v.mean():.{dec}f}({v.std(ddof=1) / np.sqrt(len(v)) * 10**dec:.0f})"


def pct(new, old):
    return cell([100 * (n / o - 1) for n, o in zip(new, old)], 2)


def places(runs, fixed, rel):
    """[(label, depth for each run)]: fixed bin centres, and depths relative to each run's own R80."""
    out = [(f"{d + 0.5:.1f} mm", [d + 0.5] * len(runs)) for d in fixed]
    return out + [(f"R80 {x:+g}", [r80(p["idd"]) + x for p in runs]) for x in rel]


def values(runs, region, depths):
    return [at(p, region, d) for p, d in zip(runs, depths)]


FIXED, REL = (20, 60, 100, 130, 145), (-10, -5, -3, -1, 0, 1, 3)

# 1. Water, nuclear on, every particle: the two errors apart and together.
v = {k: arm("water", 1, k) for k in "ABCD"}
print("R80, mm: " + ", ".join(f"{k} {cell([r80(p['idd']) for p in v[k]])}" for k in "ABCD"))
for region in ("all", "axis", "ring 10-20", "ring 20-40"):
    print(f"\n**Water, nuclear on, every particle scored, region: {region}**\n")
    print("| depth | A before | D after | fix 1 alone, % | fix 2 alone, % | 1 with ASTAR also above 0.5 MeV/u (D against C), % | both (D against A), % |")
    print("|---|---|---|---|---|---|---|")
    for label, d in places(v["A"], FIXED, REL if region in ("all", "axis") else ()):
        x = {k: values(v[k], region, d) for k in "ABCD"}
        print(f"| {label} | {cell(x['A'])} | {cell(x['D'])} | {pct(x['B'], x['A'])} | {pct(x['C'], x['A'])} | {pct(x['D'], x['C'])} | {pct(x['D'], x['A'])} |")

# 2. Protons: LET_Protons_Only with nuclear on, and nuclear off against the independent tally.
pa, pd = arm("water", 1, "A", "_ponly"), arm("water", 1, "D", "_ponly")
print("\n**Water, nuclear on, LET_Protons_Only, whole cross-section**\n")
print("| depth | A before | D after | change, % |\n|---|---|---|---|")
for label, d in places(pa, FIXED, REL):
    a, b = values(pa, "all", d), values(pd, "all", d)
    print(f"| {label} | {cell(a)} | {cell(b)} | {pct(b, a)} |")

na, nd = arm("water", 0, "A"), arm("water", 0, "D")
own = [own_run(f) for f in sorted(glob.glob(f"{OWN}/own_s[1-4].npz"))]
assert len(own) == 4, "own tally: 4 seeds expected"
print("\n**Water, nuclear off, whole cross-section, against the independent tally (own: true)**\n")
print("| depth | A before | D after | own: true | A / own - 1, % | D / own - 1, % |\n|---|---|---|---|---|---|")
for (label, d), (_, d_own) in zip(places(na, FIXED, REL), places(own, FIXED, REL)):
    a, b, o = values(na, "all", d), values(nd, "all", d), values(own, "all", d_own)
    om = np.mean(o)
    so = np.std(o, ddof=1) / 2 / om * 100                      # the own tally's standard error, % (4 seeds)
    print(f"| {label} | {cell(a)} | {cell(b)} | {cell(o)} | {100 * (np.mean(a) / om - 1):.2f}({so * 100:.0f}) | {100 * (np.mean(b) / om - 1):.2f}({so * 100:.0f}) |")

# 3. Layered, nuclear on, every particle: other media and LET_In_Water.
la, ld = arm("layered", 1, "A"), arm("layered", 1, "D")
lwa, lwd = arm("layered", 1, "A", "_inwater"), arm("layered", 1, "D", "_inwater")
print("\nLayered R80, mm: " + cell([r80(p["idd"]) for p in ld]))
print("\n**Layered (bone 40-50, lung 60-120, air 140-150 mm), nuclear on, every particle scored, whole cross-section**\n")
print("| depth | A before | D after | change, % | A, LET_In_Water | D, LET_In_Water | change, % |\n|---|---|---|---|---|---|---|")
for label, d in places(la, (20, 45, 55, 90, 130, 145, 180), (-10, -3, -1, 0, 3)):
    a, b, c, e = (values(r, "all", d) for r in (la, ld, lwa, lwd))
    print(f"| {label} | {cell(a)} | {cell(b)} | {pct(b, a)} | {cell(c)} | {cell(e)} | {pct(e, c)} |")
