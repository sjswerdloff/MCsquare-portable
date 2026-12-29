"""analyse.py [LET_DIR]: tables of dose-averaged LET (keV/um) from the reduced runs, as markdown on stdout.

Every entry is the mean over the seeds of an arm, with the standard error of that mean (sample sd / sqrt(seeds)) in brackets,
in units of the last digit shown. An arm with fewer than 4 seeds is refused. Depths are bin centres. "R80 + x" is the depth x mm
beyond the point where the arm's own depth-dose falls to 80% of its peak, read by linear interpolation between bin centres.
"""
import glob
import sys
from itertools import pairwise

import numpy as np

D = sys.argv[1] if len(sys.argv) > 1 else "."
RINGS = [0, 2, 5, 10, 20, 40]
REG = ["all", "axis"] + [f"ring{a}-{b}" for a, b in pairwise(RINGS)]


def ratio(a, b):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(b > 0, a / b, np.nan)


def c_run(f):
    z = np.load(f)
    p = {"idd": z["e_all"], "all": ratio(z["le_all"], z["e_all"]), "axis": ratio(z["le_axis"], z["e_axis"])}
    for i, r in enumerate(REG[2:]):
        p[r] = ratio(z["le_ring"][:, i], z["e_ring"][:, i])
    return p


def topas_run(f, k):
    z = np.load(f)
    p = {"idd": z["e_slab"], "all": z[k + "_slab"], "axis": ratio(z[k + "_le_axis"], z["e_axis"])}
    for i, r in enumerate(REG[2:]):
        p[r] = ratio(z[k + "_le_ring"][:, i], z["e_ring"][:, i])
    return p


def own_run(f, num, den):
    z = np.load(f)
    return {"idd": z["e_all"], "all": ratio(z[num + "_all"], z[den + "_all"]) / 10, "axis": ratio(z[num + "_axis"], z[den + "_axis"]) / 10}


def r80(idd):
    top = idd.max()
    k = max(i for i in range(len(idd) - 1) if idd[i] >= 0.8 * top)
    return k + 0.5 + (idd[k] - 0.8 * top) / (idd[k] - idd[k + 1])


def arm(pattern, reader, *a):
    files = sorted(glob.glob(f"{D}/{pattern}"))
    assert len(files) >= 4, f"{pattern}: {len(files)} seeds"
    return [reader(f, *a) for f in files]


def cell(vals):
    v = np.array(vals, float)
    if not np.isfinite(v).all():
        return "-"
    m, s = v.mean(), v.std(ddof=1) / np.sqrt(len(v))
    dec = 3 if s < 0.02 else 2 if s < 0.2 else 1
    return f"{m:.{dec}f}({s * 10**dec:.0f})"


def at(p, region, depth):                 # depth in mm, may be fractional: linear interpolation between bin centres
    x = depth - 0.5
    i = int(np.floor(x))
    return p[region][i] + (p[region][i + 1] - p[region][i]) * (x - i)


def table(title, arms, region, depths=(), rel=()):
    print(f"\n**{title}**\n")
    print("| depth, mm | " + " | ".join(arms) + " |")
    print("|---|" + "---|" * len(arms))
    for dp in depths:
        print(f"| {dp + 0.5:.1f} | " + " | ".join(cell([p[region][dp] for p in runs]) for runs in arms.values()) + " |")
    for x in rel:
        print(f"| R80 {x:+g} | " + " | ".join(cell([at(p, region, r80(p['idd']) + x) for p in runs]) for runs in arms.values()) + " |")


def rings_table(title, arms, depths):
    print(f"\n**{title}**\n")
    print("| depth, mm | ring, mm | " + " | ".join(arms) + " |")
    print("|---|---|" + "---|" * len(arms))
    for dp in depths:
        for r in REG[2:]:
            print(f"| {dp + 0.5:.1f} | {r[4:]} | " + " | ".join(cell([p[r][dp] for p in runs]) for runs in arms.values()) + " |")


C = lambda case, nuc, m: arm(f"c/{case}_nuc{nuc}_{m}_s[1-4].npz", c_run)
T = lambda case, nuc, k: arm(f"topas/{case}_nuc{nuc}_s[1-4].npz", topas_run, k)
O = lambda num, den: arm("own/own_s[1-4].npz", own_run, num, den)
PLATEAU, REL = (20, 60, 100, 130, 145), (-10, -5, -3, -2, -1, 0, 1, 2, 3, 4)

w0 = {"C StopPow": C("water", 0, "StopPow"), "C DepositedEnergy": C("water", 0, "DepositedEnergy"), "TOPAS lookup": T("water", 0, "letL"),
      "TOPAS step": T("water", 0, "letS"), "TOPAS step, no cap": T("water", 0, "letN"), "own: true": O("a", "e"),
      "own: as C StopPow": O("cn", "bd"), "own: as C DepositedEnergy": O("dn", "bd"), "own: exact, C's omission": O("bn", "bd")}
print("R80, mm: " + "; ".join(f"{k} {cell([r80(p['idd']) for p in v])}" for k, v in w0.items() if k in ("C StopPow", "TOPAS lookup", "own: true")))
table("Water, nuclear off, whole cross-section", w0, "all", PLATEAU, REL)
table("Water, nuclear off, axis (four 1 mm columns)", w0, "axis", PLATEAU, REL)

w1 = {"C StopPow (p, d, alpha)": C("water", 1, "StopPow"), "C StopPow, protons only": C("water", "p", "StopPow"),
      "C DepositedEnergy": C("water", 1, "DepositedEnergy"), "TOPAS lookup": T("water", 1, "letL"), "TOPAS step": T("water", 1, "letS"),
      "TOPAS step, no cap": T("water", 1, "letN")}
print("\nR80, mm: " + "; ".join(f"{k} {cell([r80(p['idd']) for p in v])}" for k, v in w1.items() if k in ("C StopPow (p, d, alpha)", "TOPAS lookup")))
table("Water, nuclear on, whole cross-section", w1, "all", PLATEAU, REL)
table("Water, nuclear on, axis", w1, "axis", PLATEAU, REL)
rings_table("Water, nuclear on, rings around the axis", w1, (20, 100, 140, 155))

ly = {"C StopPow": C("layered", 0, "StopPow"), "C DepositedEnergy": C("layered", 0, "DepositedEnergy"), "TOPAS lookup": T("layered", 0, "letL"),
      "TOPAS step": T("layered", 0, "letS")}
rho = np.load(min(glob.glob(f"{D}/c/layered_nuc0_StopPow_s[1-4].npz")))["rho"]
ly["C StopPow / density"] = [{**p, "all": p["all"] / rho, "axis": p["axis"] / rho} for p in ly["C StopPow"]]
print("\nR80, mm: " + "; ".join(f"{k} {cell([r80(p['idd']) for p in v])}" for k, v in ly.items() if k in ("C StopPow", "TOPAS lookup")))
LAYERS = (20, 45, 55, 90, 130, 145, 180)
table("Layered (bone 40-50, lung 60-120, air 140-150 mm), nuclear off, whole cross-section", ly, "all", LAYERS, REL)
table("Layered, nuclear off, axis", ly, "axis", LAYERS, REL)

if len(glob.glob(f"{D}/topas/water_nuc0_s[1-4]_step0.01.npz")) >= 4:   # the follow-up runs of batch_more.sh
    fu = {"C StopPow, cut 0.5 MeV": w0["C StopPow"], "C StopPow, cut 0.1 MeV": arm("c/water_nuc0_StopPow_s[1-4]_cut0.1.npz", c_run),
          "own: as C StopPow, cut 0.1 MeV": arm("own/owncut0.1_s[1-4].npz", own_run, "cn", "bd"),
          "own: true, cut 0.1 MeV": arm("own/owncut0.1_s[1-4].npz", own_run, "a", "e"), "own: true": w0["own: true"],
          "TOPAS lookup, 0.1 mm": w0["TOPAS lookup"], "TOPAS lookup, 0.01 mm": arm("topas/water_nuc0_s[1-4]_step0.01.npz", topas_run, "letL"),
          "TOPAS step, 0.1 mm": w0["TOPAS step"], "TOPAS step, 0.01 mm": arm("topas/water_nuc0_s[1-4]_step0.01.npz", topas_run, "letS"),
          "TOPAS step, no cap, 0.01 mm": arm("topas/water_nuc0_s[1-4]_step0.01.npz", topas_run, "letN")}
    print("\nR80, mm: " + "; ".join(f"{k} {cell([r80(p['idd']) for p in v])}" for k, v in fu.items() if "own: as" not in k and "step" not in k))
    table("Follow-up. Water, nuclear off, whole cross-section: the C's cut-off energy and TOPAS's step limit", fu, "all", PLATEAU, REL)

if len(glob.glob(f"{D}/c/layered_nuc0_StopPow_s[1-4]_fix_inwater.npz")) >= 4:   # the fixed engine, batch_fix.sh
    F = lambda case, nuc, tag: arm(f"c/{case}_nuc{nuc}_StopPow_s[1-4]_{tag}.npz", c_run)
    REL2 = (-10, -5, -3, -1, 0, 3)
    a0 = {"C before": w0["C StopPow"], "C after": F("water", 0, "fix"), "own: true": w0["own: true"], "TOPAS lookup, 0.1 mm": w0["TOPAS lookup"],
          "TOPAS step, 0.1 mm": w0["TOPAS step"]}
    if "fu" in dir():
        a0 |= {"TOPAS lookup, 0.01 mm": fu["TOPAS lookup, 0.01 mm"], "TOPAS step, 0.01 mm": fu["TOPAS step, 0.01 mm"]}
    table("After the fix. Water, nuclear off, whole cross-section", a0, "all", PLATEAU, REL2)
    table("After the fix. Water, nuclear off, axis", a0, "axis", PLATEAU, REL2)
    a1 = {"C before (p, d, alpha)": w1["C StopPow (p, d, alpha)"], "C after (p, d, alpha)": F("water", 1, "fix"),
          "C after, without the nuclear-step scoring": F("water", 1, "fixno4"), "C after, LET_Protons_Only": F("water", 1, "fix_ponly"),
          "TOPAS lookup, 0.1 mm": w1["TOPAS lookup"], "TOPAS step, 0.1 mm": w1["TOPAS step"]}
    if len(glob.glob(f"{D}/topas/water_nuc1_s[1-4]_step0.01.npz")) >= 4:   # batch_nuc_fine.sh
        a1 |= {"TOPAS lookup, 0.01 mm": arm("topas/water_nuc1_s[1-4]_step0.01.npz", topas_run, "letL"),
               "TOPAS step, 0.01 mm": arm("topas/water_nuc1_s[1-4]_step0.01.npz", topas_run, "letS")}
    table("After the fix. Water, nuclear on, whole cross-section", a1, "all", PLATEAU, REL2)
    table("After the fix. Water, nuclear on, axis", a1, "axis", PLATEAU, REL2)
    rings_table("After the fix. Water, nuclear on, rings around the axis", a1, (20, 100, 140))
    al = {"C before": ly["C StopPow"], "C after": F("layered", 0, "fix"), "C after, LET_In_Water": F("layered", 0, "fix_inwater"),
          "TOPAS lookup, 0.1 mm": ly["TOPAS lookup"]}
    table("After the fix. Layered, nuclear off, whole cross-section", al, "all", LAYERS, REL2)
