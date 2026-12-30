"""analyse_gap.py [STUDY_DIR]: the tables of the nuclear-gap study, as markdown on stdout. See PLAN.md for what is measured.

Both codes are reduced to W: the energy protons lose while they have a given kinetic energy, by region, depth and energy
bin, for primary (P) and secondary (S) protons. From W, with ONE stopping power S(E) for both codes:
  true     sum W S / sum W                      the dose-averaged LET, whatever the step length
  lookup   what a scorer reads that gives each step the stopping power of its starting energy (TOPAS UsePreStepLookup)
Engine: W comes from the diagnostic build (let_gap_diag.h); "engine" is its own numerator / denominator.
TOPAS: W is rebuilt from track length binned by the energy at the start of the step (see topas_coefficients).
Entries are mean(standard error) over the seeds of an arm, in units of the last digit. LET in keV/um, energy in MeV per primary.
"""
import glob
import sys
from pathlib import Path

import numpy as np

D = sys.argv[1] if len(sys.argv) > 1 else "."
HERE = Path(__file__).resolve().parent
NE = 161
EDGE = 0.001 * 10 ** (np.arange(160) / 30)            # bin b (1..159) is EDGE[b-1] .. EDGE[b]; bin 0 is below 1 keV
C_PRIMARIES = {"off": 2e6, "all": 5e6, "prim": 5e6}   # batch_c_gap.sh
REGIONS = {"axis (4 columns)": 0, "ring 10-20 mm": 4, "ring 20-40 mm": 5, "whole cross-section": 6}
SLABS = {"20-30 mm": 2, "100-110 mm": 10, "140-150 mm": 14}

# ---- one stopping power for both codes: NIST PSTAR below 2 MeV, the engine's Geant4 table above (as ../own_letd.py) ----
def first(*paths):                                     # the tables sit in different places in the repository and on the Studio
    return next(HERE / p for p in paths if (HERE / p).exists())


SP = first("../../../Materials/Water/G4_Stop_Pow.dat", "../engine/Materials/Water/G4_Stop_Pow.dat").read_text().splitlines()
SP = np.array([ln.split()[:2] for ln in SP if ln.strip() and ln.split()[0][0].isdigit()], float)
assert SP.shape == (801, 2) and SP[2, 0] == 1.0
PS = np.loadtxt(first("../pstar_water_g4.txt", "../let/pstar_water_g4.txt"))
assert PS.shape == (60, 2) and PS[-1, 0] == 2.0


def stop(T):                                           # MeV cm2/g = MeV/cm in water; T in MeV
    T = np.asarray(T, float)
    low = np.exp(np.interp(np.log(np.clip(T, 1e-3, 2.0)), np.log(PS[:, 0]), np.log(PS[:, 1])))
    low = np.where(T < 1e-3, PS[0, 1] * np.sqrt(np.clip(T, 0, None) / 1e-3), low)   # proportional to velocity below 1 keV
    return np.where(T <= 2.0, low, np.interp(T, 0.5 * np.arange(801), SP[:, 1]))


TG = np.concatenate([np.geomspace(1e-3, 2.0, 4000), np.arange(2.001, 200.0, 0.001)])
SG = stop(TG)
GG = 2 / 3 * SG[0] * TG[0] + np.concatenate([[0.0], np.cumsum(0.5 * (SG[1:] + SG[:-1]) * np.diff(TG))])            # integral of S from 0
RG = 2 * TG[0] / SG[0] + np.concatenate([[0.0], np.cumsum(0.5 * (1 / SG[1:] + 1 / SG[:-1]) * np.diff(TG))])        # range, cm


def G(T):
    T = np.asarray(T, float)
    return np.where(T < TG[0], GG[0] * (np.clip(T, 0, None) / TG[0]) ** 1.5, np.interp(T, TG, GG))


def rng(T):
    T = np.asarray(T, float)
    return np.where(T < TG[0], RG[0] * np.sqrt(np.clip(T, 0, None) / TG[0]), np.interp(T, TG, RG))


def energy_at_range(r):
    r = np.asarray(r, float)
    return np.where(r < RG[0], TG[0] * (np.clip(r, 0, None) / RG[0]) ** 2, np.interp(r, RG, TG))


def overlap(lo, hi):
    """Length of the part of [lo, hi] in each of the 161 energy bins."""
    a = np.concatenate([[0.0], EDGE])
    b = np.concatenate([EDGE, [1e9]])
    return np.clip(np.minimum(b, hi) - np.maximum(a, lo), 0, None)


def topas_coefficients(step_cm):
    """Per cm of track length recorded in each starting-energy bin: energy lost, the true numerator, the lookup numerator,
    and where in energy that loss lies (matrix [starting bin, bin of the loss]).
    A step that starts at E runs min(step limit, range) and ends at the energy that range gives (continuous slowing down)."""
    den, true, look, spread = np.zeros(NE), np.zeros(NE), np.zeros(NE), np.zeros((NE, NE))
    for b in range(NE - 1):
        lo, hi = (3e-4, 1e-3) if b == 0 else (EDGE[b - 1], EDGE[b])
        for e in np.exp(np.linspace(np.log(lo), np.log(hi), 9)[1::2]):   # four energies in the bin
            lam = min(step_cm, float(rng(e)))
            post = float(energy_at_range(rng(e) - lam)) if rng(e) > step_cm else 0.0
            den[b] += 0.25 * (e - post) / lam
            true[b] += 0.25 * float(G(e) - G(post)) / lam
            look[b] += 0.25 * (e - post) * float(stop(e)) / lam
            spread[b] += 0.25 * overlap(post, e) / lam
    return den, true, look, spread


def c_coefficients(step_cm):
    """Per MeV of loss in each bin: the true numerator; what a lookup scorer with this step limit would read (the step
    that holds the loss started up to one step limit further back in range, anywhere in it with equal chance); and the
    numerator with the engine's own table (straight lines between rows 0.5 MeV apart) wherever the energy is above 0.5 MeV."""
    true, look, table = np.zeros(NE), np.zeros(NE), np.zeros(NE)
    u = (np.arange(16) + 0.5) / 16
    for b in range(NE - 1):
        lo, hi = (0.0, 1e-3) if b == 0 else (EDGE[b - 1], EDGE[b])
        true[b] = float(G(hi) - G(lo)) / (hi - lo)
        es = lo + (np.arange(8) + 0.5) / 8 * (hi - lo)
        look[b] = np.mean([stop(energy_at_range(rng(e) + u * step_cm)).mean() for e in es])
        table[b] = np.mean(np.where(es >= 0.5, np.interp(es, 0.5 * np.arange(801), SP[:, 1]), stop(es)))
    return true, look, table


def tally(w_p, w_s, coef_true, coef_look):
    """From W of primaries and secondaries [..., energy bin]: energies and numerators, summed over the energy bins."""
    t = {}
    for k, w in (("P", w_p), ("S", w_s)):
        t["e" + k], t["t" + k], t["l" + k], t["w" + k] = w.sum(-1), w @ coef_true, w @ coef_look, w
    return t


def c_seed(seed, step_cm=0.001, build=""):
    """Engine, one seed: W [region, 10 mm slab, bin] for primaries and secondaries, and the engine's own numerator and denominator.
    build: "" for the diagnostic build, or "_engine_whatif_area" for the "all" arm of the what-if build (primaries stay the diagnostic build's)."""
    def rd(arm):
        a = np.fromfile(f"{D}/c/{arm}_s{seed}{build if arm == 'all' else ''}.bin")
        assert a.size == 7 * 350 * (NE + 2), a.size
        a = a / C_PRIMARIES[arm]
        w = a[:7 * 350 * NE].reshape(7, 350, NE)
        num, den = a[7 * 350 * NE:].reshape(2, 7, 350)
        return w, num, den
    (wa, na, da), (wp, npr, dp) = rd("all"), rd("prim")
    slab = lambda x: x.reshape(7, 35, 10, *x.shape[2:]).sum(2)
    true, look, table = c_coefficients(step_cm)
    t = tally(slab(wp), slab(wa - wp), true, look)
    t["bP"], t["bS"] = t["wP"] @ table, t["wS"] @ table
    t.update(num=slab(na), den=slab(da), num1=na, den1=da, numP=slab(npr), denP=slab(dp))
    return t


def topas_seed(f, step_cm):
    """TOPAS, one run: the same, regions 0..5 from the column grid and region 6 from the whole-cross-section slab."""
    z = np.load(f)
    den, true, look, spread = topas_coefficients(step_cm)
    t = {}
    for k in "PS":
        reg = z[f"tl{k}_reg"] * 0.1                                             # cm per history
        allr = z[f"tl{k}_all"].reshape(35, 10, NE).sum(1)[None] * 0.1
        tl = np.concatenate([reg, allr])                                        # [7 regions, 35 slabs, bin]
        assert tl[..., NE - 1].sum() == 0, "track length above the top energy bin"
        t["e" + k], t["t" + k], t["l" + k], t["w" + k] = tl @ den, tl @ true, tl @ look, tl @ spread
    # 1 mm depth bins over the whole cross-section, primaries and secondaries together: to compare with TOPAS's own scorer
    tl1 = (z["tlP_all"] + z["tlS_all"]) * 0.1
    t.update(e1=tl1 @ den, t1=tl1 @ true, l1=tl1 @ look, letL=z["letL_all"], idd=z["e_all"], oc=z["oc_all"], w1=tl1.sum(0) @ spread)
    return t


def cell(vals):
    v = np.array(vals, float)
    m, s = v.mean(), (v.std(ddof=1) / np.sqrt(v.size) if v.size > 1 else np.nan)
    if not np.isfinite(s) or s <= 0:
        return f"{m:.3f}(?)" if not np.isfinite(s) else f"{m:.3f}(0)"
    digits = 3 if s < 0.095 else 2 if s < 0.95 else 1
    return f"{m:.{digits}f}({s * 10**digits:.0f})"


def let(t, kind, r, s, which="PS"):
    num = sum(t[kind + k][r, s] for k in which)
    den = sum(t["e" + k][r, s] for k in which)
    return num / den / 10


def r80(idd):
    top = idd.argmax()
    i = top + np.nonzero(idd[top:] < 0.8 * idd[top])[0][0]
    return (i - 1) + (idd[i - 1] - 0.8 * idd[top]) / (idd[i - 1] - idd[i]) + 0.5


def at(y, depth):                                    # value at a depth in mm, linear between 1 mm bin centres
    return np.interp(depth, np.arange(y.size) + 0.5, y)


if __name__ == "__main__":
    np.seterr(divide="ignore", invalid="ignore")   # depths beyond the range hold no protons: 0 / 0 there is expected
    arms = {}
    # name, files, step limit in cm, seeds. "bic 0.01" is the main TOPAS arm: seeds 1-4 of 40000 histories and 5-9 of 100000,
    # each seed counted once (the plain mean of seeds of unequal size is unbiased, and its standard error is still s / sqrt(n)).
    for name, pat, step, seeds in (("bic 0.01", "bic_step0.01", 0.001, (1, 2, 3, 4, 5, 6, 7, 8, 9)),
                                   ("bic 0.1", "bic_step0.1", 0.01, (1, 2, 3, 4)), ("bert 0.1", "bert_step0.1", 0.01, (1, 2, 3, 4)),
                                   ("noel 0.1", "noel_step0.1", 0.01, (1, 2, 3, 4)), ("off 0.1", "off_step0.1", 0.01, (1, 2)), ("off 0.01", "off_step0.01", 0.001, (1, 2))):
        files = [f for f in (f"{D}/topas/{pat}_s{k}.npz" for k in seeds) if Path(f).exists()]
        if files:
            arms[name] = [topas_seed(f, step) for f in files]
    seeds = [s for s in (1, 2, 3, 4) if Path(f"{D}/c/all_s{s}.bin").exists() and Path(f"{D}/c/prim_s{s}.bin").exists()]
    C = [c_seed(s) for s in seeds]
    C01 = [c_seed(s, 0.01) for s in seeds]
    WI = [c_seed(s, build="_engine_whatif_area") for s in seeds if Path(f"{D}/c/all_s{s}_engine_whatif_area.bin").exists()]
    print(f"Seeds: engine {len(C)}; TOPAS " + ", ".join(f"{n}: {len(r)}" for n, r in arms.items()) + "\n")

    print("## Checks of the instrument\n")
    print("Engine, tally's own numerator / denominator at single 1 mm depths, to set beside `../REPORT.md` (0.801(6), 2.191(5), 3.110(5), whole cross-section 0.910(1) and 1.179(0)):")
    for lab, r, d in (("axis, 20.5 mm", 0, 20), ("ring 10-20 mm, 100.5 mm", 4, 100), ("ring 20-40 mm, 140.5 mm", 5, 140), ("whole cross-section, 20.5 mm", 6, 20), ("whole cross-section, 100.5 mm", 6, 100)):
        print(f"- {lab}: {cell([t['num1'][r, d] / t['den1'][r, d] / 10 for t in C])}")
    off = [np.fromfile(f) / C_PRIMARIES["off"] for f in sorted(glob.glob(f"{D}/c/off_s*.bin"))]
    c_true = c_coefficients(0.001)[0]
    print("\nEngine, nuclear off, whole cross-section, own numerator / denominator and \"true\" from W (`../REPORT.md`: 0.573, 0.821, 1.599):")
    for d in (20, 100, 145):
        own = [a[7 * 350 * NE:].reshape(2, 7, 350)[0, 6, d] / a[7 * 350 * NE:].reshape(2, 7, 350)[1, 6, d] / 10 for a in off]
        tru = [(w := a[:7 * 350 * NE].reshape(7, 350, NE)[6, d]) @ c_true / w.sum() / 10 for a in off]
        print(f"- {d}.5 mm: own {cell(own)}, true {cell(tru)}")
    print("\nTOPAS's own lookup scorer against the lookup rebuilt from track length, whole cross-section, primaries and secondaries:\n")
    print("| arm | depth | TOPAS ProtonLET lookup | rebuilt lookup | rebuilt true |\n|---|---|---|---|---|")
    for name, runs in arms.items():
        for lab, rel in (("20.5 mm", None), ("100.5 mm", None), ("145.5 mm", None), ("R80 - 3", -3), ("R80", 0)):
            dep = [float(lab.split()[0]) if rel is None else r80(t["idd"]) + rel for t in runs]
            print(f"| {name} | {lab} | {cell([at(t['letL'], x) for t, x in zip(runs, dep)])} | {cell([at(t['l1'] / t['e1'] / 10, x) for t, x in zip(runs, dep)])} |"
                  f" {cell([at(t['t1'] / t['e1'] / 10, x) for t, x in zip(runs, dep)])} |")
    print("\nEnergy lost by protons per primary, whole phantom: " + "; ".join(f"{n} {cell([(t['eP'][6] + t['eS'][6]).sum() for t in runs])}" for n, runs in arms.items())
          + f"; engine {cell([(t['eP'][6] + t['eS'][6]).sum() for t in C])}")

    print("\nTOPAS, nuclear off: energy the rebuilt W holds below E*, divided by E*. Every primary loses exactly E* there, so this must be 1.\n"
          "It is above 1 where a last step was cut in two by a scoring boundary: the tally then counts part of a track end twice.\n")
    print("| arm | E* 0.5 MeV | 2 MeV | 10 MeV | 93 MeV |\n|---|---|---|---|---|")
    for name, runs in arms.items():
        if name.startswith("off"):
            print(f"| {name} | " + " | ".join(cell([t["w1"][:k].sum() / EDGE[k - 1] for t in runs]) for k in (82, 100, 121, 150)) + " |")

    print("\n## The gap, measured again: all protons\n")
    cols = ["engine (own numerator)", "engine true", "engine with its table above 0.5 MeV", "engine read by a 0.01 mm lookup", "engine read by a 0.1 mm lookup"]
    tcols = [(n, k) for n in arms if not n.startswith("off") for k in ("true", "lookup") if k == "true" or n.startswith("bic")]
    print("| region | depth | " + " | ".join(cols + [f"TOPAS {n} {k}" for n, k in tcols]) + " |\n|" + "---|" * (2 + len(cols) + len(tcols)))
    for rl, r in REGIONS.items():
        for sl, s in SLABS.items():
            row = [cell([t["num"][r, s] / t["den"][r, s] / 10 for t in C]), cell([let(t, "t", r, s) for t in C]), cell([let(t, "b", r, s) for t in C]), cell([let(t, "l", r, s) for t in C]), cell([let(t, "l", r, s) for t in C01])]
            row += [cell([let(t, k[0], r, s) for t in arms[n]]) for n, k in tcols]
            print(f"| {rl} | {sl} | " + " | ".join(row) + " |")

    if "bic 0.01" in arms and "bic 0.1" in arms:
        print("\n## The gap in parts\n")
        print("common-scale gap = engine rebuilt from W with its own table - TOPAS lookup rebuilt from W at 0.01 mm: both codes on the same energy bins.\n"
              "It is the sum of three parts: table = engine with its table - engine true (an upper bound: the engine's last\n"
              "step already uses PSTAR); model = engine true - TOPAS true; scorer = TOPAS true - TOPAS lookup; TOPAS from the main 0.01 mm arm.\n"
              "recorded gap = the engine's own numerator / denominator - the same TOPAS lookup; recorded - rebuilt = engine, own numerator / denominator\n"
              "- engine rebuilt with its table (paired seeds): what the rebuilding costs, in none of the three parts.\n"
              "like for like = engine read by a 0.01 mm lookup (its W through the same rule) - TOPAS lookup at 0.01 mm: a second route to the model part.\n"
              "The last two columns are from the 0.1 mm arms: what the tally's double counting of track ends adds there, and the nuclear-model yardstick.\n")
        print("| region | depth | recorded gap | recorded - rebuilt | common-scale gap | table | model | scorer | scorer / common-scale gap | scorer / recorded gap |"
              " like for like | TOPAS true, 0.1 mm - 0.01 mm | Bertini true - Binary true |\n|" + "---|" * 13)
        mean = lambda v: float(np.mean(v))
        for rl, r in REGIONS.items():
            for sl, s in SLABS.items():
                fine, coarse = arms["bic 0.01"], arms["bic 0.1"]
                c_tab, c_true, c_look = [let(t, "b", r, s) for t in C], [let(t, "t", r, s) for t in C], [let(t, "l", r, s) for t in C]
                look = [let(t, "l", r, s) for t in fine]
                scorer = [let(t, "t", r, s) - let(t, "l", r, s) for t in fine]
                t_true = [let(t, "t", r, s) for t in fine]
                c_true01 = [let(t, "t", r, s) for t in coarse]
                sem = lambda v: float(np.std(v, ddof=1) / np.sqrt(len(v))) if len(v) > 1 else float("nan")
                pm = lambda m, e: f"{m:+.3f}({e * 1000:.0f})"
                gap = mean(c_tab) - mean(look)
                c_own = [t["num"][r, s] / t["den"][r, s] / 10 for t in C]
                own_gap = mean(c_own) - mean(look)
                bert = pm(mean([let(t, "t", r, s) for t in arms["bert 0.1"]]) - mean(c_true01), np.hypot(sem([let(t, "t", r, s) for t in arms["bert 0.1"]]), sem(c_true01))) if "bert 0.1" in arms else ""
                print(f"| {rl} | {sl} | {pm(own_gap, np.hypot(sem(c_own), sem(look)))} | {pm(own_gap - gap, sem([a - b for a, b in zip(c_own, c_tab)]))} | {pm(gap, np.hypot(sem(c_tab), sem(look)))} | {pm(mean(c_tab) - mean(c_true), sem([a - b for a, b in zip(c_tab, c_true)]))} |"
                      f" {pm(mean(c_true) - mean(t_true), np.hypot(sem(c_true), sem(t_true)))} | {pm(mean(scorer), sem(scorer))} | {mean(scorer) / gap:.2f} | {mean(scorer) / own_gap:.2f} | {pm(mean(c_look) - mean(look), np.hypot(sem(c_look), sem(look)))} | {pm(mean(c_true01) - mean(t_true), np.hypot(sem(c_true01), sem(t_true)))} | {bert} |")

    eng = [("engine", C)] + ([("engine, what-if", WI)] if WI else [])
    if WI:
        print("\n## What-if: the engine with the secondary proton's energy drawn by the area under the listed spectrum (true LET)\n")
        print("| region | depth | engine | engine, what-if | what-if - engine | TOPAS bic 0.01 | TOPAS bic 0.1 | TOPAS bert 0.1 |\n|---|---|---|---|---|---|---|---|")
        for rl, r in REGIONS.items():
            for sl, s in SLABS.items():
                a, b = [let(t, "t", r, s) for t in C], [let(t, "t", r, s) for t in WI]
                d = [y - x for x, y in zip(a, b)]
                print(f"| {rl} | {sl} | {cell(a)} | {cell(b)} | {np.mean(d):+.3f}({np.std(d, ddof=1) / np.sqrt(len(d)) * 1000:.0f}) | "
                      + " | ".join(cell([let(t, "t", r, s) for t in arms[n]]) if n in arms else "" for n in ("bic 0.01", "bic 0.1", "bert 0.1")) + " |")

    print("\n## Primary and secondary protons apart (true LET; energy lost per primary in the region, MeV)\n")
    names = [n for n in arms if not n.startswith("off")]
    print("| region | depth | quantity | " + " | ".join(n for n, _ in eng) + " | " + " | ".join(f"TOPAS {n}" for n in names) + " |\n|" + "---|" * (3 + len(eng) + len(names)))
    for rl, r in REGIONS.items():
        for sl, s in SLABS.items():
            for q, f in (("primary: energy", lambda t, r=r, s=s: t["eP"][r, s]), ("primary: LET", lambda t, r=r, s=s: let(t, "t", r, s, "P")),
                         ("secondary: energy", lambda t, r=r, s=s: t["eS"][r, s]), ("secondary: LET", lambda t, r=r, s=s: let(t, "t", r, s, "S")),
                         ("secondary share of energy", lambda t, r=r, s=s: t["eS"][r, s] / (t["eP"][r, s] + t["eS"][r, s])), ("all: LET", lambda t, r=r, s=s: let(t, "t", r, s))):
                print(f"| {rl} | {sl} | {q} | " + " | ".join(cell([f(t) for t in c]) for _, c in eng) + " | " + " | ".join(cell([f(t) for t in arms[n]]) for n in names) + " |")

    print("\n## Secondary protons: where in energy they lose their energy (MeV per primary x 1000, in the region)\n")
    bands = [(0, 0.5), (0.5, 2), (2, 10), (10, 50), (50, 200)]
    centre = np.concatenate([[5e-4], np.sqrt(EDGE[:-1] * EDGE[1:]), [300.0]])
    print("| region | depth | proton energy, MeV | " + " | ".join(n for n, _ in eng) + " | " + " | ".join(f"TOPAS {n}" for n in names) + " |\n|" + "---|" * (3 + len(eng) + len(names)))
    for rl, r in REGIONS.items():
        for sl, s in SLABS.items():
            for a, b in bands:
                m = (centre >= a) & (centre < b)
                print(f"| {rl} | {sl} | {a}-{b} | " + " | ".join(cell([1000 * t['wS'][r, s, m].sum() for t in c]) for _, c in eng) + " | " + " | ".join(cell([1000 * t['wS'][r, s, m].sum() for t in arms[n]]) for n in names) + " |")

    print("\n## Secondary protons TOPAS makes below the engine's E_Cut_Pro (0.5 MeV), whole cross-section\n")
    print("Their number and energy per primary in a 10 mm slab, and the true LET of all protons in the slab with and without them\n(without: their energy and its numerator, energy x mean stopping power to rest, taken out).\n")
    print("| arm | depth | made below 0.5 MeV | their energy, MeV x 1000 | all secondaries made | true LET | true LET without them |\n|---|---|---|---|---|---|---|")
    low = np.concatenate([[True], EDGE[1:] <= 0.5, [False]])                    # bins wholly below 0.5 MeV
    for n in names:
        for sl, s in SLABS.items():
            def parts(t, s=s):
                oc = t["oc"].reshape(35, 10, NE).sum(1)[s]
                e = (oc * centre)[low].sum()
                g = (oc * G(centre))[low].sum()
                num, den = t["tP"][6, s] + t["tS"][6, s], t["eP"][6, s] + t["eS"][6, s]
                return oc[low].sum(), 1000 * e, oc.sum(), num / den / 10, (num - g) / (den - e) / 10
            p = [parts(t) for t in arms[n]]
            print(f"| {n} | {sl} | " + " | ".join(cell([x[i] for x in p]) for i in range(5)) + " |")
