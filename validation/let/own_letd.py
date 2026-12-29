"""own_letd.py SEED N OUT.npz [C_TABLE [PSTAR_TABLE [ECUT_MEV]]]: dose-averaged LET of 150 MeV protons in water, nuclear off, from neither code's scorer.

The transport is ../reference.py's "full" mode (copied: MCsquare-portable's formulas, written out in numpy). What is new is the
tally. Unrestricted dose-averaged LET is the mean of the stopping power S, weighted by the energy lost. A proton that goes
from energy a to energy b loses a - b, and that energy carries the weight integral of S from b to a, whatever the step
length. With G(T) = integral of S from 0 to T, every loss adds G(a) - G(b) to the numerator and a - b to the denominator.
Below 2 MeV S is NIST PSTAR (pstar_water_g4.txt); above, the engine's own table.

Tallies against depth (1 mm bins), over the whole cross-section ("all") and in the four voxel columns at the axis ("axis"):
  e        energy lost
  a        G-difference of every loss, including the last one, which takes the proton to rest      -> a / e   is the true value
  bd, bn   energy and G-difference, leaving out the step in which a proton stops                    -> bn / bd
  cn       what LET_Scoring adds with StopPow: loss x mean of S at the two ends of the step (engine table), same omission -> cn / bd
  dn       what LET_Scoring adds with DepositedEnergy: loss squared / step length, same omission    -> dn / bd
All in MeV and MeV/cm; divide a LET by 10 for keV/um.
"""
import sys
from pathlib import Path

import numpy as np

ME, MP = 0.5109989, 938.272046
KION = 2 * np.pi * 2.8179403e-13**2 * ME * 3.34274e23
X0 = 36.082995
TMIN = 0.05
DMAX, EPS = 0.2, 0.25
VOXEL, NX, NY, NZ = 0.1, 400, 350, 400

seed, n, out = int(sys.argv[1]), int(float(sys.argv[2])), sys.argv[3]
ctable = sys.argv[4] if len(sys.argv) > 4 else "../engine/Materials/Water/G4_Stop_Pow.dat"
ptable = sys.argv[5] if len(sys.argv) > 5 else "pstar_water_g4.txt"
ECUT = float(sys.argv[6]) if len(sys.argv) > 6 else 0.5   # the engine's E_Cut_Pro

SP = np.array([ln.split()[:2] for ln in Path(ctable).read_text().splitlines() if ln.strip() and ln.split()[0][0].isdigit()], float)
assert SP.shape == (801, 2) and SP[2, 0] == 1.0
SP = SP[:, 1]
PS = np.loadtxt(ptable)
assert PS.shape == (60, 2) and PS[-1, 0] == 2.0


def stopping(T):                        # the engine's table, read as the engine reads it; MeV/cm
    x = np.clip(T, 0, None) / 0.5
    i = np.clip(x.astype(int), 0, 799)
    return SP[i] + (SP[i + 1] - SP[i]) * (x - i)


def s_fine(T):                          # PSTAR below 2 MeV (log-log interpolation), the engine's table above
    low = np.exp(np.interp(np.log(np.clip(T, 1e-3, 2.0)), np.log(PS[:, 0]), np.log(PS[:, 1])))
    return np.where(T <= 2.0, low, stopping(T))


TG = np.concatenate([np.geomspace(1e-3, 2.0, 2000), np.arange(2.002, 151.0, 0.002)])
SG = s_fine(TG)
GG = np.concatenate([[0.0], np.cumsum(0.5 * (SG[1:] + SG[:-1]) * np.diff(TG))]) + 2 / 3 * SG[0] * TG[0]  # S ~ sqrt(T) below 1 keV


def G(T):
    return np.where(T <= 0, 0.0, np.interp(T, TG, GG))


def kin(T):
    E = T + MP
    p2 = T * (T + 2 * MP)
    return E, E / MP, p2 / E**2, 2 * ME * p2 / (MP**2 + 2 * ME * E + ME**2)


def sigma_hard(T):
    E, _, b2, tm = kin(T)
    on = tm > TMIN
    m = np.where(on, tm, 1.0)
    return np.where(on, KION / b2 * ((1 / TMIN - 1 / m) - b2 / m * np.log(m / TMIN) + (m - TMIN) / (2 * E**2)), 0.0)


def soft_rate(T):
    E, _, b2, tm = kin(T)
    on = tm > TMIN
    m = np.where(on, tm, 1.0)
    hard = KION / b2 * (np.log(m / TMIN) - (m - TMIN) * b2 / m + (m**2 - TMIN**2) / (4 * E**2))
    return stopping(T) - np.where(on, hard, 0.0)


def soft_loss(T, step):
    L = soft_rate(T)
    d1, tau = L * step, T / MP
    e = d1 / T
    c1, T2 = L * kin(T)[2], 0.99 * T
    b = T * (soft_rate(T2) * kin(T2)[2] - c1) / (T2 - T) / c1
    a = (1 + tau) * (2 + tau)
    return d1 * (1 + e / a + e**2 * (2 + 2 * tau + tau**2) / a**2 - b * e * (0.5 + 2 * e / (3 * a) + (1 - b) * e / 6))


def straggle_sd(T, step):
    _, _, b2, tm = kin(T)
    return np.sqrt(KION * step * np.minimum(TMIN, tm) * (1 - b2 / 2) / b2)


def scatter_sd(T, step):
    _, g, b2, _ = kin(T)
    return 18.3 / (b2 * g * MP) * np.sqrt(step / X0)


rng = np.random.default_rng(seed)
pos = np.stack([20 + 0.3 * rng.standard_normal(n), np.full(n, NY * VOXEL - 1e-4), 20 + 0.3 * rng.standard_normal(n)], 1)
d = np.tile([0.0, -1.0, 0.0], (n, 1))
T = np.full(n, 150.0)
size = np.array([NX, NY, NZ]) * VOXEL
names = ("e", "a", "bd", "bn", "cn", "dn")
tal = {f"{k}_{r}": np.zeros(NY) for k in names for r in ("all", "axis")}


def add(key, p, v, mask):
    dep = np.clip(np.floor((NY * VOXEL - p[:, 1]) / VOXEL).astype(int), 0, NY - 1)
    ax = (np.abs(p[:, 0] - 20) < VOXEL) & (np.abs(p[:, 2] - 20) < VOXEL)
    tal[key + "_all"] += np.bincount(dep[mask], v[mask], NY)
    tal[key + "_axis"] += np.bincount(dep[mask & ax], v[mask & ax], NY)


while len(T):
    m = len(T)
    with np.errstate(divide="ignore", invalid="ignore"):
        f = np.abs(((np.floor(pos / VOXEL) + (d > 0)) * VOXEL - pos) / d)
    f = np.where(d == 0, 1e30, f).min(1)
    f += np.where(f < 1e-3, 2e-4, 5e-5)
    S = stopping(T)
    most = np.minimum(np.minimum(f, DMAX), EPS * T / S)
    low = np.where(T - most * S > 0, T - most * S, T)
    sig = (np.maximum(sigma_hard(T), sigma_hard(low)) + 1e-10) * 1.017
    s = -np.log(1 - rng.random(m)) / sig
    limited = s >= most
    step = np.where(limited, most, s)
    loss = soft_loss(T, step) + straggle_sd(T, step) * rng.standard_normal(m)
    ang = scatter_sd(T, step) * rng.standard_normal(m)
    az = 2 * np.pi * rng.random(m)
    new = pos + step[:, None] * d
    stop = T - loss <= ECUT
    loss = np.where(stop, T, loss)
    T1 = T - loss
    everyone = np.ones(m, bool)
    add("e", pos, loss, everyone)
    add("a", pos, G(T) - G(T1), everyone)
    go = ~stop & ((new >= 0) & (new < size)).all(1)
    Tsafe = np.where(go, T1, 1.0)
    Te = np.zeros(m)
    todo = np.nonzero(go & ~limited & (rng.random(m) <= sigma_hard(Tsafe) / sig))[0]
    while len(todo):
        E, _, b2, tm = kin(T1[todo])
        r = rng.random(len(todo))
        te = TMIN * tm / ((1 - r) * tm + r * TMIN)
        ok = rng.random(len(todo)) <= 1 - b2 * te / tm + te**2 / (2 * E**2)
        Te[todo[ok]] = te[ok]
        todo = todo[~ok]
    T2 = T1 - Te
    end = go & (T2 <= ECUT)
    hard = Te + np.where(end, T2, 0.0)
    g_hard = G(T1) - G(np.where(end, 0.0, T2))
    add("e", new, hard, go)
    add("a", new, g_hard, go)
    # the engine calls LET_Scoring once a step, for a proton still alive after the smooth loss, at a point inside the step
    w = loss + hard
    add("bd", pos, w, go)
    add("bn", pos, G(T) - G(T1) + g_hard, go)
    add("cn", pos, w * 0.5 * (S + stopping(T2)), go)
    add("dn", pos, w * w / step, go)
    keep = go & ~end
    pos, d, T, ang, az = new[keep], d[keep], T2[keep], ang[keep], az[keep]
    wv = np.where(np.abs(d[:, [2]]) < 0.9, [[0.0, 0.0, 1.0]], [[1.0, 0.0, 0.0]])
    u = np.cross(d, wv)
    u /= np.linalg.norm(u, axis=1)[:, None]
    v = np.cross(d, u)
    d = d * np.cos(ang)[:, None] + (u * np.cos(az)[:, None] + v * np.sin(az)[:, None]) * np.sin(ang)[:, None]
    d /= np.linalg.norm(d, axis=1)[:, None]

for k in tal:
    tal[k] /= n
np.savez(out, **tal)
e = tal["e_all"]
print(f"{n} protons: energy {e.sum():.4f} MeV each, peak at {int(e.argmax())}.5 mm; true LET at 20.5 mm {tal['a_all'][20] / e[20] / 10:.4f} keV/um, "
      f"StopPow replica {tal['cn_all'][20] / tal['bd_all'][20] / 10:.4f}, DepositedEnergy replica {tal['dn_all'][20] / tal['bd_all'][20] / 10:.4f}")
