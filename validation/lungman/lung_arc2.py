"""Proton arc optimisation on the Lungman phantom through OpenTPS with the Portable MCsquare binary (macOS arm64).

One beam every 2 degrees; a beam whose entry surface is cut off by the CT field of view is left out. Each kept
beam gets two energy layers, at 1/3 and 2/3 of the water-equivalent chord through the target, found from a
1 mm layer plan that is then discarded. Target, regions, objectives and the report are those of lung_opt.py:
beamlets -> L-BFGS -> MUs scaled so the predicted target D95 equals the prescription -> forward recalculation.
Usage: lung_arc2.py PREPARED.npz OUT_DIR BEAMLET_PRIMARIES_PER_SPOT FORWARD_PRIMARIES
BEAMLET_PRIMARIES_PER_SPOT <= 0 builds the plan, prints its geometry and stops.
"""

import json
import sys
import time
from pathlib import Path

import numpy as np
from opentps.core.data import Patient
from opentps.core.data.images import CTImage, ROIMask
from opentps.core.data.plan import ProtonPlanDesign
from opentps.core.io import mcsquareIO
from opentps.core.io.scannerReader import readScanner
from opentps.core.processing.doseCalculation.doseCalculationConfig import DoseCalculationConfig
from opentps.core.processing.doseCalculation.protons.mcsquareDoseCalculator import MCsquareDoseCalculator
from opentps.core.processing.planOptimization.objectives.dosimetricObjectives import DMax, DMin
from opentps.core.processing.planOptimization.planOptimization import IntensityModulationOptimizer
from scipy import ndimage

data = np.load(sys.argv[1])
out = Path(sys.argv[2]).resolve()
out.mkdir(parents=True, exist_ok=True)
n_beamlet, n_forward = float(sys.argv[3]), float(sys.argv[4])
PRESCRIPTION = 48.0  # Gy(RBE) total, 4 fractions
GANTRY = [float(g) for g in range(0, 360, 2)]

spacing, origin = data["spacing"], data["origin"]
voxel_cc = float(np.prod(spacing)) / 1000.0
calibration = readScanner(DoseCalculationConfig().scannerFolder)
bdl = mcsquareIO.readBDL(DoseCalculationConfig().bdlFile)

patient = Patient()
patient.name = "Lungman"
ct = CTImage(imageArray=data["hu"].astype(np.float32), origin=origin, spacing=spacing)
ct.name = "CT"
ct.patient = patient


def roi(name, array):
    r = ROIMask(imageArray=array.astype(bool), origin=origin, spacing=spacing)
    r.name = name
    r.patient = patient
    return r


names = ["target", "body", "lungs", "heart", "trachea", "bronchus", "spine_and_ribs"]
mask = {n: data[n].astype(bool) for n in names}
# helper regions for the optimiser only: normal tissue away from the target
near = ndimage.binary_dilation(mask["target"], iterations=8)  # 8 voxels: 10 mm in-plane, 11 mm in z
mask["body_beyond_10mm"] = mask["body"] & ~near
mask["lungs_beyond_10mm"] = mask["lungs"] & ~near
rois = {n: roi(n, m) for n, m in mask.items()}
print(f"target voxels on the dose grid: {int(mask['target'].sum())} ({mask['target'].sum() * voxel_cc:.2f} cc)", flush=True)

# Beams whose entry surface is cut off by the CT field of view are left out: walk from the target centre towards
# the source (IEC gantry angle, head-first supine: x = sin g, y = -cos g) and see whether the ray is still inside
# the body when it leaves the image.
centre_idx = np.argwhere(mask["target"]).mean(axis=0)
kept_angles, cut_angles = [], []
for g in GANTRY:
    d = np.array([np.sin(np.radians(g)), -np.cos(np.radians(g)), 0.0]) / spacing
    d /= np.abs(d).max()
    p, last_body = centre_idx.copy(), False
    while all(0 <= p[i] < mask["body"].shape[i] for i in range(3)):
        last_body = bool(mask["body"][tuple(p.astype(int))])
        p += d
    (cut_angles if last_body else kept_angles).append(g)
print(f"beams with a truncated entry surface, left out: {len(cut_angles)} ({cut_angles})", flush=True)
GANTRY = kept_angles

design = ProtonPlanDesign()
design.ct = ct
design.targetMask = rois["target"]
design.gantryAngles = GANTRY
design.beamNames = [f"G{int(g)}" for g in GANTRY]
design.couchAngles = [0.0] * len(GANTRY)
design.rangeShifters = [bdl.rangeShifters[0]] * len(GANTRY)
design.calibration = calibration
design.spotSpacing = 5.0
design.layerSpacing = 1.0   # fine layers, used only to find the water-equivalent chord through the target
design.targetMargin = 2.0
design.proximalLayers = 0
design.distalLayers = 0
t0 = time.time()
plan = design.buildPlan()
plan.PlanName = "lungman_arc"
print(f"plan builder: {time.time() - t0:.1f} s for {len(plan.beams)} beams", flush=True)

from opentps.core.data.plan import PlanProtonLayer
from opentps.core.processing.rangeEnergy import energyToRange, rangeToEnergy

chords, lows, highs, dropped = [], [], [], []
for beam in list(plan.beams):
    central = [(layer.nominalEnergy, layer.rangeShifterSettings) for layer in beam.layers
               if any(abs(x) < 0.5 and abs(y) < 0.5 for x, y in np.asarray(layer.spotXY).reshape(-1, 2))]
    if len(central) < 2:
        dropped.append(beam.gantryAngle)
        plan.removeBeam(beam)
        continue
    ranges = [energyToRange(e) * 10 for e, _ in central]  # mm of water, range shifter included
    r_min, r_max = min(ranges), max(ranges)
    settings = central[0][1]
    positions = sorted({(round(float(x), 3), round(float(y), 3)) for layer in beam.layers for x, y in np.asarray(layer.spotXY).reshape(-1, 2)})
    for layer in list(beam.layers):
        beam.removeLayer(layer)
    for fraction in (1 / 3, 2 / 3):
        layer = PlanProtonLayer(rangeToEnergy((r_min + fraction * (r_max - r_min)) / 10))
        for x, y in positions:
            layer.appendSpot(x, y, 1.0)
        layer.rangeShifterSettings = settings.copy() if hasattr(settings, "copy") else settings
        beam.appendLayer(layer)
    chords.append(r_max - r_min); lows.append(r_min); highs.append(r_max)
print(f"beams kept {len(plan.beams)}, dropped (no central spot through the target) {dropped}", flush=True)
print(f"water-equivalent chord through the target, mm: min {min(chords):.1f} median {np.median(chords):.1f} max {max(chords):.1f}", flush=True)
print(f"range to the target's proximal edge incl. range shifter, mm: min {min(lows):.1f} max {max(lows):.1f}", flush=True)
energies = sorted(round(layer.nominalEnergy, 2) for b in plan.beams for layer in b.layers)
spots_per_beam = [sum(len(layer.spotMUs) for layer in b.layers) for b in plan.beams]
n_spots = len(plan.spotMUs)
print(f"spots per beam: min {min(spots_per_beam)} median {int(np.median(spots_per_beam))} max {max(spots_per_beam)}", flush=True)
print(f"spots={n_spots} beams={len(plan.beams)} energies MeV {energies[0]}..{energies[-1]}; BDL range {min(bdl.nominalEnergy)}..{max(bdl.nominalEnergy)}", flush=True)
GANTRY = [float(b.gantryAngle) for b in plan.beams]

if n_beamlet <= 0:
    sys.exit(0)
mc2 = MCsquareDoseCalculator()
mc2.beamModel = bdl
mc2.ctCalibration = calibration
(out / "sim").mkdir(exist_ok=True)
mc2.simulationDirectory = str(out / "sim")
mc2._doseFilePath = str(Path(mc2._workDir) / "Dose.mhd")

mc2.nbPrimaries = n_beamlet
t0 = time.time()
beamlets = mc2.computeBeamlets(ct, plan, roi=[rois["body"]])
t_beamlets = time.time() - t0
matrix = beamlets.toSparseMatrix()
print(f"beamlets: shape={matrix.shape} nnz={matrix.nnz} time_s={t_beamlets:.1f}", flush=True)

plan.spotMUs = np.ones(n_spots)
plan.planDesign.beamlets = beamlets
obj = plan.planDesign.objectives
obj.setTarget("target", rois["target"], PRESCRIPTION)
obj.addObjective(DMin(rois["target"], PRESCRIPTION * 1.05, 100.0))
obj.addObjective(DMax(rois["target"], PRESCRIPTION * 1.25, 20.0))
obj.addObjective(DMax(rois["body_beyond_10mm"], PRESCRIPTION * 0.5, 5.0))
obj.addObjective(DMax(rois["lungs_beyond_10mm"], 20.0, 2.0))
obj.addObjective(DMax(rois["heart"], 28.0, 10.0))
# OpenTPS crops the beamlets to the union of the objective regions; this keeps every body voxel in the prediction.
obj.addObjective(DMax(rois["body"], PRESCRIPTION * 1.25, 0.01))
obj.addObjective(DMax(rois["spine_and_ribs"], 32.0, 10.0))
solver = IntensityModulationOptimizer(method="Scipy_L-BFGS-B", plan=plan, maxiter=200)
t0 = time.time()
opt_out = solver.optimize()
t_opt = time.time() - t0
from_optimiser = np.asarray(opt_out[0].imageArray if hasattr(opt_out[0], "imageArray") else opt_out[1].imageArray, dtype=np.float64)
# The optimiser's dose image is filled only inside the objective regions. Take the prediction from the whole beamlet matrix.
beamlets._weights = np.asarray(plan.spotMUs, dtype=np.float32)
predicted = np.asarray(beamlets.toDoseImage().imageArray, dtype=np.float64)
print(f"beamlet-sum over optimiser image, target mean: {predicted[mask['target']].mean() / from_optimiser[mask['target']].mean():.5f}", flush=True)
d95_pred = float(np.percentile(predicted[mask["target"]], 5))
scale = PRESCRIPTION / d95_pred
plan.spotMUs = np.asarray(plan.spotMUs, dtype=np.float64) * scale
predicted *= scale
mus = np.asarray(plan.spotMUs, dtype=np.float64)
np.save(out / "spot_mus.npy", mus)
print(f"optimised: time_s={t_opt:.1f} predicted D95 before scaling {d95_pred:.2f} Gy, scale {scale:.4f}; spots with MU>0: {int((mus > 0).sum())}/{len(mus)}", flush=True)

mc2.nbPrimaries = n_forward
t0 = time.time()
forward = np.asarray(mc2.computeDose(ct, plan).imageArray, dtype=np.float64)
t_forward = time.time() - t0
np.savez_compressed(out / "doses.npz", predicted=predicted.astype(np.float32), forward=forward.astype(np.float32))


def hottest(d, cc):
    """Minimum dose to the hottest `cc` of the region."""
    k = max(1, int(round(cc / voxel_cc)))
    return float(np.sort(d)[-k]) if d.size >= k else float("nan")


def report(d):
    t = d[mask["target"]]
    r = {
        "target": {
            "D95": float(np.percentile(t, 5)), "D99": float(np.percentile(t, 1)), "mean": float(t.mean()),
            "min": float(t.min()), "max": float(t.max()), "pct_at_or_above_prescription": float((t >= PRESCRIPTION).mean() * 100),
        }
    }
    lung = d[mask["lungs"]]
    r["lungs"] = {
        "volume_cc": float(lung.size * voxel_cc), "V20_pct": float((lung >= 20).mean() * 100), "mean": float(lung.mean()),
        "cc_below_12.8Gy": float((lung < 12.8).sum() * voxel_cc),
    }
    h = d[mask["heart"]]
    r["heart"] = {"max": float(h.max()), "cc_above_28Gy": float((h > 28).sum() * voxel_cc)}
    b = d[mask["spine_and_ribs"]]
    r["spine_and_ribs"] = {"max": float(b.max()), "D0.035cc": hottest(b, 0.035), "cc_above_32Gy": float((b > 32).sum() * voxel_cc)}
    for n in ("bronchus", "trachea"):
        v = d[mask[n]]
        r[n] = {"max": float(v.max()), "D0.035cc": hottest(v, 0.035), "cc_above_18Gy": float((v > 18).sum() * voxel_cc)}
    body = d[mask["body"]]
    r["body"] = {"max": float(body.max()), "cc_at_or_above_prescription": float((body >= PRESCRIPTION).sum() * voxel_cc),
                 "cc_at_or_above_half_prescription": float((body >= PRESCRIPTION / 2).sum() * voxel_cc)}
    return r


inside = mask["target"]
result = {
    "grid_spacing_mm": spacing.tolist(), "target_voxels": int(inside.sum()), "gantry": [GANTRY[0], GANTRY[-1], len(GANTRY)], "spots": int(n_spots),
     "energies_MeV": [energies[0], energies[-1], len(set(energies))],
    "prescription_Gy": PRESCRIPTION, "beamlet_primaries_per_spot": n_beamlet, "forward_primaries": n_forward,
    "time_beamlets_s": round(t_beamlets, 1), "time_optimise_s": round(t_opt, 1), "time_forward_s": round(t_forward, 1),
    "predicted_from_beamlets": report(predicted), "forward_recalculation": report(forward),
    "target_mean_ratio_forward_over_predicted": float(forward[inside].mean() / predicted[inside].mean()),
}
(out / "result.json").write_text(json.dumps(result, indent=2) + "\n")
print(json.dumps(result, indent=2))
