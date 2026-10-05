"""Lungman CT + label masks + derived lungs/body -> a coarser grid in OpenTPS axes (x, y, z ascending).

CT is block-averaged by 2 in each axis (0.625 x 0.625 x 0.7 mm -> 1.25 x 1.25 x 1.4 mm). A mask voxel on the
coarse grid is set when at least half of its 8 fine voxels are set. Volumes are reported on both grids.
Usage: prepare.py OUT.npz
"""

import sys
from pathlib import Path

import numpy as np
from scipy import ndimage

from lungman_dicom import convert as cv
from lungman_dicom.derived import derive_regions

LUNGMAN = Path.home() / "Downloads" / "lungman_data"
ct_ds = cv.read_ct_series(LUNGMAN / "CD1" / "DICOM" / "ST000000" / "SE000000")
infos = cv.read_labels(LUNGMAN / "SEGMENTATION" / "labels.dat")
labels = cv.read_label_volume(LUNGMAN / "SEGMENTATION", ct_ds)
hu = cv.hu_volume(ct_ds)
cv.check_alignment(hu, labels, infos)
regions = derive_regions(labels, infos)
value = {i.name: i.value for i in infos}
print("labels:", sorted(value), flush=True)

z = np.array([float(d.ImagePositionPatient[2]) for d in ct_ds])
order = np.argsort(z)
dz = np.diff(z[order])
assert np.allclose(dz, dz[0], atol=1e-3), (dz.min(), dz.max())
x0, y0 = (float(v) for v in ct_ds[0].ImagePositionPatient[:2])
row_mm, col_mm = (float(v) for v in ct_ds[0].PixelSpacing)
spacing = np.array([col_mm, row_mm, float(dz[0])])
origin = np.array([x0, y0, float(z[order][0])])
print("fine grid:", hu.shape, "spacing", spacing, "origin", origin, flush=True)


def xyz(a):
    return np.transpose(a[order], (2, 1, 0))


tumour_all = labels == value["tumours_100HU"]
comps, n = ndimage.label(tumour_all, structure=np.ones((3, 3, 3)))
sizes = np.bincount(comps.ravel())[1:]
target = comps == (int(np.argmax(sizes)) + 1)
voxel_mm3 = float(np.prod(spacing))
print(f"tumours_100HU components={n}; largest {sizes.max()} voxels = {sizes.max() * voxel_mm3:.1f} mm3", flush=True)

spine = np.isin(labels, [value["spine-hard-650"], value["spine-soft-650"]])
masks = {
    "target": target,
    "body": regions.body,
    "lungs": regions.lungs,
    "lung_right": regions.lung_right,
    "lung_left": regions.lung_left,
    "heart": labels == value["heart"],
    "trachea": labels == value["trachea"],
    "bronchus": labels == value["bronchus"],
    "spine_and_ribs": spine,
}

# distance from the target to the airways, on the fine grid, in mm
sampling = (abs(float(dz[0])), row_mm, col_mm)  # (slice, row, col)
for name in ("bronchus", "trachea", "heart", "spine_and_ribs"):
    dist = ndimage.distance_transform_edt(~masks[name], sampling=sampling)
    print(f"target to {name}: nearest {dist[target].min():.1f} mm", flush=True)
idx = np.argwhere(xyz(target))
centre_mm = origin + idx.mean(axis=0) * spacing
extent_mm = (idx.max(axis=0) - idx.min(axis=0) + 1) * spacing
print("target centre (mm)", centre_mm.round(1), "extent (mm)", extent_mm.round(1), flush=True)


def coarsen(a, mean):
    a = xyz(a)
    nx, ny, nz = (s - s % 2 for s in a.shape)
    b = a[:nx, :ny, :nz].astype(np.float32).reshape(nx // 2, 2, ny // 2, 2, nz // 2, 2).mean(axis=(1, 3, 5))
    return b if mean else b >= 0.5


out = {"hu": coarsen(hu, True), "spacing": spacing * 2, "origin": origin + spacing / 2}
for name, m in masks.items():
    c = coarsen(m, False)
    out[name] = c
    print(f"{name}: fine {m.sum() * voxel_mm3 / 1000:.2f} cm3, coarse {c.sum() * voxel_mm3 * 8 / 1000:.2f} cm3 ({int(c.sum())} voxels)", flush=True)
np.savez_compressed(sys.argv[1], **out)
print("coarse grid:", out["hu"].shape, "spacing", out["spacing"], "origin", out["origin"])
