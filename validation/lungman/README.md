# Lungman planning scripts

Plans on the Lungman chest phantom, made through OpenTPS with the Portable MCsquare binary. They produce the
inputs and the beamlet-route reference plans used in the scaling and optimisation work. Nothing here runs in CI:
the phantom data and OpenTPS are not part of this repository.

| Script | What it does |
|---|---|
| `prepare.py OUT.npz` | Reads the Lungman CT and label volume, derives lungs and body, takes the largest `tumours_100HU` insert as the target, and writes CT and masks block-averaged by 2 (1.25 x 1.25 x 1.4 mm) in OpenTPS axes. |
| `lung_opt.py PREPARED.npz OUT_DIR BEAMLET_PRIMARIES_PER_SPOT FORWARD_PRIMARIES` | Three-beam IMPT (gantry 350, 320, 20), 48 Gy(RBE): beamlets, L-BFGS, forward recalculation, dose report in `result.json`. |
| `lung_arc2.py` (same arguments) | Arc: one beam every 2 degrees, two energy layers per beam, same objectives and report. |

## What they need

- **Phantom data** under `~/Downloads/lungman_data` (`CD1/DICOM/...` and `SEGMENTATION/`). `prepare.py` only.
- **`lungman_dicom`** (The_Kindled/lungman-dicom) and `scipy`. `prepare.py` only.
- **OpenTPS** with its MCsquare binary replaced by a Portable build. The beam model and CT calibration are
  whatever `DoseCalculationConfig()` points at; record the beam model file's sha256 with every result, because
  OpenTPS's `BDL_default_DN_RangeShifter.txt` (50 lines) and this repository's (49 lines) differ.

## Record with every result

The MCsquare-portable SHA the binary was built from, the OpenTPS commit, the beam model sha256, and the sha256
of the prepared `.npz`.

`lenovo_cb740674c38f_vs_studio.json` is the output of `../lungman_compare.py` for the forward-dose comparison.
