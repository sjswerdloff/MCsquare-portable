"""Regression test for issue #148 through the whole engine: the LET accumulated over 4D phases is dose-averaged.

    test_let_phases.py run BINARY [PRIMARIES]    the test: makes the case in a temporary folder, runs the engine twice,
                                                 checks; once with zero deformation fields and once with phase 2
                                                 displaced by 2.5 voxels. Run it from the repository root. Exit 0: pass.
    test_let_phases.py make DIR REPO PRIMARIES SEED [SHIFT]   only writes the inputs and the two configs into DIR
    test_let_phases.py check DIR [SHIFT]                      only compares the two runs found in DIR

Standard library only.

Two phases on one grid, 24 x 100 x 24 voxels of 2 mm. Phase 1 is water. Phase 2 is water with 20 mm of bone at
10-30 mm depth, so its Bragg peak is about 14 mm shallower. Behind phase 2's peak a voxel gets its dose almost only
from phase 1, where the LET is low; phase 2 gives it very little dose at a high LET.

- config_separate.txt: 4D without accumulation. Writes Dose, Energy and LET of each phase (out_separate/*_Phase1, _Phase2).
- config_accumulated.txt: 4D with accumulation, twice the primaries. The engine halves them, and seeds each phase by its
  call number, so with 1 thread each phase is transported exactly as in the separate run.

The right answer for a voxel is sum(D_p * LET_p) / sum(D_p) over the phases, with D_p the dose of the phase there.
In the slab the voxel is bone in one phase and water in the other, so there dose and energy give different weights
(by up to 10% in the LET): the case also tells energy per mass from energy.

SHIFT (in voxels, 0 or 2.5): the field that takes phase 2 to the reference phase is a uniform displacement along one
axis. A reference voxel then lies half way between two voxels of phase 2, and the right answer interpolates D and
D x LET between those two before dividing. Interpolating the LET map itself gives another number.
Run the engine with DIR as the working directory: it reads ./4DCT and ./Fields.
"""

import array
import os
import subprocess
import sys
import tempfile

NX, NY, NZ, MM = 24, 100, 24, 2.0
WATER_HU, BONE_HU = 0.0, 1500.0
BONE_FROM, BONE_TO = 5, 15  # depth in voxels: 10 to 30 mm


def write_mhd(path: str, values: array.array, channels: int = 1) -> None:
    """Writes a float32 MHD image (header and raw file)."""
    raw = os.path.basename(path)[:-4] + ".raw"
    with open(path[:-4] + ".raw", "wb") as f:
        values.tofile(f)
    with open(path, "w") as f:
        f.write(f"ObjectType = Image\nNDims = 3\nDimSize = {NX} {NY} {NZ}\nElementSpacing = {MM} {MM} {MM}\n")
        f.write("Offset = 0 0 0\nElementType = MET_FLOAT\nElementByteOrderMSB = False\n")
        if channels != 1:
            f.write(f"ElementNumberOfChannels = {channels}\n")
        f.write(f"ElementDataFile = {raw}\n")


def read_text(path: str) -> str:
    """Returns the whole of a text file."""
    with open(path) as f:
        return f.read()


def read_raw(path: str) -> array.array:
    """Reads the raw float32 file of an MHD image the engine wrote."""
    a = array.array("f")
    with open(path, "rb") as f:
        a.frombytes(f.read())
    assert len(a) == NX * NY * NZ, (path, len(a))
    return a


def make(d: str, repo: str, primaries: int, seed: int, shift: float = 0.0) -> None:
    """Writes the two CT phases, the fields, tables, plan and the two configs."""
    for sub in ("4DCT", "Fields", "out_separate", "out_accumulated"):
        os.makedirs(os.path.join(d, sub), exist_ok=True)
    # The beam enters at the high-y face and travels along -y: depth k is y index NY-1-k in the file.
    water = array.array("f", [WATER_HU]) * (NX * NY * NZ)
    bone = array.array("f", water)
    for z in range(NZ):
        for depth in range(BONE_FROM, BONE_TO):
            row = (z * NY + (NY - 1 - depth)) * NX
            for x in range(NX):
                bone[row + x] = BONE_HU
    write_mhd(os.path.join(d, "4DCT", "CT_1.mhd"), water)
    write_mhd(os.path.join(d, "4DCT", "CT_2.mhd"), bone)
    # Fields are in mm, 3 values a voxel. Only the first value of phase 2 is set; check() finds out from the
    # accumulated energy along which axis and in which direction the engine applies it.
    zero = array.array("f", [0.0]) * (3 * NX * NY * NZ)
    moved = array.array("f", [shift * MM, 0.0, 0.0]) * (NX * NY * NZ)
    for p, field in ((1, zero), (2, moved)):
        write_mhd(os.path.join(d, "Fields", f"Field_phase{p}_to_Ref.mhd"), field, 3)
        write_mhd(os.path.join(d, "Fields", f"Field_Ref_to_phase{p}.mhd"), zero, 3)  # not used with an imported 4DCT
    # HU numbers are labels: each maps to one density and one material (17 Water, 38 Bone_Cortical in Materials/list.dat).
    with open(os.path.join(d, "HU_Density.txt"), "w") as f:
        f.write("# HU\tdensity g/cm3\n-100\t1.0\n100\t1.0\n1400\t1.85\n1600\t1.85\n")
    with open(os.path.join(d, "HU_Material.txt"), "w") as f:
        f.write("# HU\tMaterial label\n-100\t17\n1400\t38\n")
    with open(os.path.join(d, "plan.txt"), "w") as f:
        f.write(
            "#TREATMENT-PLAN-DESCRIPTION\n#PlanName\nphases\n#NumberOfFractions\n1\n##FractionID\n1\n##NumberOfFields\n1\n"
            "###FieldsID\n1\n#TotalMetersetWeightOfAllFields\n1.000000\n\n#FIELD-DESCRIPTION\n###FieldID\n1\n"
            "###FinalCumulativeMeterSetWeight\n1.000000\n###GantryAngle\n0.000000\n###PatientSupportAngle\n0.000000\n"
            f"###IsocenterPosition\n{NX * MM / 2:.6f}\t {NY * MM:.6f}\t {NZ * MM / 2:.6f}\n###NumberOfControlPoints\n1\n\n"
            "#SPOTS-DESCRIPTION\n####ControlPointIndex\n1\n####SpotTunnedID\n1\n####CumulativeMetersetWeight\n0.000000\n"
            "####Energy (MeV)\n150.000000\n####NbOfScannedSpots\n1\n####X Y Weight\n0.000000 0.000000 1.000000\n"
        )
    common = [
        "Num_Threads 1", f"RNG_Seed {seed}", f"HU_Density_Conversion_File {d}/HU_Density.txt",
        f"HU_Material_Conversion_File {d}/HU_Material.txt", f"BDL_Machine_Parameter_File {repo}/BDL/BDL_default_DN.txt",
        f"BDL_Plan_File {d}/plan.txt", "Dose_MHD_Output True", "Energy_MHD_Output True", "LET_MHD_Output True",
        "LET_Calculation_Method StopPow", "Compute_stat_uncertainty False", "Simulate_Nuclear_Interactions False",
        "4D_Mode True", "Field_type Displacement",
    ]  # fmt: skip
    with open(os.path.join(d, "config_separate.txt"), "w") as f:
        lines = [*common, f"Num_Primaries {primaries}", "4D_Dose_Accumulation False", f"Output_Directory {d}/out_separate"]
        f.write("\n".join(lines) + "\n")
    with open(os.path.join(d, "config_accumulated.txt"), "w") as f:
        lines = [
            *common,
            f"Num_Primaries {2 * primaries}",
            "4D_Dose_Accumulation True",
            f"Output_Directory {d}/out_accumulated",
        ]
        f.write("\n".join(lines) + "\n")


def moved_by(values: array.array, stride: int, size: int, shift: float) -> list[float]:
    """The image as a reference voxel sees it through a uniform displacement of `shift` voxels along one axis.

    Linear interpolation between the two voxels on either side. Voxels whose neighbours fall outside the grid get
    NaN and are left out of every comparison.
    """
    if shift == 0:
        return list(values)
    low = int(shift // 1)
    part = shift - low
    out = [float("nan")] * len(values)
    for i in range(len(values)):
        along = (i // stride) % size
        if 0 <= along + low and along + low + 1 < size:
            out[i] = (1 - part) * values[i + low * stride] + part * values[i + (low + 1) * stride]
    return out


def check(d: str, shift: float = 0.0) -> int:
    """Compares the accumulated LET with the dose-averaged and the equal-weight combination of the two phases."""
    sep, acc = os.path.join(d, "out_separate"), os.path.join(d, "out_accumulated")
    e = [read_raw(os.path.join(sep, f"Energy_Phase{p}.raw")) for p in (1, 2)]
    dose = [read_raw(os.path.join(sep, f"Dose_Phase{p}.raw")) for p in (1, 2)]
    let = [read_raw(os.path.join(sep, f"LET_Phase{p}.raw")) for p in (1, 2)]
    got = read_raw(os.path.join(acc, "LET.raw"))
    e_acc = read_raw(os.path.join(acc, "Energy.raw"))
    e_max = max(max(e[0]), max(e[1]))
    voxels = range(len(got))

    # How the engine applied the field of phase 2: along x or y, forwards or backwards. The accumulated energy decides:
    # it must be the mean of phase 1 and the moved phase 2. This is also the control that the two runs pair; the
    # candidates that are not the engine's must not fit.
    candidates = [("none", 1, NX, 0.0)] if shift == 0 else [(f"{s:+} voxels along {axis}", stride, size, s) for axis, stride, size in (("x", 1, NX), ("y", NX, NY)) for s in (shift, -shift)]  # fmt: skip
    fits = []
    for name, stride, size, s in candidates:
        e2 = moved_by(e[1], stride, size, s)
        fits.append(max(abs(e_acc[i] - 0.5 * (e[0][i] + e2[i])) for i in voxels if e2[i] == e2[i]) / e_max)
        print(
            f"displacement {name}: accumulated energy against the mean of the phases, largest difference {fits[-1]:.2e} of the peak voxel"
        )
    name, stride, size, s = candidates[fits.index(min(fits))]
    if min(fits) > 1e-5 or (len(fits) > 1 and sorted(fits)[1] < 1e-2):
        print("FAIL: the two runs do not pair, or the displacement cannot be told: the comparison means nothing")
        return 2

    # Phase 2 as the reference phase sees it. Phase 1 is not displaced.
    e2, d2 = moved_by(e[1], stride, size, s), moved_by(dose[1], stride, size, s)
    d2_let = moved_by(array.array("f", [dose[1][i] * let[1][i] for i in voxels]), stride, size, s)
    e2_let = moved_by(array.array("f", [e[1][i] * let[1][i] for i in voxels]), stride, size, s)
    let2 = moved_by(let[1], stride, size, s)  # the finished LET map, interpolated: what must not be used

    print(f"displacement {name}. On the axis (x index {NX // 2}):")
    print("depth mm | energy ph1, ph2 (peak = 1) | LET ph1, ph2 | dose-averaged | equal weights | engine")
    for depth in range(60, 82, 2):
        i = ((NZ // 2) * NY + (NY - 1 - depth)) * NX + NX // 2
        right = (dose[0][i] * let[0][i] + d2_let[i]) / max(dose[0][i] + d2[i], 1e-30)
        print(
            f"{MM * (depth + 0.5):7.0f}  | {e[0][i] / e_max:.3f} {e2[i] / e_max:.3f} | {let[0][i]:6.3f} {let2[i]:6.3f} | "
            f"{right:6.3f} | {0.5 * (let[0][i] + let2[i]):6.3f} | {got[i]:6.3f}"
        )

    # The voxels compared: each phase left there either nothing or at least 1% of the peak voxel's energy.
    # A phase that left only a trace in a voxel (a few track ends) is left out, because the files cannot give the right
    # answer there: the LET scorer puts all the energy of a step in one voxel, the dose puts the continuous loss in one
    # voxel and a hard collision's in another, so with few steps the dose is not the weight the LET was scored with.
    # Limit 2%. Measured largest difference without displacement: 0.57% with 50000 primaries, 0.17% with 200000.
    n = bad_right = 0
    worst_right = worst_equal = worst_energy = worst_map = 0.0
    for i in voxels:
        if e2[i] != e2[i] or max(e[0][i], e2[i]) < 0.01 * e_max or any(0 < v < 0.01 * e_max for v in (e[0][i], e2[i])):
            continue
        right = (dose[0][i] * let[0][i] + d2_let[i]) / (dose[0][i] + d2[i])
        by_energy = (e[0][i] * let[0][i] + e2_let[i]) / (e[0][i] + e2[i])
        by_map = (dose[0][i] * let[0][i] + d2[i] * let2[i]) / (dose[0][i] + d2[i])
        n += 1
        worst_right = max(worst_right, abs(got[i] - right) / right)
        worst_equal = max(worst_equal, abs(got[i] - 0.5 * (let[0][i] + let2[i])) / right)
        worst_energy = max(worst_energy, abs(got[i] - by_energy) / right)
        worst_map = max(worst_map, abs(got[i] - by_map) / right)
        bad_right += abs(got[i] - right) > 0.02 * right
    print(f"{n} voxels compared:")
    print(f"  engine against dose-averaged: largest difference {100 * worst_right:.3f}%, {bad_right} voxels over 2%")
    print(f"  engine against energy-averaged (not per mass): largest difference {100 * worst_energy:.3f}%")
    print(
        f"  engine against dose-averaged with the LET map of phase 2 interpolated: largest difference {100 * worst_map:.3f}%"
    )
    print(f"  engine against equal weights: largest difference {100 * worst_equal:.3f}%")
    if n < 1000:
        print("FAIL: too few voxels: the comparison means nothing")
        return 2
    if bad_right > 0:
        print("FAIL: the accumulated LET is not the dose-averaged LET of the phases")
        return 1
    if worst_equal < 0.2 or worst_energy < 0.05 or (shift != 0 and worst_map < 0.05):
        print("FAIL: the case cannot tell dose-averaged from the wrong rules")
        return 2
    print("ok: the accumulated LET is the dose-averaged LET of the phases")
    return 0


def run(binary: str, primaries: int) -> int:
    """Makes each case in a temporary folder, runs the engine on both configs with 1 thread, and checks the result."""
    repo = os.getcwd()
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(repo, "Materials"))
    worst = 0
    for shift in (0.0, 2.5):
        print(f"--- phase 2 displaced by {shift} voxels ---")
        with tempfile.TemporaryDirectory(prefix="mcsq_let_phases.") as d:
            make(d, repo, primaries, 7, shift)
            for name in ("config_separate.txt", "config_accumulated.txt"):
                r = subprocess.run(
                    [os.path.abspath(binary), name], cwd=d, env=env, capture_output=True, text=True, check=False
                )
                if r.returncode != 0 or "Nbr primaries simulated" not in r.stdout:
                    print(f"FAIL: the engine did not finish {name} (rc={r.returncode})")
                    print((r.stdout + r.stderr)[-2000:])
                    return 2
            worst = max(worst, check(d, shift))
    return worst


if __name__ == "__main__":
    if len(sys.argv) in (3, 4) and sys.argv[1] == "run":
        sys.exit(run(sys.argv[2], int(sys.argv[3]) if len(sys.argv) == 4 else 50000))
    elif len(sys.argv) in (6, 7) and sys.argv[1] == "make":
        make(os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]) if len(sys.argv) == 7 else 0.0)  # fmt: skip
    elif len(sys.argv) in (3, 4) and sys.argv[1] == "check":
        sys.exit(check(os.path.abspath(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) == 4 else 0.0))
    else:
        sys.exit(__doc__)
