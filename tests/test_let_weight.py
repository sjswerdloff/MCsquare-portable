"""Test of LET_Weight_MHD_Output through the whole engine: the denominator of the dose-averaged LET, written per voxel.

    test_let_weight.py run BINARY [PRIMARIES [DIR]]   the test: writes the cases into a new folder, runs the engine on
                                                      each config with 1 thread and a fixed seed, checks. Run it from
                                                      the repository root. Exit 0: pass, 1: a check failed, 2: the
                                                      engine did not do what the test needs to mean anything.
    test_let_weight.py make DIR REPO PRIMARIES SEED   only writes the inputs and the configs into DIR
    test_let_weight.py check DIR                      only checks the runs found in DIR

Standard library only. Nothing is deleted: without DIR the folder is a new one under the system's temporary folder, and
its name is printed. DIR must not exist yet.

The grid is 24 x 100 x 24 voxels of 2 mm; one 150 MeV spot enters at the high-y face. Two phantoms: water, and water
with 20 mm of bone at 10-30 mm depth. The runs, each with its own output folder:

    water_off        water, nuclear interactions off, Dose + Energy + LET
    water_on         the same with LET_Weight_MHD_Output True
    water_only       the same with the weight as the only LET output
    bone_off         bone slab, nuclear interactions on, LET_Protons_Only, statistical batches, Dose + Energy + LET
    bone_on          the same with LET_Weight_MHD_Output True
    beams            water, nuclear interactions off, a plan of two fields with weights 1 and 3, Export_Beam_dose True
    refused_*        the weight asked for where runs are accumulated or in beamlet mode: no inputs, never simulated

What is checked, and why:

1. Output only. Dose, Energy and LET of *_on are the same bytes as those of *_off.
2. The weight has no NaN or infinity and is not all zero, and a voxel has a LET above zero only where it has a weight
   above zero.
3. Nuclear interactions off: sum(LET_Weight) = sum(Energy) within 1e-4 of the sum. Without nuclear interactions the LET
   scorer counts every energy the dose does, but it puts a whole step at one point of the step, and the dose puts the
   continuous loss in the voxel the step starts in and a hard collision's in the voxel it ends in. Voxel by voxel they
   differ; over the grid they differ only by
     - the last step of a particle that leaves the grid (in Energy, not in the LET), and steps whose scoring point
       falls outside the grid;
     - voxels with a negative sum (straggling can give a step a negative loss): Energy sets them to 0, the weight not;
     - float32 rounding, which differs because the dose adds a step in two parts.
   The first two can only make the weight the smaller. Measured on this case (20000 primaries, seed 7, macOS arm64,
   clang): weight / energy - 1 = -2.06e-5, that is -3038 eV per primary, and the outermost layer of voxels alone has
   -3377 eV (the rest of the grid +339 eV): it is the particles that leave through the sides. The test prints both.
   The limit is 1e-4; a wrong normalisation (per fraction, per batch, per thread, per voxel volume) is off by far more.
4. Nuclear interactions on, LET_Protons_Only: sum(LET_Weight) is below sum(Energy) by more than that limit, because
   the LET leaves out what nuclear interactions deposit on the spot and every deuteron and alpha (measured here:
   weight / energy = 0.980). It must also be above 0.8: far more than a fifth missing is not nuclear physics.
5. The weight on its own turns the LET scoring on: water_only writes the same LET_Weight bytes as water_on, the same
   Dose bytes as water_off, and no LET file.
6. With 4D accumulation, with random robustness scenarios (fractions are accumulated) and in beamlet mode the engine
   stops before simulating, with exit code not 0 and a message that names the setting.
7. One output for each beam: check 3 for each beam on its own. A beam is a part of the plan, so its outputs are scaled by
   its part of the plan's weight. For a whole plan that factor is 1, and no other check would see it missing (issue #222).
   The energies of the two beams must be 1 : 3 within 1%, or the case tests nothing.
"""

import array
import math
import os
import subprocess
import sys
import tempfile

NX, NY, NZ, MM = 24, 100, 24, 2.0
WATER_HU, BONE_HU = 0.0, 1500.0
BONE_FROM, BONE_TO = 5, 15  # depth in voxels: 10 to 30 mm
SEED = 7
SUM_LIMIT = 1e-4  # check 3: |sum(weight) / sum(energy) - 1| without nuclear interactions
REFUSED_TEXT = "LET_Weight_MHD_Output is not available"
SIMULATED = ("water_off", "water_on", "water_only", "bone_off", "bone_on", "beams")
BEAM_WEIGHTS = (1.0, 3.0)  # check 7: the weights of the two fields
REFUSED = {
    "refused_4d": ["4D_Mode True", "4D_Dose_Accumulation True"],
    "refused_fractions": ["Robustness_Mode True", "Scenario_selection Random"],
    "refused_beamlet": ["Beamlet_Mode True"],
}


def write_mhd(path: str, values: array.array) -> None:
    """Writes a float32 MHD image (header and raw file)."""
    raw = os.path.basename(path)[:-4] + ".raw"
    with open(path[:-4] + ".raw", "wb") as f:
        values.tofile(f)
    with open(path, "w") as f:
        f.write(f"ObjectType = Image\nNDims = 3\nDimSize = {NX} {NY} {NZ}\nElementSpacing = {MM} {MM} {MM}\n")
        f.write(f"Offset = 0 0 0\nElementType = MET_FLOAT\nElementByteOrderMSB = False\nElementDataFile = {raw}\n")


def read_bytes(path: str) -> bytes:
    """Returns the whole of a binary file."""
    with open(path, "rb") as f:
        return f.read()


def read_raw(path: str) -> array.array:
    """Reads the raw float32 file of an MHD image the engine wrote."""
    a = array.array("f")
    a.frombytes(read_bytes(path))
    assert len(a) == NX * NY * NZ, (path, len(a))
    return a


def is_outermost(i: int) -> bool:
    """True for a voxel on a face of the grid."""
    x, y, z = i % NX, (i // NX) % NY, i // (NX * NY)
    return x in (0, NX - 1) or y in (0, NY - 1) or z in (0, NZ - 1)


def plan_text(weights: tuple[float, ...]) -> str:
    """A plan with one field for each weight. Every field has the same single spot of 150 MeV."""
    fields = range(1, len(weights) + 1)
    text = (
        "#TREATMENT-PLAN-DESCRIPTION\n#PlanName\nweight\n#NumberOfFractions\n1\n##FractionID\n1\n"
        f"##NumberOfFields\n{len(weights)}\n" + "".join(f"###FieldsID\n{f}\n" for f in fields)
    )
    text += f"#TotalMetersetWeightOfAllFields\n{sum(weights):.6f}\n"
    for f, weight in zip(fields, weights, strict=True):
        text += (
            f"\n#FIELD-DESCRIPTION\n###FieldID\n{f}\n###FinalCumulativeMeterSetWeight\n{weight:.6f}\n"
            "###GantryAngle\n0.000000\n###PatientSupportAngle\n0.000000\n"
            f"###IsocenterPosition\n{NX * MM / 2:.6f}\t {NY * MM:.6f}\t {NZ * MM / 2:.6f}\n###NumberOfControlPoints\n1\n\n"
            "#SPOTS-DESCRIPTION\n####ControlPointIndex\n1\n####SpotTunnedID\n1\n####CumulativeMetersetWeight\n0.000000\n"
            f"####Energy (MeV)\n150.000000\n####NbOfScannedSpots\n1\n####X Y Weight\n0.000000 0.000000 {weight:.6f}\n"
        )
    return text


def make(d: str, repo: str, primaries: int, seed: int) -> None:
    """Writes the two CTs, the tables, the plan and one config per run into the new folder d."""
    os.makedirs(d)
    # The beam enters at the high-y face and travels along -y: depth k is y index NY-1-k in the file.
    water = array.array("f", [WATER_HU]) * (NX * NY * NZ)
    bone = array.array("f", water)
    for z in range(NZ):
        for depth in range(BONE_FROM, BONE_TO):
            row = (z * NY + (NY - 1 - depth)) * NX
            for x in range(NX):
                bone[row + x] = BONE_HU
    write_mhd(os.path.join(d, "CT_water.mhd"), water)
    write_mhd(os.path.join(d, "CT_bone.mhd"), bone)
    # HU numbers are labels: each maps to one density and one material (17 Water, 38 Bone_Cortical in Materials/list.dat).
    with open(os.path.join(d, "HU_Density.txt"), "w") as f:
        f.write("# HU\tdensity g/cm3\n-100\t1.0\n100\t1.0\n1400\t1.85\n1600\t1.85\n")
    with open(os.path.join(d, "HU_Material.txt"), "w") as f:
        f.write("# HU\tMaterial label\n-100\t17\n1400\t38\n")
    with open(os.path.join(d, "plan.txt"), "w") as f:
        f.write(plan_text((1.0,)))
    with open(os.path.join(d, "plan_beams.txt"), "w") as f:
        f.write(plan_text(BEAM_WEIGHTS))
    common = [
        "Num_Threads 1", f"RNG_Seed {seed}", f"Num_Primaries {primaries}", f"HU_Density_Conversion_File {d}/HU_Density.txt",
        f"HU_Material_Conversion_File {d}/HU_Material.txt", f"BDL_Machine_Parameter_File {repo}/BDL/BDL_default_DN.txt",
        "LET_Calculation_Method StopPow",
    ]  # fmt: skip
    outputs = ["Dose_MHD_Output True", "Energy_MHD_Output True", "LET_MHD_Output True"]
    water_case = [f"CT_File {d}/CT_water.mhd", "Simulate_Nuclear_Interactions False", "Compute_stat_uncertainty False"]
    bone_case = [f"CT_File {d}/CT_bone.mhd", "Simulate_Nuclear_Interactions True", "LET_Protons_Only True", "Compute_stat_uncertainty True"]  # fmt: skip
    weight = "LET_Weight_MHD_Output True"
    configs = {
        "water_off": [*water_case, *outputs],
        "water_on": [*water_case, *outputs, weight],
        "water_only": [*water_case, "Dose_MHD_Output True", weight],
        "bone_off": [*bone_case, *outputs],
        "bone_on": [*bone_case, *outputs, weight],
        "beams": [*water_case, *outputs, weight, "Export_Beam_dose True"],
    }
    for name, mode in REFUSED.items():
        configs[name] = [*water_case, *outputs, weight, *mode]
    for name, lines in configs.items():
        with open(os.path.join(d, f"config_{name}.txt"), "w") as f:
            plan = "plan_beams.txt" if name == "beams" else "plan.txt"
            f.write("\n".join([*common, *lines, f"BDL_Plan_File {d}/{plan}", f"Output_Directory {d}/out_{name}"]) + "\n")


class Checks:
    """Prints one line per check and counts the failures."""

    def __init__(self) -> None:
        self.failed = 0

    def check(self, passed: bool, what: str) -> None:
        """Records one check."""
        print(("ok:   " if passed else "FAIL: ") + what)
        self.failed += not passed


def check(d: str) -> int:
    """Checks the outputs of the simulated runs found in d. Returns 0 (pass), 1 (a check failed) or 2 (cannot tell)."""
    c = Checks()

    def out(run: str, name: str) -> str:
        return os.path.join(d, f"out_{run}", name)

    # 1. Output only.
    for case in ("water", "bone"):
        for name in ("Dose.raw", "Energy.raw", "LET.raw"):
            off, on = read_bytes(out(f"{case}_off", name)), read_bytes(out(f"{case}_on", name))
            if len(off) != 4 * NX * NY * NZ or max(read_raw(out(f"{case}_off", name))) <= 0:
                print(f"FAIL: {case}_off/{name} is empty or all zero: comparing it means nothing")
                return 2
            c.check(off == on, f"{case}: {name} is the same bytes with and without LET_Weight_MHD_Output")

    sums = {}
    for case in ("water", "bone"):
        weight, energy, let = (read_raw(out(f"{case}_on", name)) for name in ("LET_Weight.raw", "Energy.raw", "LET.raw"))
        # 2. A usable weight.
        c.check(all(math.isfinite(v) for v in weight), f"{case}: the weight has no NaN or infinity")
        n_weight, n_let = sum(v > 0 for v in weight), sum(v > 0 for v in let)
        c.check(n_weight > 0, f"{case}: the weight is not all zero ({n_weight} voxels above zero, largest {max(weight):.4g} eV)")
        orphans = sum(1 for w, v in zip(weight, let, strict=True) if v > 0 and not w > 0)
        c.check(n_let > 0 and orphans == 0, f"{case}: each of the {n_let} voxels with a LET has a weight ({orphans} have none)")
        sums[case] = (math.fsum(weight), math.fsum(energy))
        print(f"      {case}: sum of the weight {sums[case][0]:.6e} eV, sum of the energy {sums[case][1]:.6e} eV per primary")
        edge = [i for i in range(len(weight)) if is_outermost(i)]
        print(
            f"      {case}: weight - energy = {sums[case][0] - sums[case][1]:+.0f} eV, of which in the outermost layer of voxels "
            f"{math.fsum(weight[i] for i in edge) - math.fsum(energy[i] for i in edge):+.0f} eV"
        )
    if min(sums["water"][1], sums["bone"][1]) <= 0:
        print("FAIL: the energy output sums to nothing: the comparison means nothing")
        return 2

    # 3. Nuclear interactions off: the weight sums to the energy.
    ratio = sums["water"][0] / sums["water"][1]
    c.check(abs(ratio - 1) <= SUM_LIMIT, f"water, nuclear off: weight / energy - 1 = {ratio - 1:+.2e} (limit {SUM_LIMIT:.0e})")

    # 4. Nuclear interactions on, protons only: the weight is the smaller.
    ratio = sums["bone"][0] / sums["bone"][1]
    c.check(0.8 < ratio < 1 - SUM_LIMIT, f"bone, nuclear on, protons only: weight / energy = {ratio:.4f} (between 0.8 and 1 - {SUM_LIMIT:.0e})")

    # 5. The weight as the only LET output.
    same = read_bytes(out("water_only", "LET_Weight.raw")) == read_bytes(out("water_on", "LET_Weight.raw"))
    c.check(same, "weight only: LET_Weight is the same bytes as with the LET output")
    same = read_bytes(out("water_only", "Dose.raw")) == read_bytes(out("water_off", "Dose.raw"))
    c.check(same, "weight only: Dose is the same bytes as without the weight")
    c.check(not os.path.exists(out("water_only", "LET.mhd")), "weight only: no LET file is written")
    c.check(not os.path.exists(out("water_off", "LET_Weight.mhd")), "option off: no LET_Weight file is written")

    # 7. Each beam on its own: its outputs are scaled by its part of the plan's weight.
    energies = []
    for beam in range(1, len(BEAM_WEIGHTS) + 1):
        weight, energy = (math.fsum(read_raw(out("beams", f"{name}_Beam{beam}.raw"))) for name in ("LET_Weight", "Energy"))
        energies.append(energy)
        if energy <= 0:
            print(f"FAIL: the energy of beam {beam} sums to nothing: the comparison means nothing")
            return 2
        ratio = weight / energy
        c.check(abs(ratio - 1) <= SUM_LIMIT, f"beam {beam}: weight / energy - 1 = {ratio - 1:+.2e} (limit {SUM_LIMIT:.0e})")
    share, wanted = energies[1] / energies[0], BEAM_WEIGHTS[1] / BEAM_WEIGHTS[0]
    c.check(abs(share / wanted - 1) <= 0.01, f"energy of beam 2 / energy of beam 1 = {share:.4f} (weights: {wanted:.0f})")

    return 1 if c.failed else 0


def run(binary: str, primaries: int, d: str) -> int:
    """Makes the cases in the new folder d, runs the engine on every config, and checks."""
    repo = os.getcwd()
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(repo, "Materials"))
    print(f"working folder (kept): {d}")
    make(d, repo, primaries, SEED)

    def engine(name: str) -> subprocess.CompletedProcess:
        return subprocess.run(
            [os.path.abspath(binary), f"config_{name}.txt"], cwd=d, env=env, capture_output=True, text=True, check=False
        )

    for name in SIMULATED:
        r = engine(name)
        if r.returncode != 0 or "Nbr primaries simulated" not in r.stdout:
            print(f"FAIL: the engine did not finish {name} (rc={r.returncode})")
            print((r.stdout + r.stderr)[-2000:])
            return 2
    worst = check(d)

    # 6. Refused where runs are accumulated, and in beamlet mode. These configs have none of the inputs their modes
    # need, so an engine that does not refuse them fails later with another message, or simulates: both fail here.
    for name in REFUSED:
        r = engine(name)
        refused = r.returncode != 0 and REFUSED_TEXT in r.stdout and "Nbr primaries simulated" not in r.stdout
        print(("ok:   " if refused else "FAIL: ") + f"{name}: refused before simulating (rc={r.returncode})")
        if not refused:
            print((r.stdout + r.stderr)[-1000:])
            worst = max(worst, 1)
    print("PASS: LET_Weight_MHD_Output" if worst == 0 else "FAILED")
    return worst


if __name__ == "__main__":
    if len(sys.argv) in (3, 4, 5) and sys.argv[1] == "run":
        folder = os.path.abspath(sys.argv[4]) if len(sys.argv) == 5 else os.path.join(tempfile.mkdtemp(prefix="mcsq_let_weight."), "case")
        sys.exit(run(sys.argv[2], int(sys.argv[3]) if len(sys.argv) >= 4 else 20000, folder))
    elif len(sys.argv) == 6 and sys.argv[1] == "make":
        make(os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
    elif len(sys.argv) == 3 and sys.argv[1] == "check":
        sys.exit(check(os.path.abspath(sys.argv[2])))
    else:
        sys.exit(__doc__)
