"""Regression test for issues #210 and #214: the phases of a 4DCT and the motion fields must belong together.

    test_4d_inputs.py BINARY     Run it from the repository root. Exit 0: pass. Standard library only.

The engine reads 4DCT/CT_1.mhd, CT_2.mhd and so on until a number is missing, and counts the fields in the same way.
- A phase or a field that is there but would not be read must stop the run: one after a missing number, or number 0.
- With motion fields, there must be as many phases as fields.
- All fields must be on one grid. The engine uses one grid for all of them, so another one moves the dose wrongly.
- More than 20 phases can be made into a reference image.
Refused runs must end with exit code 1 and a message, before the simulation. The case is the one of test_let_phases.py:
phase 1 is water, phase 2 has a slab of bone and is moved by 5 voxels.
"""

import array
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections.abc import Callable
from dataclasses import dataclass, field

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_let_phases as case

VOXELS = case.NX * case.NY * case.NZ
SHIFT = 5.0  # voxels
FIELD_FILES = ("Field_phase{}_to_Ref", "Field_Ref_to_phase{}")
Change = Callable[[str], None]  # changes the input files in a folder


@dataclass
class Case:
    """One run. `message` is empty for a run that must be accepted."""

    changes: list[Change] = field(default_factory=list)
    message: str = ""
    config: list[str] = field(default_factory=list)


def image(path: str) -> list[str]:
    """The two files of an image, header first."""
    return [path + ".mhd", path + ".raw"]


def remove(*names: str) -> Change:
    """Deletes images."""

    def change(d: str) -> None:
        for name in names:
            for path in image(os.path.join(d, name)):
                os.remove(path)

    return change


def copy(source: str, target: str) -> Change:
    """Copies an image. The header of the copy names the copy's own raw file."""

    def change(d: str) -> None:
        (header, raw), (new_header, new_raw) = image(os.path.join(d, source)), image(os.path.join(d, target))
        shutil.copyfile(raw, new_raw)
        text = case.read_text(header)
        old = f"ElementDataFile = {os.path.basename(raw)}"
        assert text.count(old) == 1, header
        with open(new_header, "w") as f:
            f.write(text.replace(old, f"ElementDataFile = {os.path.basename(new_raw)}"))

    return change


def rename(source: str, target: str) -> Change:
    """Renames an image."""

    def change(d: str) -> None:
        copy(source, target)(d)
        remove(source)(d)

    return change


def phases(count: int) -> list[Change]:
    """Adds copies of phase 2 and its fields, up to `count` phases."""
    images = ["4DCT/CT_{}", *(f"Fields/{name}" for name in FIELD_FILES)]
    return [copy(name.format(2), name.format(n)) for n in range(3, count + 1) for name in images]


def header(name: str, key: str, value: str) -> Change:
    """Replaces one line of a field's header."""

    def change(d: str) -> None:
        path = os.path.join(d, "Fields", name + ".mhd")
        text, count = re.subn(rf"(?m)^{key} = .*$", f"{key} = {value}", case.read_text(path))
        assert count == 1, (path, key)
        with open(path, "w") as f:
            f.write(text)

    return change


def half_the_slices(name: str) -> list[Change]:
    """Cuts a field to half its slices, in the header and in the data."""

    def cut(d: str) -> None:
        path = os.path.join(d, "Fields", name + ".raw")
        os.truncate(path, os.path.getsize(path) // 2)

    return [header(name, "DimSize", f"{case.NX} {case.NY} {case.NZ // 2}"), cut]


def empty_file(name: str) -> Change:
    """Writes an empty file."""

    def change(d: str) -> None:
        with open(os.path.join(d, name), "w"):
            pass

    return change


ACCUMULATED = ["4D_Dose_Accumulation True"]
SEPARATE = ["4D_Dose_Accumulation False"]
REFERENCE = ["4D_Dose_Accumulation True", "Create_Ref_from_4DCT True", "Densities_Output True"]
WATER_MEDIAN = [*REFERENCE, "Num_Threads 4"]  # several threads, each with its own list for the median
VELOCITY = ["4D_Dose_Accumulation True", "Field_type Velocity"]
MM = f"{case.MM}"


def count_cases() -> dict[str, Case]:
    """The number of phases and fields (issue #210)."""
    not_read = "would not be read"
    return {
        "2 phases, 2 fields": Case(config=ACCUMULATED),
        "2 phases, no accumulation, no fields": Case([shutil_fields], config=SEPARATE),
        "1 phase, 2 fields": Case([remove("4DCT/CT_2")], '"./4DCT" has 1 phases, but "./Fields" has fields for 2', ACCUMULATED),
        "1 phase, 2 fields, reference image": Case([remove("4DCT/CT_2")], '"./4DCT" has 1 phases, but "./Fields" has fields for 2', REFERENCE),
        "1 phase, 2 fields, velocity": Case([remove("4DCT/CT_2")], '"./4DCT" has 1 phases, but "./Fields" has fields for 2', VELOCITY),
        "2 phases, 1 field": Case([remove(*(f"Fields/{n.format(2)}" for n in FIELD_FILES))], '"./4DCT" has 2 phases, but "./Fields" has fields for 1', ACCUMULATED),
        "2 phases, 1 field, reference image": Case(
            [remove(*(f"Fields/{n.format(2)}" for n in FIELD_FILES))], '"./4DCT" has 2 phases, but "./Fields" has fields for 1', REFERENCE
        ),
        "phase 2 of 3 missing": Case([*phases(3), remove("4DCT/CT_2")], f'"CT_3.mhd" {not_read}', ACCUMULATED),
        "phase 2 of 3 missing, no accumulation": Case([rename("4DCT/CT_2", "4DCT/CT_3")], f'"CT_3.mhd" {not_read}', SEPARATE),
        "phases 5 to 8 of 12 missing": Case(
            [*phases(12), remove(*(f"4DCT/CT_{n}" for n in range(5, 9)))], f'"CT_9.mhd" {not_read}', SEPARATE
        ),
        "phases numbered from 0": Case([copy("4DCT/CT_1", "4DCT/CT_0")], f'"CT_0.mhd" {not_read}', SEPARATE),
        "phase 1 missing": Case([remove("4DCT/CT_1")], f'"CT_2.mhd" {not_read}', SEPARATE),
        "phase 3 written as 03": Case([copy("4DCT/CT_2", "4DCT/CT_03")], f'"CT_03.mhd" {not_read}', SEPARATE),
        "field to phase 2 of 3 missing": Case(
            [*phases(3), remove("Fields/Field_Ref_to_phase2")], f'"Field_Ref_to_phase3.mhd" {not_read}', ACCUMULATED
        ),
        "field to phase 2 of 3 missing, velocity": Case(
            [*phases(3), remove("Fields/Field_Ref_to_phase2")], f'"Field_Ref_to_phase3.mhd" {not_read}', VELOCITY
        ),
        "one field from a phase too many": Case(
            [copy("Fields/Field_phase2_to_Ref", "Fields/Field_phase3_to_Ref")], "to a phase, but 3 back", ACCUMULATED
        ),
        "one field from a phase missing": Case([remove("Fields/Field_phase2_to_Ref")], "to a phase, but 1 back", ACCUMULATED),
        "field from phase 2 of 3 missing": Case(
            [*phases(3), remove("Fields/Field_phase2_to_Ref")], f'"Field_phase3_to_Ref.mhd" {not_read}', ACCUMULATED
        ),
        "fields from phases are not used with velocity": Case(
            [copy("Fields/Field_phase2_to_Ref", "Fields/Field_phase3_to_Ref")], config=VELOCITY
        ),
        "other files beside the images": Case(
            [empty_file(f"4DCT/{n}") for n in ("CT_2 copy.mhd", "._CT_3.mhd", "CT_3.raw", "CT_3.mhd.bak", "CT_.mhd", "notes.txt")]
            + [empty_file(f"Fields/{n}") for n in ("Field_Ref_to_phase2 copy.mhd", "._Field_Ref_to_phase3.mhd", "Field_phase_to_Ref.mhd")],
            config=ACCUMULATED,
        ),
        "10 phases": Case(phases(10), config=ACCUMULATED),
        "20 phases, reference image": Case(phases(20), config=REFERENCE),
        "21 phases, reference image": Case(phases(21), config=REFERENCE),
        "45 phases, reference image": Case(phases(45), config=REFERENCE),
        # 26 phases of water and 19 with bone: the median is water, but of the first 20 phases it is bone.
        "45 phases, water after the 20th": Case([*phases(45), *(copy("4DCT/CT_1", f"4DCT/CT_{n}") for n in range(21, 46))], config=WATER_MEDIAN),
    }


def shutil_fields(d: str) -> None:
    """Deletes the folder of fields."""
    shutil.rmtree(os.path.join(d, "Fields"))


def grid_cases() -> dict[str, Case]:
    """The grid of the fields (issue #214): each field in turn, against the first that the engine reads."""
    cases = {}
    displacement = ("Field_Ref_to_phase1", "Field_phase2_to_Ref", "Field_Ref_to_phase2")
    for kind, config, names in (("displacement", ACCUMULATED, displacement), ("velocity", VELOCITY, ("Field_Ref_to_phase2",))):
        for name in names:
            refused = f'{name}.mhd" is not on the same grid'
            cases[f"{kind}, {name}: half the slices"] = Case(half_the_slices(name), refused, config)
            for axis in range(3):
                spacing, offset = [MM] * 3, ["0"] * 3
                spacing[axis], offset[axis] = "2.1", "1.0"
                cases[f"{kind}, {name}: spacing along {'xyz'[axis]}"] = Case([header(name, "ElementSpacing", " ".join(spacing))], refused, config)
                cases[f"{kind}, {name}: origin along {'xyz'[axis]}"] = Case([header(name, "Offset", " ".join(offset))], refused, config)
        # 0.0005 mm is 0.025 % of a voxel, but 2.5 % of one over the 100 voxels along y.
        cases[f"{kind}: a small spacing difference that adds up"] = Case(
            [header("Field_Ref_to_phase2", "ElementSpacing", "2.0 2.0005 2.0")], 'Field_Ref_to_phase2.mhd" is not on the same grid', config
        )
        cases[f"{kind}: the same grid, written with rounding"] = Case(
            [header("Field_Ref_to_phase2", "ElementSpacing", "2.000001 1.999999 2.0"), header("Field_Ref_to_phase2", "Offset", "0.00001 0 0")],
            config=config,
        )
    return cases


def densities_are_the_median(d: str, bone: float) -> list[str]:
    """The reference image has the median density of the phases: phase 1 is water, all others have the bone.

    The fields move the phases, so only voxels far from the edges are compared: those that are bone in all phases
    after the move, and those that are water in all.
    """
    got = case.read_raw(os.path.join(d, "out", "Densities_ref.raw"))
    middle = (case.NZ // 2 * case.NY + case.NY - 1 - (case.BONE_FROM + case.BONE_TO) // 2) * case.NX + case.NX // 2
    water = (case.NZ // 2 * case.NY + case.NY - 2) * case.NX + case.NX // 2
    faults = []
    for name, voxel, expected in (("bone", middle, bone), ("water", water, 1.0)):
        if abs(got[voxel] - expected) > 1e-4:
            faults.append(f"density of the reference image in {name}: {got[voxel]}, expected {expected}")
    return faults


def run(binary: str, root: str, number: int, test: Case) -> tuple[list[str], array.array | None]:
    """Runs one case in its own folder; returns its faults and its dose."""
    d = os.path.join(root, str(number))
    os.makedirs(os.path.join(d, "out"))
    case.make(d, os.getcwd(), 500, 7, SHIFT)
    for change in test.changes:
        change(d)
    config = [
        *([] if any(line.startswith("Num_Threads") for line in test.config) else ["Num_Threads 1"]), "RNG_Seed 7", "Num_Primaries 2000", f"HU_Density_Conversion_File {d}/HU_Density.txt",
        f"HU_Material_Conversion_File {d}/HU_Material.txt", f"BDL_Machine_Parameter_File {os.getcwd()}/BDL/BDL_default_DN.txt",
        f"BDL_Plan_File {d}/plan.txt", f"Output_Directory {d}/out", "Dose_MHD_Output True", "Compute_stat_uncertainty False",
        "Simulate_Nuclear_Interactions False", "4D_Mode True",
    ]  # fmt: skip
    if not any(line.startswith("Field_type") for line in test.config):
        config.append("Field_type Displacement")
    with open(os.path.join(d, "config.txt"), "w") as f:
        f.write("\n".join([*config, *test.config]) + "\n")
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(os.getcwd(), "Materials"))
    try:
        r = subprocess.run([binary, "config.txt"], cwd=d, env=env, capture_output=True, text=True, check=False, timeout=300)
    except subprocess.TimeoutExpired:
        return ["the engine did not end within 300 s"], None
    text = r.stdout + r.stderr
    # A refusal and a sanitizer report can both end with 1, so the exit code can't tell them apart.
    faults = [line.strip()[:200] for line in text.splitlines() if "Sanitizer" in line or "runtime error:" in line][:2]
    refused = bool(test.message)
    if r.returncode != int(refused):
        faults.append(f"exit code {r.returncode}, expected {int(refused)}")
    if refused:
        if test.message not in text:
            faults.append(f"not printed: {test.message}")
        if "Initialization time" in text or os.listdir(os.path.join(d, "out")):
            faults.append("the simulation was started")
        return faults, None
    faults += [f"printed: {line.strip()[:200]}" for line in text.splitlines() if "Error" in line]
    if faults:
        return faults, None
    if test.config == REFERENCE:
        count = sum(name.endswith(".mhd") for name in os.listdir(os.path.join(d, "4DCT")))
        faults += densities_are_the_median(d, (1.0 + 1.85) / 2 if count == 2 else 1.85)
    elif test.config == WATER_MEDIAN:
        faults += densities_are_the_median(d, 1.0)
    dose = [f for f in sorted(os.listdir(os.path.join(d, "out"))) if re.fullmatch(r"Dose.*\.raw", f)]
    if not dose or max(case.read_raw(os.path.join(d, "out", dose[0]))) <= 0:
        return [*faults, "no dose"], None
    return faults, case.read_raw(os.path.join(d, "out", dose[0]))


# These runs must give the dose of the first of the pair: the difference in their files must not matter.
SAME_DOSE = {
    "other files beside the images": "2 phases, 2 fields",
    "displacement: the same grid, written with rounding": "2 phases, 2 fields",
    "fields from phases are not used with velocity": "velocity: the same grid, written with rounding",
}


def main(binary: str) -> int:
    """Runs every case and prints one line for each."""
    cases = grid_cases() | count_cases()
    failures, doses = 0, {}
    with tempfile.TemporaryDirectory(prefix="mcsq_4d_inputs.") as root:
        for number, (name, test) in enumerate(cases.items()):
            faults, doses[name] = run(binary, root, number, test)
            shutil.rmtree(os.path.join(root, str(number)))
            print(f"{'FAIL' if faults else 'ok'}: {name}")
            print("".join(f"    {fault}\n" for fault in faults[:4]), end="", flush=True)
            failures += bool(faults)
    for name, like in SAME_DOSE.items():
        a, b = doses[name], doses[like]
        if a is None or b is None or max(abs(x - y) for x, y in zip(a, b, strict=True)) > 0.02 * max(b):
            print(f'FAIL: the dose of "{name}" is not that of "{like}"')
            failures += 1
    print(f"{failures} faults in {len(cases)} cases" if failures else f"PASS: 4D inputs, {len(cases)} cases")
    return 1 if failures else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1])))
