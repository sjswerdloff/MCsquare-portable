"""Regression test for issue #197: image files that don't fit their header are refused, and good ones are read right.

    test_image_files.py BINARY     Run it from the repository root. Exit 0: pass. Standard library only.

The images are the CT, the phases of a 4DCT, motion fields, and structures as MHD or sparse files. A file that is cut
short, too long, of another grid or with another number of channels must stop the run before the simulation, with a
message. Good files must run, and the maps and DVHs that the engine writes must match the images they were read from.

Issue #212 added `header_cases`: big-endian data, structure names of any length, sparse headers that are cut off, and
the DVH of a structure without voxels.
"""

import array
import os
import re
import struct
import subprocess
import sys
import tempfile
from collections.abc import Callable
from dataclasses import dataclass, field

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_let_phases as case

NX, NY, NZ, MM = case.NX, case.NY, case.NZ, case.MM
GRID = (NX, NY, NZ)
VOXELS = NX * NY * NZ
TYPES = {"MET_FLOAT": "f", "MET_DOUBLE": "d", "MET_INT": "i", "MET_SHORT": "h"}
WATER, BONE = 17, 38  # material labels
RHO = 2.5  # density of the override
SPOT_MU = 1000  # high enough for doses of many DVH bins
# What a DVH multiplies the dose map by: Gy per (eV/g per proton), times the protons per MU of the beam model at 150 MeV.
DOSE_SCALE = 1.602176e-19 * 1000 * 115140000.0 * SPOT_MU
DVH_BINS, DVH_MAX = 4096, 100.0

Files = dict[str, bytes]  # path in the working folder: content
Check = Callable[[str, str], list[str]]  # (output folder, folder of all cases) -> faults


@dataclass
class Case:
    """One run of the engine. `message` must be printed; if `refused`, the run must also stop before the simulation."""

    files: Files
    message: str = ""
    refused: bool = False
    config: list[str] = field(default_factory=list)
    check: Check | None = None


HU = [i % 97 - 50 for i in range(VOXELS)]  # a pattern that fits no row, so a shifted value shows
DENSITY = [1 + hu / 1000 for hu in HU]  # by HU_Density.txt below
# The structure: a box on the beam axis, from 40 to 120 mm depth.
BOX = [int(8 <= i % NX < 16 and 40 <= i // NX % NY < 80 and 8 <= i // (NX * NY) < 16) for i in range(VOXELS)]
BOX_AND_LAST = BOX[:-1] + [1]


def image(path: str, values: list, kind: str = "MET_SHORT", change: int = 0, channels: int = 1, grid: tuple = GRID,
          spacing: float = MM, offset: float = 0.0, extra: str = "") -> Files:  # fmt: skip
    """An MHD header and its raw file, which is `change` bytes longer or shorter than the values."""
    raw = array.array(TYPES[kind], values).tobytes()
    raw = raw[: len(raw) + change] + bytes(max(change, 0))
    header = (
        f"ObjectType = Image\nNDims = 3\nDimSize = {grid[0]} {grid[1]} {grid[2]}\n"
        f"ElementSpacing = {spacing} {spacing} {spacing}\nOffset = {offset} 0 0\nElementType = {kind}\n"
        f"ElementNumberOfChannels = {channels}\n{extra}ElementDataFile = {os.path.basename(path)}.raw\n"
    )
    return {f"{path}.mhd": header.encode(), f"{path}.raw": raw}


def sparse(path: str, blocks: list[tuple[int, int]], count: int | None = None, cut: int | None = None, extra: bytes = b"") -> Files:
    """A sparse image of ones in blocks of (first voxel, number of voxels), cut after `cut` bytes."""
    header = (
        "SimulationDate = 2026/12/30 12:00:00\nPlanName = test\n"
        f"ImageSize = {NX} {NY} {NZ}\nVoxelSpacing = {MM} {MM} {MM}\nOffset = 0 0 0\nBinaryFile = {os.path.basename(path)}.bin\n"
    )
    data = struct.pack("=I", sum(n for _, n in blocks) if count is None else count)
    for first, n in blocks:
        data += struct.pack("=II", n, first) + struct.pack("=f", 1.0) * n
    return {f"{path}.txt": header.encode(), f"{path}.bin": data[:cut] + extra}


def runs_of(mask: list[int]) -> list[tuple[int, int]]:
    """The blocks of a mask as the engine's own writer makes them: runs of voxels without a gap."""
    return [(m.start(), len(m.group())) for m in re.finditer("1+", "".join(map(str, mask)))]


def read(folder: str, name: str) -> array.array:
    """An output map, or an empty one if the engine didn't write it."""
    path = os.path.join(folder, name)
    return case.read_raw(path) if os.path.exists(path) else array.array("f")


def compare(name: str, got: array.array, expected: list[float]) -> list[str]:
    """One fault if a map differs from the expected values."""
    if len(got) != len(expected):
        return [f"{name}: {len(got)} values, expected {len(expected)}"]
    wrong = [i for i, value in enumerate(expected) if not abs(got[i] - value) < 1e-5]
    return [f"{name}: {len(wrong)} wrong voxels, first {wrong[0]}: {got[wrong[0]]}, not {expected[wrong[0]]}"] if wrong else []


def ct_is(mask: list[int] | None = None, name: str = "Densities.raw") -> Check:
    """The density and material maps are those of the CT, with the override in the voxels of the mask."""

    def check(out: str, _: str) -> list[str]:
        inside = mask or [0] * VOXELS
        faults = compare(name, read(out, name), [RHO if m else rho for m, rho in zip(inside, DENSITY, strict=True)])
        if name == "Densities.raw":
            faults += compare("materials", read(out, "Materials_out.raw"), [BONE if m else WATER for m in inside])
        return faults

    return check


def dvh_is(mask: list[int] | None, names: tuple[str, ...] = ("DVH_box.txt",), also: tuple[str, ...] = ()) -> Check:
    """Only these DVHs were written, and each is that of the dose map in the mask, or where there is dose if it is None.

    The files `also` may be there too, and aren't read.
    """

    def check(out: str, _: str) -> list[str]:
        written = tuple(sorted(f for f in os.listdir(out) if f.startswith("DVH_")))
        if written != tuple(sorted(names + also)):
            return [f"DVH files {written}, expected {names + also}"]
        dose = read(out, "Dose.raw")
        inside = [dose[i] for i in range(VOXELS) if (mask[i] if mask else dose[i] > 0)]
        bins = [0] * DVH_BINS
        for value in inside:
            bins[min(int(value * DOSE_SCALE / (DVH_MAX / DVH_BINS)), DVH_BINS - 1)] += 1
        expected, at_least = [], len(inside)
        for n in bins:
            expected.append(100 * at_least / len(inside))
            at_least -= n
        if expected[20] < 1:
            return ["the dose is too low for this test: a wrong DVH would look the same"]
        faults = []
        for name in names:
            got = [float(line.split()[1]) for line in case.read_text(os.path.join(out, name)).splitlines()]
            # 1.5 voxels: a dose on the edge of a bin may be rounded to either side.
            wrong = [k for k in range(DVH_BINS) if len(got) != DVH_BINS or not abs(got[k] - expected[k]) < 150 / len(inside)]
            if wrong:
                faults.append(f"{name}: {len(wrong)} wrong bins of {len(got)}, first {wrong[0]}")
        return faults

    return check


def field_values(moves: bool) -> list[float]:
    """A motion field in mm: in the low half of z, 2, 4 and 6 mm in the three channels; elsewhere 0."""
    return [mm if moves and i < VOXELS // 2 else 0.0 for i in range(VOXELS) for mm in (2.0, 4.0, 6.0)]


def dose_is_moved(out: str, root: str) -> list[str]:
    """The dose is that of the run with a zero field, moved by 1, 2 and 3 voxels where the field is not zero.

    The engine takes the first channel along y and the second along x.
    """
    still, moved = read(os.path.join(root, slug("field: exact, zero"), "out"), "Dose.raw"), read(out, "Dose.raw")
    if len(still) != VOXELS or len(moved) != VOXELS:
        return ["no dose map"]
    faults = compared = 0
    for i in range(VOXELS):
        x, y, z = i % NX, i // NX % NY, i // (NX * NY)
        if x + 2 >= NX or y + 1 >= NY or z + 3 >= NZ:
            continue
        value = still[i + (2 + NX + 3 * NX * NY if i < VOXELS // 2 else 0)]
        faults += abs(moved[i] - value) > 1e-4 * max(still)
        compared += value > 0.01 * max(still)
    if compared < 100:
        return ["too few voxels with dose: the comparison means nothing"]
    return [f"{faults} voxels do not have the moved dose"] if faults else []


def no_dvh_but_a_dose(out: str, _: str) -> list[str]:
    """The run ended with its dose map, and without a DVH."""
    files = os.listdir(out)
    return [] if "Dose.raw" in files and not any(f.startswith("DVH") for f in files) else [f"files written: {files}"]


def dvh_has_no_curve(out: str, _: str) -> list[str]:
    """The run ended with its dose map, and the DVH file of the structure `none` says that it has no voxel."""
    files = {f for f in os.listdir(out) if f.startswith("DVH")}
    if files != {"DVH_none.txt"} or not os.path.exists(os.path.join(out, "Dose.raw")):
        return [f"files written: {os.listdir(out)}"]
    text = case.read_text(os.path.join(out, "DVH_none.txt"))
    wanted = '# not defined: the structure "none" has no voxel\n'
    return [] if text == wanted else [f"DVH_none.txt has {len(text.splitlines())} lines, first: {text[:60]!r}"]


CT = image("CT", HU)
OVERRIDE = f"Override = True\nDensity = {RHO}\nMaterial = {BONE}\n"
DVH = ["Compute_DVH True"]
PHASES = ["4D_Mode True", "Field_type Displacement", "4D_Dose_Accumulation False"]
FIELDS = ["4D_Mode True", "Field_type Displacement", "4D_Dose_Accumulation True"]
LESS, MORE = "has less data than its header", "has more data than its header"
UNREADABLE = 'the structure "./structs/box.mhd" can\'t be read'
SPARSE_UNREADABLE = 'the structure "./structs/box.txt" can\'t be read'
NOTES = {"structs/notes.txt": b"These structures were drawn by hand.\n"}
RED_BLOCKS = runs_of(BOX)


def ct_cases() -> dict[str, Case]:
    """The CT: every element type, exact and at the boundaries of its size."""
    cases = {}
    for kind, code in TYPES.items():
        size = array.array(code).itemsize
        cases[f"CT {kind}: exact"] = Case(image("CT", HU, kind), check=ct_is())
        cases[f"CT {kind}: one value short"] = Case(image("CT", HU, kind, -size), LESS, True)
        cases[f"CT {kind}: one byte short"] = Case(image("CT", HU, kind, -1), LESS, True)
        cases[f"CT {kind}: one byte too long"] = Case(image("CT", HU, kind, 1), MORE, True)
        cases[f"CT {kind}: empty file"] = Case(image("CT", HU, kind, -size * VOXELS), LESS, True)
    cases["CT: 3 channels"] = Case(image("CT", HU * 3, channels=3), "ElementNumberOfChannels must be 1", True)
    cases["CT: 0 channels"] = Case(image("CT", [], channels=0), "ElementNumberOfChannels must be 1", True)
    for name, bad in (("not a number", float("nan")), ("infinite", float("inf"))):
        for kind in ("MET_FLOAT", "MET_DOUBLE"):
            for where, i in (("first", 0), ("last", VOXELS - 1)):
                values = [bad if k == i else hu for k, hu in enumerate(HU)]
                cases[f"CT {kind}: {where} value {name}"] = Case(image("CT", values, kind), f"not a finite number (value {i + 1})", True)
    # 2^63 values: their number of bytes is 0 in 64 bits.
    cases["CT: a size that overflows"] = Case(image("CT", HU, grid=(2097152,) * 3), "the image is too large", True)
    return cases


def motion_cases() -> dict[str, Case]:
    """The phases of a 4DCT and the motion fields."""
    zero, moving = field_values(False), field_values(True)
    inverse = image("Fields/Field_Ref_to_phase1", zero, "MET_FLOAT", channels=3)  # read, but not used in these runs

    def phase(change: int = 0, channels: int = 1) -> Files:
        return CT | inverse | image("Fields/Field_phase1_to_Ref", zero, "MET_FLOAT", channels=3) | image("4DCT/CT_1", HU * channels, change=change, channels=channels)  # fmt: skip

    def motion(values: list, change: int = 0, channels: int = 3) -> Files:
        return CT | inverse | image("4DCT/CT_1", HU) | image("Fields/Field_phase1_to_Ref", values, "MET_FLOAT", change, channels)

    return {
        "phase: exact": Case(phase(), config=PHASES, check=ct_is(name="Densities_0.raw")),
        "phase: one value short": Case(phase(-2), LESS, True, PHASES),
        "phase: one byte too long": Case(phase(1), MORE, True, PHASES),
        "phase: 3 channels": Case(phase(channels=3), "ElementNumberOfChannels must be 1", True, PHASES),
        "field: exact, zero": Case(motion(zero), config=FIELDS),
        "field: exact, moving": Case(motion(moving), config=FIELDS, check=dose_is_moved),
        "field: one value short": Case(motion(moving, -4), LESS, True, FIELDS),
        "field: one byte too long": Case(motion(moving, 1), MORE, True, FIELDS),
        "field: a value that is not a number": Case(motion([*moving[:-1], float("nan")]), "not a finite number", True, FIELDS),
        "field: 1 channel": Case(motion(zero[:VOXELS], channels=1), "ElementNumberOfChannels must be 3", True, FIELDS),
    }


def structure_cases() -> dict[str, Case]:
    """Structures as MHD files."""

    def box(**changes) -> Files:
        return CT | image("structs/box", changes.pop("values", BOX), extra=changes.pop("extra", OVERRIDE), **changes)

    no_raw = {name: data for name, data in box().items() if name != "structs/box.raw"}
    no_last_line = box()
    no_last_line["structs/box.mhd"] = no_last_line["structs/box.mhd"].split(b"ElementDataFile")[0]
    return {
        "structure: exact, override": Case(box(), check=ct_is(BOX)),
        "structure: exact, DVH": Case(box(extra=""), config=DVH, check=dvh_is(BOX)),
        "structure: a text file beside it is skipped": Case(box(extra="") | NOTES, config=DVH, check=dvh_is(BOX)),
        "structure: a hidden macOS file beside it is skipped": Case(
            box(extra="") | {"structs/._box.mhd": b"\0\5\26\7"}, config=DVH, check=dvh_is(BOX)
        ),
        "structure: one value short": Case(box(change=-2), UNREADABLE, True),
        "structure: one byte too long": Case(box(change=1), UNREADABLE, True),
        "structure: 3 channels": Case(box(values=BOX * 3, channels=3), UNREADABLE, True),
        "structure: no raw file": Case(no_raw, UNREADABLE, True),
        "structure: header without its last line": Case(no_last_line, UNREADABLE, True),
        "structure: unreadable, in 4D": Case(no_raw | motion_cases()["field: exact, zero"].files, UNREADABLE, True, FIELDS),
    }


def sparse_cases() -> dict[str, Case]:
    """Structures as sparse files. The first block has 8 values: 4 bytes of count, 4 + 4 of the block's header, 32 of values."""
    first_block = 4 + 8 + 4 * RED_BLOCKS[0][1]

    def cut(at: int) -> Files:
        return CT | sparse("structs/box", RED_BLOCKS, cut=at)

    return {
        "sparse: exact, DVH": Case(CT | sparse("structs/box", RED_BLOCKS), config=DVH, check=dvh_is(BOX)),
        "sparse: no override": Case(CT | sparse("structs/box", RED_BLOCKS), check=ct_is()),
        "sparse: with the last voxel": Case(CT | sparse("structs/box", runs_of(BOX_AND_LAST)), config=DVH, check=dvh_is(BOX_AND_LAST)),
        "sparse: without voxels": Case(CT | sparse("structs/box", []), check=ct_is()),
        "sparse: empty file": Case(cut(0), SPARSE_UNREADABLE, True),
        "sparse: cut in the number of values": Case(cut(2), SPARSE_UNREADABLE, True),
        "sparse: cut before a block's size": Case(cut(4), SPARSE_UNREADABLE, True),
        "sparse: cut before a block's first voxel": Case(cut(8), SPARSE_UNREADABLE, True),
        "sparse: cut in a block's values": Case(cut(first_block - 4), SPARSE_UNREADABLE, True),
        "sparse: cut after the first block": Case(cut(first_block), SPARSE_UNREADABLE, True),
        # The engine must not wait forever for values that never come.
        "sparse: cut after a block without values": Case(CT | sparse("structs/box", [(5, 0)], count=8), SPARSE_UNREADABLE, True),
        "sparse: too long": Case(CT | sparse("structs/box", RED_BLOCKS, extra=b"\0"), SPARSE_UNREADABLE, True),
        "sparse: more values than it says": Case(CT | sparse("structs/box", RED_BLOCKS, count=9), SPARSE_UNREADABLE, True),
        "sparse: one voxel past the last": Case(CT | sparse("structs/box", [(VOXELS - 1, 2)]), "Exceeds the maximum index", True),
        "sparse: a sum that overflows": Case(CT | sparse("structs/box", [(2**32 - 1, 1)]), "Exceeds the maximum index", True),
    }  # fmt: skip


def grid_cases() -> dict[str, Case]:
    """Structures on another grid than the image they are used with, and a DVH without structures."""
    half, swapped = (NX, NY, NZ // 2), (NX, NZ, NY)  # `swapped` has as many voxels as the CT

    def box(extra: str = "", **changes) -> Files:
        grid = changes.get("grid", GRID)
        return CT | image("structs/box", BOX[: grid[0] * grid[1] * grid[2]], extra=extra, **changes)

    # The third value is followed by the end of the line: that was refused (issue #206).
    scoring = ["Independent_scoring_grid True", f"Scoring_grid_size {NX} {NY} {NZ // 2}", "Scoring_voxel_spacing 0.2 0.2 0.2"]
    on_ct, on_scoring = "voxels, but the CT has", "voxels, but the scoring grid has"
    warning, no_structure = "Warning: the structure", "no structure was found"
    one_phase = motion_cases()["phase: exact"].files
    return {
        "grid: override on half of the CT": Case(box(OVERRIDE, grid=half), on_ct, True),
        "grid: override, same number of voxels": Case(box(OVERRIDE, grid=swapped), on_ct, True),
        "grid: DVH on half of the CT": Case(box(grid=half), on_ct, True, DVH),
        "grid: DVH, same number of voxels": Case(box(grid=swapped), on_ct, True, DVH),
        "grid: DVH in 4D": Case(one_phase | box(grid=half), on_ct, True, DVH + PHASES),
        "grid: structure not used": Case(box(grid=half), check=ct_is()),
        "grid: DVH, separate scoring grid": Case(box(), on_scoring, True, DVH + scoring),
        "grid: DVH, structure on the scoring grid": Case(box(grid=half), "The computation of DVH is not compatible", True, DVH + scoring),
        "grid: origin 1.5 % of a voxel away": Case(box(OVERRIDE, offset=0.03), warning, check=ct_is(BOX)),
        "grid: origin 0.5 % of a voxel away": Case(box(OVERRIDE, offset=0.01), check=ct_is(BOX)),
        "grid: spacing 1.5 % larger, DVH": Case(box(spacing=2.03), warning, config=DVH, check=dvh_is(BOX)),
        "grid: spacing 0.5 % larger, DVH": Case(box(spacing=2.01), config=DVH, check=dvh_is(BOX)),
        "DVH: no folder of structures": Case(CT, no_structure, config=DVH, check=no_dvh_but_a_dose),
        "DVH: only a text file": Case(CT | NOTES, no_structure, config=DVH, check=no_dvh_but_a_dose),
    }  # fmt: skip


def big_endian(path: str, values: list, tag: str) -> Files:
    """An image whose data really are big-endian, and whose header says so with `tag`."""
    files = image(path, values, extra=f"{tag} = True\n")
    data = array.array(TYPES["MET_SHORT"])
    data.frombytes(files[f"{path}.raw"])
    data.byteswap()
    return files | {f"{path}.raw": data.tobytes()}


def header_cases() -> dict[str, Case]:
    """Issue #212: big-endian data, long structure names, sparse headers that are cut off, and structures without voxels.

    The cases marked "control" are valid input beside a fault: they pass before and after the fix.
    """
    big, cut_off, no_voxel = "big-endian", SPARSE_UNREADABLE, "has no voxel"
    not_an_image = "has no line of an image header"
    cases = {}

    for tag in ("ElementByteOrderMSB", "BinaryDataByteOrderMSB"):
        cases[f"byte order: CT, {tag} True"] = Case(big_endian("CT", HU, tag), big, True)
        cases[f"byte order: structure, {tag} True"] = Case(CT | big_endian("structs/box", BOX, tag), big, True, DVH)
    both_false = "ElementByteOrderMSB = False\nBinaryDataByteOrderMSB = False\n"
    cases["byte order: both tags False (control)"] = Case(image("CT", HU, extra=both_false), check=ct_is())

    # The name of a structure is its file name without the extension. The whole file name was copied into 50 bytes
    # before the extension was cut off, so the longest name that fitted had 45 characters: 49 with ".mhd".
    for length, note in ((45, " (control)"), (46, ""), (200, "")):
        name = "s" * length
        files = CT | image(f"structs/{name}", BOX)
        cases[f"name: {length} characters{note}"] = Case(files, config=DVH, check=dvh_is(BOX, (f"DVH_{name}.txt",)))

    def cut(keep: Callable[[bytes], bytes]) -> Files:
        files = CT | sparse("structs/box", RED_BLOCKS)
        return files | {"structs/box.txt": keep(files["structs/box.txt"])}

    cuts = {
        "before BinaryFile": lambda h: h.split(b"BinaryFile")[0],
        "inside the BinaryFile tag": lambda h: h.split(b"BinaryFile")[0] + b"Binary",
        "after the BinaryFile tag": lambda h: h.split(b"BinaryFile")[0] + b"BinaryFile = ",
        "after the PlanName tag": lambda h: h.split(b"PlanName")[0] + b"PlanName =",
        "after its first line": lambda h: h.split(b"\n")[0] + b"\n",
        "after the first line that the engine writes": lambda _: b"# MCsquare sparse matrix format\n",
    }
    for where, keep in cuts.items():
        cases[f"sparse header: cut {where}"] = Case(cut(keep), cut_off, True, DVH)
    # Nothing is left to tell this header from a file of notes: the engine must at least say that it skips it.
    cases["sparse header: empty"] = Case(cut(lambda _: b""), not_an_image, config=DVH, check=no_dvh_but_a_dose)
    cases["notes: skipped with a warning"] = Case(CT | image("structs/box", BOX) | NOTES, not_an_image, config=DVH, check=dvh_is(BOX))

    nothing = image("structs/none", [0] * VOXELS)
    cases["no voxel: MHD structure, DVH"] = Case(CT | nothing, no_voxel, config=DVH, check=dvh_has_no_curve)
    cases["no voxel: sparse structure, DVH"] = Case(CT | sparse("structs/none", []), no_voxel, config=DVH, check=dvh_has_no_curve)
    cases["no voxel: beside a structure with voxels"] = Case(
        CT | nothing | image("structs/box", BOX), no_voxel, config=DVH, check=dvh_is(BOX, also=("DVH_none.txt",))
    )
    # A folder lists its files in an order that depends on the disk. One of these two cases has the empty structure first.
    cases["no voxel: beside a structure with voxels, names swapped"] = Case(
        CT | image("structs/box", [0] * VOXELS) | image("structs/none", BOX), no_voxel, config=DVH, check=dvh_is(BOX, ("DVH_none.txt",), ("DVH_box.txt",))
    )
    # The curve of an earlier run in the same folder, when the structure had voxels, must not stay beside the new dose.
    earlier = {"out/DVH_none.txt": "".join(f"{(i + 1) / 40.96:f}\t96.796875\n" for i in range(DVH_BINS)).encode()}
    cases["no voxel: the DVH of an earlier run is replaced"] = Case(
        CT | nothing | earlier, no_voxel, config=DVH, check=dvh_has_no_curve
    )
    cases["no voxel: override"] = Case(
        CT | image("structs/none", [0] * VOXELS, extra=OVERRIDE), 'the structure "none" has a density override, but no voxel', True
    )

    # Issue #223: a tag without a value crashed the engine, and a long plan name was written past its buffer.
    def without_value(path: str, tag: str, extra: str = "") -> Files:
        files = image(path, HU if path == "CT" else BOX, extra=extra)
        lines = files[f"{path}.mhd"].decode().splitlines()
        assert sum(line.startswith(f"{tag} =") for line in lines) == 1
        lines = [f"{tag} =" if line.startswith(f"{tag} =") else line for line in lines]
        return files | {f"{path}.mhd": ("\n".join(lines) + "\n").encode()}

    cases["no value: ElementType of the CT"] = Case(without_value("CT", "ElementType"), '"" is not a valid value for ElementType', True)
    cases["no value: Override of a structure"] = Case(
        CT | without_value("structs/box", "Override", OVERRIDE), '"" is not a valid value for Override', True
    )
    long_plan = CT | sparse("structs/box", RED_BLOCKS)
    header = re.sub(rb"PlanName = .*", b"PlanName = " + b"p" * 400, long_plan["structs/box.txt"])
    assert len(header) > len(long_plan["structs/box.txt"]) + 300
    cases["sparse header: a plan name of 400 characters"] = Case(long_plan | {"structs/box.txt": header}, config=DVH, check=dvh_is(BOX))

    # Settings with three values, each ended by the end of its line: unsigned integers, unsigned reals and reals.
    three = ["Independent_scoring_grid True", f"Scoring_grid_size {NX} {NY} {NZ // 2}", "Scoring_voxel_spacing 0.2 0.2 0.2", "Scoring_origin 0.1 0.1 0.1"]  # fmt: skip
    cases["config: three values end the line (control)"] = Case(CT, config=three)
    return cases


def slug(name: str) -> str:
    """The folder of a case."""
    return re.sub(r"\W+", "_", name)


def run(binary: str, root: str, name: str, test: Case) -> list[str]:
    """Runs one case in its own folder, and returns its faults."""
    folder = os.path.join(root, slug(name))
    out = os.path.join(folder, "out")
    os.makedirs(out)
    config = [
        "Num_Threads 1", "RNG_Seed 7", "Num_Primaries 500", "CT_File CT.mhd", f"Output_Directory {out}",
        f"HU_Density_Conversion_File {root}/density.txt", f"HU_Material_Conversion_File {root}/material.txt",
        f"BDL_Machine_Parameter_File {os.getcwd()}/BDL/BDL_default_DN.txt", f"BDL_Plan_File {root}/plan.txt",
        "Compute_stat_uncertainty False", "Simulate_Nuclear_Interactions False",
        "Dose_MHD_Output True", "Dose_Sparse_Output True", "Densities_Output True", "Materials_Output True", *test.config,
    ]  # fmt: skip
    for path, data in (test.files | {"config.txt": ("\n".join(config) + "\n").encode()}).items():
        os.makedirs(os.path.dirname(os.path.join(folder, path)), exist_ok=True)
        with open(os.path.join(folder, path), "wb") as f:
            f.write(data)
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(os.getcwd(), "Materials"))
    env |= {"MallocPreScribble": "1", "MALLOC_PERTURB_": "85"}  # macOS, Linux: new memory is never zero, so an unset value shows
    try:
        r = subprocess.run([binary, "config.txt"], cwd=folder, env=env, capture_output=True, text=True, check=False, timeout=120)
    except subprocess.TimeoutExpired:
        return ["the engine did not end within 120 s"]
    text = r.stdout + r.stderr
    # A refusal and a sanitizer report can both end with 1, so the exit code can't tell them apart.
    faults = [line[:200] for line in text.splitlines() if "Sanitizer" in line or "runtime error:" in line][:2]
    if r.returncode != int(test.refused):
        faults.append(f"exit code {r.returncode}, expected {int(test.refused)}")
    if test.message not in text:
        faults.append(f"not printed: {test.message}")
    if test.refused:
        if "Initialization time" in text or os.listdir(out):
            faults.append("the simulation was started")
    else:
        faults += [f"printed: {line.strip()[:200]}" for line in text.splitlines() if "Error" in line]
        if not test.message and "Warning: the structure" in text:
            faults.append("a warning about the structure")
        if test.check and r.returncode == 0:
            faults += test.check(out, root)
    return faults


def main(binary: str) -> int:
    """Runs every case and prints one line for each."""
    cases = ct_cases() | motion_cases() | structure_cases() | sparse_cases() | grid_cases() | header_cases()
    with tempfile.TemporaryDirectory(prefix="mcsq_image_files.") as root:
        case.make(root, os.getcwd(), 500, 7)
        plan = case.read_text(os.path.join(root, "plan.txt"))
        old = "0.000000 0.000000 1.000000\n"
        assert plan.count(old) == 1
        tables = {
            "plan.txt": plan.replace(old, f"0.0 0.0 {SPOT_MU}\n"),
            "density.txt": "-100 0.9\n100 1.1\n",
            "material.txt": f"-100 {WATER}\n",
        }
        for name, text in tables.items():
            with open(os.path.join(root, name), "w") as f:
                f.write(text)
        # What the engine's own writer makes must be read back: the sparse dose of the first run, as a structure.
        first = next(iter(cases))
        written = os.path.join(root, slug(first), "out", "Sparse_Dose")
        failures = 0
        for name in [*cases, "sparse: written by the engine"]:
            if name not in cases:
                files = {}
                for end in (".txt", ".bin"):
                    if os.path.exists(written + end):
                        with open(written + end, "rb") as f:
                            files["structs/Sparse_Dose" + end] = f.read()
                cases[name] = Case(CT | files, config=DVH, check=dvh_is(None, ("DVH_Sparse_Dose.txt",)))
            faults = run(binary, root, name, cases[name])
            print(f"{'FAIL' if faults else 'ok'}: {name}")
            print("".join(f"    {fault}\n" for fault in faults[:4]), end="", flush=True)
            failures += bool(faults)
    print(f"{failures} of {len(cases)} cases failed" if failures else f"PASS: image files, {len(cases)} cases")
    return 1 if failures else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1])))
