"""Regression test for issue #211: a density override with an imported 4DCT is refused, not dropped without a word.

    test_overrides_4d.py BINARY     Run it from the repository root. Exit 0: pass. Standard library only.

A structure with `Override = True` replaces the density and the material of the CT inside its mask. The engine does that
where it reads the image in CT_File, and nowhere else. The phases in ./4DCT are read by other code, which never did it: the
dose was calculated on the unchanged phases, and the run ended with exit code 0.

A mask is drawn on one image. The engine is not told which one, and the anatomy moves between the phases, so it can't
apply the mask to the phases either. It must refuse the combination before the simulation, with a message that names
the structure. That holds for every way that reads ./4DCT: with or without accumulation, and with Create_Ref_from_4DCT.

What must still run: 3D with an override (the control: the same structure file does change the CT there), an imported
4DCT with structures that have no override, and phases made from the image in CT_File (Create_4DCT_from_Ref), where the
override is in the image that is deformed. For that last case only the density of the phase is checked, with a field of
zero: the material of every voxel of a made phase comes from its density, with or without an override.

The images, tables and the runner are those of test_image_files.py. Each run of this script works in a new folder in
test_engine_memory_modes_output/ and deletes nothing.
"""

import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_image_files as images
import test_let_phases as case

Case, Files = images.Case, images.Files
BOX, VOXELS = images.BOX, images.VOXELS
REFUSED = "has a density override, and the 4DCT is imported"
FROM_PHASES, FROM_REFERENCE = "Create_Ref_from_4DCT True", "Create_4DCT_from_Ref True"


def structure(name: str, override: bool) -> Files:
    """The box as the structure `name`, with or without an override."""
    return images.image(f"structs/{name}", BOX, extra=images.OVERRIDE if override else "")


def cases() -> dict[str, Case]:
    """Every case: one phase and its two fields, which are zero, with the structures of the case."""
    zero = images.field_values(False)
    motion = (
        images.CT
        | images.image("4DCT/CT_1", images.HU)
        | images.image("Fields/Field_phase1_to_Ref", zero, "MET_FLOAT", channels=3)
        | images.image("Fields/Field_Ref_to_phase1", zero, "MET_FLOAT", channels=3)
    )
    box = structure("box", True)
    named = 'the structure "{}" ' + REFUSED
    phase_is_ct = images.ct_is(name="Densities_0.raw")
    return {
        "3D: the override is applied": Case(images.CT | box, check=images.ct_is(BOX)),
        "phases imported, override": Case(motion | box, named.format("box"), True, images.PHASES),
        "phases imported, accumulation, override": Case(motion | box, named.format("box"), True, images.FIELDS),
        "reference from the phases, override": Case(motion | box, named.format("box"), True, [*images.PHASES, FROM_PHASES]),
        "reference from the phases, accumulation, override": Case(
            motion | box, named.format("box"), True, [*images.FIELDS, FROM_PHASES]
        ),
        "reference from the phases, new phases from it, override": Case(
            motion | box, named.format("box"), True, [*images.PHASES, FROM_PHASES, FROM_REFERENCE]
        ),
        # The engine reads the structures in the order of the folder, which is not that of their names.
        "phases imported, override in the first of two names": Case(
            motion | structure("a", True) | structure("b", False), named.format("a"), True, images.PHASES
        ),
        "phases imported, override in the second of two names": Case(
            motion | structure("a", False) | structure("b", True), named.format("b"), True, images.PHASES
        ),
        "phases imported, structure without override": Case(
            motion | structure("box", False), config=images.PHASES, check=phase_is_ct
        ),
        "phases imported, sparse structure": Case(
            motion | images.sparse("structs/box", images.RED_BLOCKS), config=images.PHASES, check=phase_is_ct
        ),
        "phases imported, no structure": Case(motion, config=images.PHASES, check=phase_is_ct),
        "phases from the reference image, override: its density is in the phase": Case(
            motion | box, config=[*images.PHASES, FROM_REFERENCE], check=images.ct_is(BOX, name="Densities_0.raw")
        ),
    }


def dropped(out: str) -> list[str]:
    """What a run that was not refused did with the override: one line, if it wrote the density of its first phase."""
    path = os.path.join(out, "Densities_0.raw")
    if not os.path.exists(path):
        return []
    density = case.read_raw(path)
    inside = [density[i] for i in range(VOXELS) if BOX[i]]
    done = sum(abs(rho - images.RHO) < 1e-5 for rho in inside)
    return [f"the phase the dose was calculated on has the override in {done} of {len(inside)} voxels of the structure"]


def main(binary: str) -> int:
    """Runs every case and prints one line for each."""
    os.makedirs("test_engine_memory_modes_output", exist_ok=True)
    root = os.path.abspath(tempfile.mkdtemp(prefix="overrides_4d_", dir="test_engine_memory_modes_output"))
    case.make(root, os.getcwd(), 500, 7)
    plan = case.read_text(os.path.join(root, "plan.txt"))
    old = "0.000000 0.000000 1.000000\n"
    assert plan.count(old) == 1
    tables = {
        "plan.txt": plan.replace(old, f"0.0 0.0 {images.SPOT_MU}\n"),
        "density.txt": "-100 0.9\n100 1.1\n",
        "material.txt": f"-100 {images.WATER}\n",
    }
    for name, text in tables.items():
        with open(os.path.join(root, name), "w") as f:
            f.write(text)
    tests = cases()
    failures = 0
    for name, test in tests.items():
        faults = images.run(binary, root, name, test)
        if faults and test.refused:
            faults = dropped(os.path.join(root, images.slug(name), "out")) + faults
        print(f"{'FAIL' if faults else 'ok'}: {name}")
        print("".join(f"    {fault}\n" for fault in faults[:5]), end="", flush=True)
        failures += bool(faults)
    print(f"the files of this run are in {root}")
    print(f"{failures} of {len(tests)} cases failed" if failures else f"PASS: overrides in 4D, {len(tests)} cases")
    return 1 if failures else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1])))
