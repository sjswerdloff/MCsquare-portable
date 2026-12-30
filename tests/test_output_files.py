"""Regression test for issue #223: a result that can't be written ends the run with an error.

    test_output_files.py BINARY     Run it from the repository root. Exit 0: pass. Standard library only.

A file that couldn't be opened crashed the run, or was reported with exit code 0 (a DVH). A file that couldn't be written
to its end, as on a full disk, gave no message and exit code 0. Either way a short map, or the one of an earlier run, could be
taken for the result. Merging the files of the beamlets on a full disk never ended.

Two ways to make a file fail, for any user and on any system that runs this:
- `blocked`: a folder has the file's name, so it can't be opened.
- `full`: files of this run can't grow past a number of bytes (RLIMIT_FSIZE), so that opening one works and writing doesn't.

Each case must name the file, end with exit code 1 and a last line that says so, and still write its other results.

The images, tables and plan are those of test_image_files.py. Each run works in a new folder in
test_engine_memory_modes_output/ and deletes nothing.
"""

import os
import sys
import tempfile
from collections.abc import Callable
from dataclasses import dataclass, field

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import resource
import signal
import struct
import subprocess

import test_image_files as images
import test_let_phases as case

LAST = "output file(s) could not be written"
RAW = 4 * images.VOXELS  # bytes in a map
BEAMLETS_FULL = 80000  # more than one beamlet (51 and 55 kB) and less than both
EVERYTHING = [
    f"{what}_{how}_Output True" for what in ("Dose", "Energy", "LET") for how in ("ASCII", "MHD", "Sparse")
] + ["LET_Weight_MHD_Output True", "Compute_DVH True", "Densities_Output True", "Materials_Output True"]  # fmt: skip
ONLY_DOSE = ["Dose_MHD_Output True"]
IN_ONE_FILE = ["Beamlet_Mode True", "Beamlet_Parallelization False", "Dose_Sparse_Output True"]
PLAN_NAMES = ["Prostate", "Prostate boost", "a=b", "#1", "p" * 400]
SCENARIOS = ["Robustness_Mode True", "Scenario_selection ReducedSet", "Simulate_nominal_plan True", "Systematic_Range_Error 3.0"]
FILES = [
    "Dose.dat", "Dose.raw", "Dose.mhd", "Sparse_Dose.txt", "Sparse_Dose.bin", "Energy.dat", "Energy.raw", "Sparse_Energy.bin",
    "LET.dat", "LET.raw", "Sparse_LET.bin", "LET_Weight.raw", "DVH_box.txt",
]  # fmt: skip


@dataclass
class Case:
    """One run. `bad` is the file that can't be written, or "" if all can."""

    bad: str
    config: list[str]
    full: int = 0  # no file may grow past this number of bytes
    simulated: bool = True
    there: list[str] = field(default_factory=list)  # files that must be written all the same, whole
    check: Callable[[str], list[str]] | None = None
    plan: str = "plan.txt"
    structure: str = "box"
    says: str = ""  # must be printed
    also_named: str = ""  # another file that an error must name
    full_after: str = ""  # `full` is one byte less than the merged dose of this case, which runs before


def size_is(name: str, size: int) -> Callable[[str], list[str]]:
    """The file has this number of bytes: the case is about a file that was opened and is too short."""

    def check(out: str) -> list[str]:
        got = os.path.getsize(os.path.join(out, name))
        return [] if got == size else [f"{name} has {got} bytes, expected {size}: the case tests nothing"]

    return check


def no_header(name: str, size: int) -> Callable[[str], list[str]]:
    """The data were cut short at `size`, and no new header says that they are there."""

    def check(out: str) -> list[str]:
        header = name.replace(".raw", ".mhd")
        return size_is(name, size)(out) + ([f"{header} was written"] if os.path.exists(os.path.join(out, header)) else [])

    return check


def not_merged(out: str) -> list[str]:
    """There is no merged dose, and the beamlets are still there."""
    there = [f for f in ("Sparse_Dose.txt", "Sparse_Dose.bin") if os.path.exists(os.path.join(out, f))]
    return beamlets_kept(out) + ([f"merged although a beamlet is missing: {there}"] if there else [])


def both_beamlets(out: str) -> list[str]:
    """The sparse dose holds two beamlets, which can be read to the end of the file."""
    with open(os.path.join(out, "Sparse_Dose.bin"), "rb") as f:
        data = f.read()
    at, beamlets = 0, 0
    while at < len(data):  # each: number of voxels, field, control point, x, y, then blocks of (count, first voxel, values)
        voxels = struct.unpack_from("<I", data, at)[0]
        at += 20
        beamlets += 1
        while voxels > 0:
            count = struct.unpack_from("<I", data, at)[0]
            at += 8 + 4 * count
            voxels -= count
    return [] if beamlets == 2 and at == len(data) else [f"{beamlets} beamlets in {len(data)} bytes, read to byte {at}"]


def no_data(out: str) -> list[str]:
    """No data were written without their header."""
    return ["data without a header"] if os.path.exists(os.path.join(out, "Sparse_Dose.bin")) else []


def beamlet_files(out: str) -> list[str]:
    """The binary files in the temporary folders of the beamlets."""
    return [f for _, _, files in os.walk(os.path.join(out, "tmp")) for f in files if f.endswith(".bin")]


def beamlets_kept(out: str) -> list[str]:
    """The beamlets that were not merged are still there."""
    return [] if beamlet_files(out) else ["the only copy of the beamlets was deleted"]


def merged(name: str) -> Callable[[str], list[str]]:
    """The sparse image of the beamlets is in the output folder, and the temporary folders are gone."""

    def check(out: str) -> list[str]:
        faults = [f"{name}{end} is missing" for end in (".txt", ".bin") if not os.path.isfile(os.path.join(out, name + end))]
        return faults + (["the temporary files are still there"] if beamlet_files(out) else [])

    return check


def cases() -> dict[str, Case]:
    """Every case."""
    tests = {"nothing fails (control)": Case("", EVERYTHING, there=FILES)}
    for name in FILES:
        same = {name, name.replace(".raw", ".mhd").replace(".mhd", ".raw"), name.replace(".txt", ".bin")}
        tests[f"blocked: {name}"] = Case(name, EVERYTHING, there=[f for f in FILES if f not in same and f != "Dose.mhd"])
    # The maps of the CT come before the simulation, which is then not started.
    tests["blocked: Densities.raw"] = Case("Densities.raw", EVERYTHING, simulated=False)
    tests["blocked: Materials_out.raw"] = Case("Materials_out.raw", EVERYTHING, simulated=False)
    tests["blocked: Robustness_scenarios.txt"] = Case("Robustness_scenarios.txt", ONLY_DOSE + SCENARIOS, there=["Dose_Nominal.raw"])
    tests["blocked: the dose of one scenario"] = Case("Dose_Nominal.raw", ONLY_DOSE + SCENARIOS, there=["Robustness_scenarios.txt"])

    tests["full: Dose.raw"] = Case("Dose.raw", ONLY_DOSE, RAW - 100, check=no_header("Dose.raw", RAW - 100))
    tests["full: Dose.raw, last byte"] = Case("Dose.raw", ONLY_DOSE, RAW - 1, check=no_header("Dose.raw", RAW - 1))
    tests["full: just enough (control)"] = Case("", ONLY_DOSE, RAW, there=["Dose.raw", "Dose.mhd"])
    tests["full: Dose.dat"] = Case("Dose.dat", ["Dose_ASCII_Output True"], 20000, check=size_is("Dose.dat", 20000))
    tests["full: DVH_box.txt"] = Case("DVH_box.txt", ["Compute_DVH True"], 20000, check=size_is("DVH_box.txt", 20000))
    tests["full: Sparse_Dose.bin"] = Case("Sparse_Dose.bin", ["Dose_Sparse_Output True"], 2000, check=size_is("Sparse_Dose.bin", 2000))

    # 250 characters is a valid file name, but "DVH_" + name + ".txt" is longer than the 255 that a system allows.
    long = "s" * 250
    tests["a structure name too long for its DVH file"] = Case(
        f"DVH_{long}.txt", ["Compute_DVH True", *ONLY_DOSE], there=["Dose.raw"], structure=long
    )

    # The name of a plan is only a label. Past 99 characters it was written over the numbers after it.
    tests["a plan name of 400 characters"] = Case("", EVERYTHING, there=FILES, plan="plan_long_name.txt")

    # Two beamlets, each in a temporary folder until they are merged. A plan of one spot has nothing to merge.
    def beamlets(bad: str, what: str, check: Callable[[str], list[str]] | None = None, full: int = 0) -> Case:
        return Case(bad, ["Beamlet_Mode True", "Beamlet_Parallelization True", f"{what}_Sparse_Output True"], full, check=check, plan="plan_beamlets.txt")

    tests["beamlets: merged (control)"] = beamlets("", "Dose", merged("Sparse_Dose"))
    tests["beamlets, blocked: Sparse_Dose.bin"] = beamlets("Sparse_Dose.bin", "Dose", beamlets_kept)
    tests["beamlets, blocked: Sparse_Dose.txt"] = beamlets("Sparse_Dose.txt", "Dose")
    # One beamlet can't be written. Merged without it, or cut short, the file looks whole and its doses are wrong.
    first = beamlets("tmp/Beamlet_1/Sparse_Dose.txt", "Dose", not_merged)
    first.also_named = "Sparse_Dose.txt"
    tests["beamlets, blocked: the first beamlet"] = first
    # Each beamlet fits, and the two together don't. This never ended.
    tests["beamlets, full: Sparse_Dose.bin"] = beamlets("Sparse_Dose.bin", "Dose", beamlets_kept, BEAMLETS_FULL)
    # One byte is missing. It is still in memory when the last beamlet is copied, and must be on the disk before that is deleted.
    last_byte = beamlets("Sparse_Dose.bin", "Dose", beamlets_kept)
    last_byte.full_after = "beamlets: merged (control)"
    tests["beamlets, full: Sparse_Dose.bin, last byte"] = last_byte
    # Without Beamlet_Parallelization the beamlets are added to one file. The name of the plan must not matter (issue #227).
    for number, plan_name in enumerate(PLAN_NAMES):
        tests[f"beamlets in one file: plan name {plan_name[:20]!r}, {len(plan_name)} characters"] = Case(
            "", IN_ONE_FILE, there=["Sparse_Dose.txt"], check=both_beamlets, plan=f"plan_name_{number}.txt"
        )
    # The second beamlet doesn't fit, or the file can't be opened. No beamlet is tried after one that failed: one error, not two.
    tests["beamlets in one file, full: Sparse_Dose.bin"] = Case(
        "Sparse_Dose.bin", IN_ONE_FILE, BEAMLETS_FULL, check=size_is("Sparse_Dose.bin", BEAMLETS_FULL), plan="plan_beamlets.txt"
    )
    tests["beamlets in one file, blocked: Sparse_Dose.txt"] = Case(
        "Sparse_Dose.txt", IN_ONE_FILE, check=no_data, plan="plan_beamlets.txt", says="Error: 1 output file(s)"
    )
    # With only the LET, the beamlets were never merged: they were left in the temporary folders, without a message.
    tests["beamlets: only the sparse LET"] = beamlets("", "LET", merged("Sparse_LET"))
    return tests


def limit(size: int) -> Callable[[], None] | None:
    """For the new process: files can't grow past `size`, and a write that would is an error, not a signal."""

    def apply() -> None:
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (size, size))

    return apply if size else None


def run(binary: str, root: str, name: str, test: Case) -> list[str]:
    """Runs one case in its own folder, and returns its faults."""
    if test.full_after:
        test.full = os.path.getsize(os.path.join(root, images.slug(test.full_after), "out", "Sparse_Dose.bin")) - 1
    folder = os.path.join(root, images.slug(name))
    out = os.path.join(folder, "out")
    os.makedirs(out)
    if test.bad and not test.full and len(test.bad) <= 255:  # a longer name can't be opened, or blocked
        os.makedirs(os.path.join(out, test.bad))
    config = [
        "Num_Threads 1", "RNG_Seed 7", "Num_Primaries 500", "CT_File CT.mhd", f"Output_Directory {out}",
        f"HU_Density_Conversion_File {root}/density.txt", f"HU_Material_Conversion_File {root}/material.txt",
        f"BDL_Machine_Parameter_File {os.getcwd()}/BDL/BDL_default_DN.txt", f"BDL_Plan_File {root}/{test.plan}",
        "Compute_stat_uncertainty False", "Simulate_Nuclear_Interactions False", "Dose_MHD_Output False", *test.config,
    ]  # fmt: skip
    files = images.CT | images.image(f"structs/{test.structure}", images.BOX) | {"config.txt": ("\n".join(config) + "\n").encode()}
    for path, data in files.items():
        os.makedirs(os.path.dirname(os.path.join(folder, path)), exist_ok=True)
        with open(os.path.join(folder, path), "wb") as f:
            f.write(data)
    env = dict(os.environ, MCsquare_Materials_Dir=os.path.join(os.getcwd(), "Materials"))
    try:
        r = subprocess.run(
            [binary, "config.txt"], cwd=folder, env=env, capture_output=True, text=True, check=False, timeout=300, preexec_fn=limit(test.full)
        )
    except subprocess.TimeoutExpired:
        return ["the engine did not end within 120 s"]
    text = r.stdout + r.stderr
    faults = [line[:200] for line in text.splitlines() if "Sanitizer" in line or "runtime error:" in line][:2]
    if r.returncode != int(bool(test.bad)):
        faults.append(f"exit code {r.returncode}, expected {int(bool(test.bad))}")
    if test.bad and not any("unable to write" in line and f"/{test.bad}\"" in line for line in text.splitlines()):
        faults.append(f"no error names {test.bad}")
    if test.says not in text:
        faults.append(f"not printed: {test.says}")
    if test.also_named and f'/out/{test.also_named}"' not in text:
        faults.append(f"no error names {test.also_named} in the output folder")
    if (LAST in text) != bool(test.bad):
        faults.append("the last line does not say that a file failed" if test.bad else "a file failed")
    if ("MC computation time" in text) != test.simulated:
        faults.append(f"simulated: {not test.simulated}")
    for name_there in test.there:
        path = os.path.join(out, name_there)
        if not os.path.isfile(path) or os.path.getsize(path) == 0:
            faults.append(f"{name_there} was not written")
        elif name_there.endswith(".raw") and os.path.getsize(path) != RAW:
            faults.append(f"{name_there} has {os.path.getsize(path)} bytes, expected {RAW}")
    return faults + (test.check(out) if test.check else [])


def main(binary: str) -> int:
    """Runs every case and prints one line for each."""
    os.makedirs("test_engine_memory_modes_output", exist_ok=True)
    root = os.path.abspath(tempfile.mkdtemp(prefix="output_files_", dir="test_engine_memory_modes_output"))
    case.make(root, os.getcwd(), 500, 7)
    plan = case.read_text(os.path.join(root, "plan.txt"))
    old = "0.000000 0.000000 1.000000\n"
    assert plan.count(old) == 1
    tables = {
        "plan.txt": plan.replace(old, f"0.0 0.0 {images.SPOT_MU}\n"),
        "plan_beamlets.txt": plan.replace("Spots\n1\n", "Spots\n2\n").replace(
            old, f"0.0 0.0 {images.SPOT_MU / 2}\n5.0 0.0 {images.SPOT_MU / 2}\n"
        ),
        "plan_long_name.txt": plan.replace(old, f"0.0 0.0 {images.SPOT_MU}\n").replace("#PlanName\n", "#PlanName\n" + "p" * 400, 1),
        "density.txt": "-100 0.9\n100 1.1\n",
        "material.txt": f"-100 {images.WATER}\n",
    }
    two = tables["plan_beamlets.txt"]
    head, _, rest = two.partition("#PlanName\n")
    tables |= {f"plan_name_{n}.txt": f"{head}#PlanName\n{name}\n{rest.split(chr(10), 1)[1]}" for n, name in enumerate(PLAN_NAMES)}
    for name, text in tables.items():
        with open(os.path.join(root, name), "w") as f:
            f.write(text)
    tests = cases()
    failures = 0
    for name, test in tests.items():
        faults = run(binary, root, name, test)
        print(f"{'FAIL' if faults else 'ok'}: {name}")
        print("".join(f"    {fault}\n" for fault in faults[:5]), end="", flush=True)
        failures += bool(faults)
    print(f"the files of this run are in {root}")
    print(f"{failures} of {len(tests)} cases failed" if failures else f"PASS: output files, {len(tests)} cases")
    return 1 if failures else 0


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1])))
