"""Nuclear data and beam model files that are damaged or cut short must end the run (issue #193).

    python3 tests/test_damaged_data.py ENGINE

Run it from the repository root. Each case changes one shipped file, and the engine must refuse it with an error that says what is
wrong. Before, many of these runs ended with exit code 0 and another dose. The controls must run: every shipped beam model, all
nuclear data, files with Windows line ends (the same dose, byte for byte) and a beam model in the old format.
Nothing is deleted: the files of a run stay in a new folder in test_engine_memory_modes_output/.
"""

import os
import re
import subprocess
import sys
import tempfile
from collections.abc import Callable

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_let_phases as phantom

BEAM_MODEL = "BDL/BDL_default_DN_RangeShifter.txt"
ELASTIC = "Materials/oxygen/ICRU_Nuclear_elastic.dat"
INELASTIC = "Materials/oxygen/ICRU_Nuclear_inelastic.dat"
GAMMAS = "Materials/oxygen/ICRU_PromptGamma.dat"
SHIPPED_MODELS = [f"BDL/BDL_default_{name}.txt" for name in ("DN", "UN", "DN_RangeShifter", "UN_RangeShifter")]
Change = Callable[[str], str]


def sub(pattern: str, new: str, nth: int = 1) -> Change:
    """Replaces the nth match. The pattern must be there: a case that changes nothing would test nothing."""

    def change(text: str) -> str:
        found = list(re.finditer(pattern, text, flags=re.MULTILINE))[nth - 1]
        return text[: found.start()] + new + text[found.end() :]

    return change


def until(pattern: str, nth: int = 1) -> Change:
    """Cuts the file before the nth match."""
    return lambda text: text[: list(re.finditer(pattern, text, flags=re.MULTILINE))[nth - 1].start()]


def windows(text: str) -> str:
    return text.replace("\n", "\r\n")


# (file, name, change, what the error must say)
REFUSED: list[tuple[str, str, Change, str]] = [
    (ELASTIC, "empty", lambda _: "", "fewer than two energies"),
    (ELASTIC, "one energy", until("^Energy", 2), "fewer than two energies"),
    (ELASTIC, "cut between two energies", until("^Energy 100 "), "are needed up to 250"),
    (ELASTIC, "cut within the angles", until("^90 ", 5), "fewer than 36 angles"),
    (ELASTIC, "cut before the angles", until("^Differential", 32), "no Differential_cross_section"),
    (ELASTIC, "an energy is missing", sub("^Energy .*\n", "", 4), "a second Cross_section"),
    (ELASTIC, "a cross section is missing", sub("^Cross_section .*\n", "", 4), "no Cross_section"),
    (ELASTIC, "an angle is missing", sub("^90 .*\n", "", 5), "not a valid angle"),
    (ELASTIC, "an angle too many", sub("^180 .*\n", "180 0.1\n185 0.1\n", 5), '"185" is not expected'),
    (ELASTIC, "all angles are zero", lambda text: re.sub(r"^(\d+) [\d.]+$", r"\1 0.0", text, flags=re.MULTILINE), "of zero"),
    (ELASTIC, "energies out of order", sub("^Energy 50 ", "Energy 500 "), "not higher than the one before it"),
    (ELASTIC, "a heading is damaged", sub("^Cross_section", "Cross_sectio", 4), '"Cross_sectio" is not expected'),
    (ELASTIC, "a number too large", sub("^90 .*$", "90 1e999", 5), '"1e999" is not a valid value'),
    (ELASTIC, "a number without digits", sub("^90 .*$", "90 e", 5), '"e" is not a valid value'),
    (ELASTIC, "a missing number", sub("^90 .*$", "90", 5), '"nothing" is not a valid value'),
    (INELASTIC, "empty", lambda _: "", "fewer than two energies"),
    (INELASTIC, "cut between two energies", until("^Energy 200 "), "are needed up to 250"),
    (INELASTIC, "cut within a table", lambda text: text[: text.index("\n", len(text) * 6 // 10) + 1], "fewer rows"),
    (INELASTIC, "cut before the recoils", until("^Energy_fraction", 35), "no Energy_fraction_recoils"),
    (INELASTIC, "an energy is missing", sub("^Energy .*\n", "", 20), "a second Cross_section"),
    (INELASTIC, "a cross section is missing", sub("^Cross_section .*\n", "", 20), "no Cross_section"),
    (INELASTIC, "a multiplicity is missing", sub("^Multiplicity proton .*\n", "", 20), "without its Multiplicity"),
    (INELASTIC, "a multiplicity without a particle", sub("^Multiplicity proton .*$", "Multiplicity", 20), "without a particle"),
    (INELASTIC, "a table twice", sub("^Differential_cross_section alpha", "Differential_cross_section proton", 20), "a second Diff"),
    (INELASTIC, "a table for nothing", sub("^(Differential_cross_section) alpha.*$", "Differential_cross_section", 20), '"nothing"'),
    (INELASTIC, "a long name", sub("^Differential_cross_section alpha", "Differential_cross_section " + "x" * 200, 20), "is not a valid"),
    (INELASTIC, "a row is missing", sub(r"^\s+\d.*\n", "", 700), "is not a valid Energy"),
    (INELASTIC, "fewer rows in the heading", sub("proton 41", "proton 40", 20), "is not expected"),
    (INELASTIC, "no rows in the heading", sub("proton 41", "proton 0", 20), "Number of rows"),
    (INELASTIC, "a value is missing", sub(r"\s\S+$", "", 700), "is not a valid value"),
    (GAMMAS, "empty", lambda _: "", "fewer than two energies"),
    (GAMMAS, "cut between two energies", until("^Energy 200 "), "are needed up to 250"),
    (GAMMAS, "cut within a table", lambda text: text[: text.index("\n", len(text) * 6 // 10) + 1], "fewer rows"),
    (GAMMAS, "an energy is missing", sub("^Energy .*\n", "", 20), "a second Differential_cross_section"),
    (GAMMAS, "a multiplicity is missing", sub("^Multiplicity .*\n", "", 20), "no Multiplicity"),
    (GAMMAS, "a table is missing", until("^Differential", 35), "no Differential_cross_section"),
    (GAMMAS, "energies in a table out of order", sub(r"^\s+11\.000000", "\t1.000000", 20), "energies don't rise"),
    (BEAM_MODEL, "empty", lambda _: "", "read in the old format"),
    (BEAM_MODEL, "a damaged first line", sub("beam", "bean"), "read in the old format"),
    (BEAM_MODEL, "cut before the energies", until("^Beam parameters"), "no Beam parameters"),
    (BEAM_MODEL, "cut within the energies", until("^150"), '"nothing" is not a valid value for NominalEnergy'),
    (BEAM_MODEL, "cut within a line", lambda text: text[: text.index("\n150") + 40], '"nothing" is not a valid value'),
    (BEAM_MODEL, "an energy is missing", sub(r"^150.*\n", ""), '"nothing" is not a valid value for NominalEnergy'),
    (BEAM_MODEL, "more energies than the number given", sub("^26 energies", "25 energies"), "has 25 energies, but more rows follow"),
    (BEAM_MODEL, "one energy", sub("^26 energies", "1 energies"), "fewer than two energies"),
    (BEAM_MODEL, "a heading is missing", sub("^Nozzle.*\n", ""), "belong to no section"),
    (BEAM_MODEL, "a distance is missing", sub("^SMX.*\n.*\n", ""), "no SMX to Isocenter distance"),
    (BEAM_MODEL, "energies out of order", sub(r"^150\.000", "15.000"), "not higher than the one before it"),
    (BEAM_MODEL, "no protons per MU", sub("109872000.0", "0.0"), "not possible"),
    (BEAM_MODEL, "a negative spot size", sub("3.284013", "-3.284013"), "not possible"),
    (BEAM_MODEL, "a range shifter without a material", sub("^RS_material.*\n", ""), "without RS_material"),
    (BEAM_MODEL, "a range shifter without a density", sub("^RS_density.*\n", ""), "without RS_material"),
    (BEAM_MODEL, "a range shifter without an ID", sub("^RS_ID.*\n", ""), "without RS_ID"),
    (BEAM_MODEL, "a range shifter without a type", sub("^RS_type.*$", "RS_type ="), "no value for RS_type"),
]  # fmt: skip


def old_format() -> str:
    """A beam model in the old format, whose reader knows the places of the numbers and not their headings."""

    def polynomial(*values: float) -> str:
        return f"{len(values) - 1}\ncoefficients\n" + "".join(f"{value}\n" for value in values)

    return (
        "old format\nline 2\nnozzle\n410.0\nSMX\n2234.8\nSMY\n1859.1\nline\nline\nline\norder\n"
        + polynomial(0.0, 1.0) + "energy spread\nline\norder\n" + polynomial(0.6) + "optics\nX\nline\norder\n" + polynomial(3.0)
        + "Theta\norder\n" + polynomial(0.003) + "Y\norder\n" + polynomial(3.0) + "Phi\norder\n" + polynomial(0.003)
        + "emittance\nXTheta\nline\norder\n" + polynomial(5.0) + "YPhi\norder\n" + polynomial(5.0)
    )  # fmt: skip


def run(engine: str, root: str, number: int, changed: str, text: str | None) -> tuple[int, str, bytes]:
    """Runs a small plan with one file replaced. Returns the exit code, what was printed and the dose."""
    repo, here = os.getcwd(), os.path.join(root, f"case{number}")
    os.makedirs(os.path.join(here, "out"))
    materials, beam_model = os.path.join(repo, "Materials"), os.path.join(repo, BEAM_MODEL)
    if text is None:
        beam_model = os.path.join(repo, changed) if changed.startswith("BDL") else beam_model
    else:
        target = os.path.join(here, changed)
        os.makedirs(os.path.dirname(target))
        with open(target, "w", newline="") as f:
            f.write(text)
        if changed.startswith("BDL"):
            beam_model = target
        else:  # links to everything else
            _, element, name = changed.split("/")
            for folder, skip in (("Materials", element), (f"Materials/{element}", name)):
                for entry in os.listdir(folder):
                    if entry != skip:
                        os.symlink(os.path.join(repo, folder, entry), os.path.join(here, folder, entry))
            materials = os.path.join(here, "Materials")
    lines = [
        "Num_Threads 1", "RNG_Seed 7", "Num_Primaries 500", f"CT_File {root}/4DCT/CT_1.mhd", f"Output_Directory {here}/out",
        f"HU_Density_Conversion_File {root}/HU_Density.txt", f"HU_Material_Conversion_File {root}/HU_Material.txt",
        f"BDL_Machine_Parameter_File {beam_model}", f"BDL_Plan_File {root}/plan.txt", "Dose_MHD_Output True",
        f"Score_PromptGammas {changed == GAMMAS}",
    ]  # fmt: skip
    with open(os.path.join(here, "config.txt"), "w") as f:
        f.write("\n".join(lines) + "\n")
    environment = dict(os.environ, MCsquare_Materials_Dir=materials)
    r = subprocess.run([engine, "config.txt"], cwd=here, env=environment, capture_output=True, check=False)
    dose = b""
    if os.path.exists(os.path.join(here, "out", "Dose.raw")):
        with open(os.path.join(here, "out", "Dose.raw"), "rb") as f:
            dose = f.read()
    return r.returncode, (r.stdout + r.stderr).decode(errors="replace"), dose


def main(engine: str) -> int:
    os.makedirs("test_engine_memory_modes_output", exist_ok=True)
    root = os.path.abspath(tempfile.mkdtemp(prefix="damaged_data_", dir="test_engine_memory_modes_output"))
    phantom.make(root, os.getcwd(), 200, 7)
    number, failures = 0, 0

    def report(name: str, faults: list[str], text: str) -> None:
        nonlocal failures
        if re.search("Sanitizer|runtime error:", text):
            faults.append("a sanitizer report")
        print(f"{'FAIL' if faults else 'ok'}: {name}" + "".join(f"\n    {fault}" for fault in faults))
        failures += bool(faults)

    doses = {}
    for path in [*SHIPPED_MODELS, GAMMAS]:
        number += 1
        code, text, doses[path] = run(engine, root, number, path, None)
        report(f"{path} as shipped", [] if code == 0 and doses[path] else [f"exit code {code}"], text)
    doses[ELASTIC] = doses[INELASTIC] = doses[BEAM_MODEL]
    for path in (BEAM_MODEL, ELASTIC, INELASTIC, GAMMAS):
        number += 1
        with open(path) as f:
            code, text, dose = run(engine, root, number, path, windows(f.read()))
        report(
            f"{path} with Windows line ends",
            [] if code == 0 and dose == doses[path] else [f"exit code {code}, another dose"],
            text,
        )
    number += 1
    code, text, dose = run(engine, root, number, BEAM_MODEL, old_format())
    report("a beam model in the old format", [] if code == 0 and dose else [f"exit code {code}"], text)

    for path, name, change, says in REFUSED:
        number += 1
        with open(path) as f:
            code, text, dose = run(engine, root, number, path, change(f.read()))
        faults = [f"exit code {code}, expected 1"] if code != 1 else []
        errors = [line.strip() for line in text.splitlines() if "Error" in line]
        if not any(says in line and os.path.basename(path) in line for line in errors):
            faults.append(f"no error names the file and says {says!r}: {errors[:1]}")
        if dose:
            faults.append("a dose was written")
        report(f"{os.path.basename(path)}: {name}", faults, text)

    print(f"the files of this run are in {root}")
    print(f"FAIL: {failures} of {number} cases" if failures else f"PASS: damaged data files, {number} cases")
    return int(failures > 0)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(os.path.abspath(sys.argv[1])))
