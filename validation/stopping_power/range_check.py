"""Range behind a slab of each of the six materials: MCsquare with the old and the new tables, against TOPAS.

200 MeV protons, one pencil, through a slab and into 260 mm of water. The answer is R80, the depth of the distal 80% of the
peak, from the slab's back face. Water in place of the slab is the control: neither table change can touch it.

Usage, with validation/ on PYTHONPATH:
  range_check.py topas  OUT HISTORIES                        writes OUT/topas/<case>/run.txt; run each with topas
  range_check.py engine OUT HISTORIES ENGINE ARM MATERIALS   runs MCsquare with that Materials folder into OUT/<ARM>/<case>
  range_check.py report OUT ARM [ARM ...]                    prints the table; ARM as above, TOPAS is always the reference
"""

import os
import subprocess
import sys
from pathlib import Path

import numpy as np

ENERGY, SIDE, WATER_MM = 200.0, 160, 260  # the range in water is 259 mm
# case: label, density in g/cm3 (as Material_Properties.dat), slab in mm, TOPAS elements with fractions by mass, mean
# excitation energy in eV if it isn't the one from the elements. Brass and boron carbide are Geant4's own compounds.
CASES = {
    "water": (17, 1.0, 20, None, None),
    "Ti-6Al-4V": (74, 4.42, 20, {"Hydrogen": 0.005214, "Carbon": 0.025026, "Nitrogen": 0.006257, "Oxygen": 0.187696, "Aluminum": 6.256517, "Titanium": 93.501564, "Iron": 0.017727}, None),
    "ABS_Resin": (75, 1.001, 20, {"Hydrogen": 8.0, "Carbon": 82.0, "Nitrogen": 7.5, "Oxygen": 2.5}, None),
    "Tough_water": (76, 1.018, 20, {"Hydrogen": 8.642964, "Carbon": 68.993490, "Nitrogen": 2.183275, "Oxygen": 17.906860, "Calcium": 2.273410}, None),
    "tantalum": (77, 16.654, 10, {"Tantalum": 100.0}, None),
    "Brass": (78, 8.4, 20, {"Copper": 57.519, "Zinc": 33.407, "Lead": 9.074}, 349.8),
    "Boron_Carbide": (79, 2.52, 20, {"Boron": 78.262, "Carbon": 21.738}, 84.7),
}  # fmt: skip


def topas_lines(case: str, histories: int) -> list[str]:
    """The TOPAS parameters of one case; the beam travels towards -z and the slab's back face is at z = 100 mm."""
    _, density, slab, parts, excitation = CASES[case]
    material = "G4_WATER"
    out = []
    if parts is not None:
        material = "Slab"
        total = sum(parts.values())
        out += [
            f"sv:Ma/Slab/Components = {len(parts)} " + " ".join(f'"{name}"' for name in parts),
            f"uv:Ma/Slab/Fractions = {len(parts)} " + " ".join(f"{value / total:.8f}" for value in parts.values()),
            f"d:Ma/Slab/Density = {density} g/cm3",
        ]
        if excitation is not None:
            out.append(f"d:Ma/Slab/MeanExcitationEnergy = {excitation} eV")
    modules = ("g4em-standard_opt4", "g4h-phy_QGSP_BIC_HP", "g4decay", "g4ion-binarycascade", "g4h-elastic_HP", "g4stopping")
    boxes = (("Front", material, slab, 100 + slab / 2), ("Water", "G4_WATER", WATER_MM, 100 - WATER_MM / 2))
    out += ['s:Ge/World/Material = "Vacuum"', "d:Ge/World/HLX = 30 cm", "d:Ge/World/HLY = 30 cm", "d:Ge/World/HLZ = 30 cm"]
    for name, inside, thickness, centre in boxes:
        out += [
            f's:Ge/{name}/Type = "TsBox"',
            f's:Ge/{name}/Parent = "World"',
            f's:Ge/{name}/Material = "{inside}"',
            f"d:Ge/{name}/HLX = {SIDE / 2} mm",
            f"d:Ge/{name}/HLY = {SIDE / 2} mm",
            f"d:Ge/{name}/HLZ = {thickness / 2} mm",
            f"d:Ge/{name}/TransZ = {centre} mm",
        ]
    return [
        *out,
        f"i:Ge/Water/ZBins = {WATER_MM}",
        f"d:Ge/BeamPosition/TransZ = {101 + slab} mm",
        "d:Ge/BeamPosition/RotX = 180. deg",
        's:So/Beam/Type = "Beam"',
        's:So/Beam/Component = "BeamPosition"',
        's:So/Beam/BeamParticle = "proton"',
        f"d:So/Beam/BeamEnergy = {ENERGY} MeV",
        "u:So/Beam/BeamEnergySpread = 0.",
        's:So/Beam/BeamPositionDistribution = "Gaussian"',
        's:So/Beam/BeamPositionCutoffShape = "Rectangle"',
        "d:So/Beam/BeamPositionSpreadX = 3. mm",
        "d:So/Beam/BeamPositionSpreadY = 3. mm",
        "d:So/Beam/BeamPositionCutoffX = 30. mm",
        "d:So/Beam/BeamPositionCutoffY = 30. mm",
        's:So/Beam/BeamAngularDistribution = "None"',
        f"i:So/Beam/NumberOfHistoriesInRun = {histories}",
        's:Ph/Default/Type = "Geant4_Modular"',
        f"sv:Ph/Default/Modules = {len(modules)} " + " ".join(f'"{m}"' for m in modules),
        "d:Ph/Default/EMRangeMin = 100. eV",
        "d:Ph/Default/EMRangeMax = 600. MeV",
        "d:Ph/Default/CutForAllParticles = 0.05 mm",
        's:Sc/edep/Quantity = "EnergyDeposit"',
        's:Sc/edep/Component = "Water"',
        's:Sc/edep/OutputType = "csv"',
        's:Sc/edep/OutputFile = "edep"',
        'sv:Sc/edep/Report = 1 "Sum"',
        'sv:Sc/edep/OnlyIncludeIfParticleOrAncestorNotNamed = 2 "neutron" "gamma"',
        "i:Ph/Verbosity = 1",
        "i:Ts/Seed = 1",
        "i:Ts/NumberOfThreads = 8",
        "i:Ts/ShowHistoryCountAtInterval = 100000",
    ]


def make_topas(out: Path, histories: int) -> None:
    """Write one folder per case; refuse to reuse one."""
    for case in CASES:
        folder = out / "topas" / case
        folder.mkdir(parents=True)
        (folder / "run.txt").write_text("\n".join(topas_lines(case, histories)) + "\n", encoding="ascii")


def run_engine(out: Path, histories: int, engine: Path, arm: str, materials: Path) -> None:
    """Make and run every case with one Materials folder."""
    import mcsquare_pencil_case as pencil  # needs validation/ on the path; the other commands don't

    for case, (label, density, slab, _, _) in CASES.items():
        folder = (out / arm / case).resolve()
        folder.mkdir(parents=True)
        os.chdir(folder)
        depth = slab + WATER_MM
        pencil.validate(ENERGY, SIDE, depth, SIDE, float(depth), 1.0)
        pencil.write_ct(SIDE, depth, SIDE)
        beam = pencil.write_bdl(ENERGY, 1.0)
        plan = pencil.write_plan(ENERGY, (SIDE / 2, float(depth), SIDE / 2))
        ct = np.zeros((SIDE, depth, SIDE), dtype=np.float32)
        ct[:, WATER_MM:, :] = 3000.0  # the beam enters at the highest depth index
        ct.tofile("water.raw")
        Path("density.txt").write_text(f"-2000 0.001\n-201 0.001\n-200 1.0\n2999 1.0\n3000 {density}\n5000 {density}\n", encoding="ascii")
        Path("material.txt").write_text(f"-1050 13\n-201 13\n-200.5 17\n2999 17\n2999.5 {label}\n5000 {label}\n", encoding="ascii")
        config = [
            "Num_Threads 8", "RNG_Seed 7", f"Num_Primaries {histories}", f"CT_File {folder}/water.mhd",
            f"HU_Density_Conversion_File {folder}/density.txt", f"HU_Material_Conversion_File {folder}/material.txt",
            f"BDL_Machine_Parameter_File {folder}/{beam}", f"BDL_Plan_File {folder}/{plan}", f"Output_Directory {folder}",
            "Dose_MHD_Output False", "Energy_MHD_Output True", "Simulate_Nuclear_Interactions True", "Compute_stat_uncertainty False",
        ]  # fmt: skip
        Path("config.txt").write_text("\n".join(config) + "\n", encoding="ascii")
        with Path("log.txt").open("w") as log:
            environment = {**os.environ, "MCsquare_Materials_Dir": str(materials)}
            subprocess.run(["nice", "-n", "19", str(engine), "config.txt"], check=True, stdout=log, stderr=subprocess.STDOUT, env=environment)
        energy = np.fromfile("Energy.raw", dtype="<f4").reshape(SIDE, depth, SIDE).astype(float).sum(axis=(0, 2))
        np.savetxt("profile.txt", energy[WATER_MM - 1 :: -1] * 1e-6)  # MeV per primary, from the slab's back face
        print(arm, case, "done", flush=True)


def topas_profile(folder: Path) -> np.ndarray:
    """Energy per depth slice, from the slab's back face (the scorer's z runs against the beam)."""
    rows = np.loadtxt(folder / "edep.csv", delimiter=",", comments="#")
    if rows.shape != (WATER_MM, 4) or not np.array_equal(rows[:, 2], np.arange(WATER_MM)):
        raise SystemExit(f"{folder}/edep.csv: unexpected layout {rows.shape}")
    return rows[::-1, 3]


def r80(profile: np.ndarray) -> float:
    """Depth in mm of the distal 80% of the highest slice, straight line between slice centres."""
    if profile.shape != (WATER_MM,) or not np.all(np.isfinite(profile)) or profile.min() < 0:
        raise SystemExit(f"profile is not {WATER_MM} finite values")
    peak = int(np.argmax(profile))
    if not 30 < peak < WATER_MM - 5:
        raise SystemExit(f"peak at slice {peak}: not a Bragg peak in the water")
    level = 0.8 * profile[peak]
    i = peak + int(np.argmax(profile[peak:] < level))
    return i - 0.5 + (profile[i - 1] - level) / (profile[i - 1] - profile[i])


def report(out: Path, arms: list[str]) -> None:
    """R80 of every case, and each arm's difference from TOPAS."""
    print("| Slab | TOPAS R80, mm | " + " | ".join(f"{arm} minus TOPAS, mm" for arm in arms) + " |")
    print("|---" * (len(arms) + 2) + "|")
    for case, (_, _, slab, _, _) in CASES.items():
        reference = r80(topas_profile(out / "topas" / case))
        cells = [f"{r80(np.loadtxt(out / arm / case / 'profile.txt')) - reference:+.2f}" for arm in arms]
        print(f"| {slab} mm {case} | {reference:.2f} | " + " | ".join(cells) + " |")


def main() -> int:
    """Dispatch one command."""
    args = sys.argv[1:]
    if len(args) == 3 and args[0] == "topas":
        make_topas(Path(args[1]), int(args[2]))
    elif len(args) == 6 and args[0] == "engine":
        run_engine(Path(args[1]).resolve(), int(args[2]), Path(args[3]).resolve(), args[4], Path(args[5]).resolve())
    elif len(args) >= 3 and args[0] == "report":
        report(Path(args[1]), args[2:])
    else:
        print(__doc__, file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
