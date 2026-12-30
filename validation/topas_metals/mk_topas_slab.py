"""mk_topas_slab.py ARM CASE SEED HISTORIES THREADS: writes topas/ARM_CASE_sSEED/run.txt and prints the folder.

The TOPAS side of validation/copper_elastic's slab case (PLAN.md, A1). 200 MeV protons, one pencil of sigma 3 mm, no
energy or angular spread, starting 1 mm before the entry face in vacuum. A block 160 x 160 mm across and 220 mm deep:
  CASE slab   20 mm of brass (86.37729% copper, 13.62271% lead by mass, 8.4 g/cm3: Materials/Brass), then 200 mm of water
  CASE water  20 mm of water, then 200 mm of water
Energy deposit is scored in the 200 mm of water on the engine's grid, 160 x 160 x 200 voxels of 1 mm:
  edep     without neutrons, gammas and anything descended from them (the engine transports neither)
  edepAll  everything
ARM   bic   g4em-standard_opt0 + QGSP_BIC_HP modules, as ../topas/make_run.sh (the main arm)
      bert  QGSP_BERT_HP in place of QGSP_BIC_HP
      noel  bic without g4h-elastic_HP: no nuclear elastic scattering
      opt4  bic with g4em-standard_opt4
The beam travels towards -z; the entry face is at z = +110 mm, the water from z = +90 to -110 mm.
"""

import os
import sys

MODULES = {
    "bic": ("g4em-standard_opt0", "g4h-phy_QGSP_BIC_HP", "g4decay", "g4ion-binarycascade", "g4h-elastic_HP", "g4stopping"),
    "bert": ("g4em-standard_opt0", "g4h-phy_QGSP_BERT_HP", "g4decay", "g4ion-binarycascade", "g4h-elastic_HP", "g4stopping"),
    "noel": ("g4em-standard_opt0", "g4h-phy_QGSP_BIC_HP", "g4decay", "g4ion-binarycascade", "g4stopping"),
    "opt4": ("g4em-standard_opt4", "g4h-phy_QGSP_BIC_HP", "g4decay", "g4ion-binarycascade", "g4h-elastic_HP", "g4stopping"),
}
FRONT = {"slab": "BrassMC2", "water": "G4_WATER"}


def lines(arm: str, case: str, seed: int, histories: int, threads: int) -> list[str]:
    """The parameter file of one run."""
    modules = MODULES[arm]
    out = [
        's:Ge/World/Material = "Vacuum"',
        "d:Ge/World/HLX = 30 cm",
        "d:Ge/World/HLY = 30 cm",
        "d:Ge/World/HLZ = 30 cm",
        'sv:Ma/BrassMC2/Components = 2 "Copper" "Lead"',
        "uv:Ma/BrassMC2/Fractions = 2 0.8637729 0.1362271",
        "d:Ma/BrassMC2/Density = 8.4 g/cm3",
        's:Ge/Front/Type = "TsBox"',
        's:Ge/Front/Parent = "World"',
        f's:Ge/Front/Material = "{FRONT[case]}"',
        "d:Ge/Front/HLX = 80 mm",
        "d:Ge/Front/HLY = 80 mm",
        "d:Ge/Front/HLZ = 10 mm",
        "d:Ge/Front/TransZ = 100 mm",
        's:Ge/Water/Type = "TsBox"',
        's:Ge/Water/Parent = "World"',
        's:Ge/Water/Material = "G4_WATER"',
        "d:Ge/Water/HLX = 80 mm",
        "d:Ge/Water/HLY = 80 mm",
        "d:Ge/Water/HLZ = 100 mm",
        "d:Ge/Water/TransZ = -10 mm",
        "i:Ge/Water/XBins = 160",
        "i:Ge/Water/YBins = 160",
        "i:Ge/Water/ZBins = 200",
        "d:Ge/BeamPosition/TransZ = 111. mm",
        "d:Ge/BeamPosition/RotX = 180. deg",
        's:So/Beam/Type = "Beam"',
        's:So/Beam/Component = "BeamPosition"',
        's:So/Beam/BeamParticle = "proton"',
        "d:So/Beam/BeamEnergy = 200 MeV",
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
    ]
    for name in ("edep", "edepAll"):
        out += [
            f's:Sc/{name}/Quantity = "EnergyDeposit"',
            f's:Sc/{name}/Component = "Water"',
            f's:Sc/{name}/OutputType = "binary"',
            f's:Sc/{name}/OutputFile = "{name}"',
            f'sv:Sc/{name}/Report = 1 "Sum"',
        ]
    out += [
        'sv:Sc/edep/OnlyIncludeIfParticleOrAncestorNotNamed = 2 "neutron" "gamma"',
        "i:Ph/Verbosity = 1",
        'b:Ts/PauseBeforeQuit = "False"',
        f"i:Ts/Seed = {seed}",
        f"i:Ts/NumberOfThreads = {threads}",
        "i:Ts/ShowHistoryCountAtInterval = 100000",
    ]
    return out


def main() -> None:
    """Write one run folder; refuse to reuse one."""
    arm, case = sys.argv[1], sys.argv[2]
    seed, histories, threads = (int(v) for v in sys.argv[3:6])
    if arm not in MODULES or case not in FRONT or not 1 <= threads <= 20 or seed < 1 or histories < 1:
        raise SystemExit("usage: mk_topas_slab.py bic|bert|noel|opt4 slab|water SEED HISTORIES THREADS(1-20)")
    folder = f"topas/{arm}_{case}_s{seed}"
    os.makedirs(folder)  # fails if it exists
    with open(f"{folder}/run.txt", "w", newline="\n") as f:
        f.write("\n".join(lines(arm, case, seed, histories, threads)) + "\n")
    with open(f"{folder}/histories.txt", "w", newline="\n") as f:
        f.write(f"{histories}\n")
    print(folder)


if __name__ == "__main__":
    main()
