"""mk_topas_let.py CASE SEED HISTORIES THREADS NUCLEAR(0|1) [TAG [STEP_MM]]: writes topas/CASE_nucN_sSEED[_TAG]/run.txt for a 150 MeV pencil.

Run from the let/ folder. Same phantoms, beam, materials and 0.1 mm step limit as ../topas/mk_topas.py (copied from it).
Nuclear 0 is electromagnetic option 0 alone; nuclear 1 adds the frozen list of validation/topas/make_run.sh.

Scorers, each on two parallel grids:
  fine: 100 x 100 x 350 voxels of 1 mm around the axis      slab: one 400 x 400 mm bin per mm of depth
  edep  EnergyDeposit
  letS  ProtonLET, dose weighted, default: energy lost in the step / step length, steps of 100 keV/um and more dropped
  letN  the same with the drop limit raised out of reach
  letL  ProtonLET, dose weighted, UsePreStepLookup: unrestricted electronic stopping power at the start of the step
"""
import os
import sys

case, seed, n, threads, nuc = sys.argv[1], *map(int, sys.argv[2:6])
tag = "_" + sys.argv[6] if len(sys.argv) > 6 else ""
STEP = sys.argv[7] if len(sys.argv) > 7 else "0.1"
MATS = {  # density g/cm3, mean excitation energy eV, mass fractions in percent
    "Air": (0.0012, 85.7, {"Carbon": 0.012561, "Nitrogen": 76.508170, "Oxygen": 23.479269}),
    "Lung": (0.26, 75.3, {"Hydrogen": 10.404040, "Carbon": 10.606061, "Nitrogen": 3.131313, "Oxygen": 75.656566, "Phosphorus": 0.202020}),
    "Bone": (1.85, 110.0, {"Hydrogen": 3.420523, "Carbon": 15.593561, "Nitrogen": 4.225352, "Oxygen": 43.762575, "Phosphorus": 10.362173, "Calcium": 22.635815}),
}
BOXES = {  # name: material, depth from, depth to
    "water": {},
    "layered": {"Bone": ("Bone", 40, 50), "Lung": ("Lung", 60, 120), "Gap": ("Air", 140, 150)},
}[case]
L = ['s:Ge/World/Material = "Vacuum"', "d:Ge/World/HLX = 30 cm", "d:Ge/World/HLY = 30 cm", "d:Ge/World/HLZ = 30 cm",
     's:Ge/Phantom/Type = "TsBox"', 's:Ge/Phantom/Parent = "World"', 's:Ge/Phantom/Material = "G4_WATER"',
     "d:Ge/Phantom/HLX = 200 mm", "d:Ge/Phantom/HLY = 200 mm", "d:Ge/Phantom/HLZ = 175 mm"]
for m, (rho, ival, frac) in MATS.items():
    total = sum(frac.values())
    L += [f"sv:Ma/My{m}/Components = {len(frac)} " + " ".join(f'"{e}"' for e in frac),
          f"uv:Ma/My{m}/Fractions = {len(frac)} " + " ".join(f"{v / total:.9f}" for v in frac.values()),
          f"d:Ma/My{m}/Density = {rho} g/cm3", f"d:Ma/My{m}/MeanExcitationEnergy = {ival} eV"]
for b, (m, a, z) in BOXES.items():
    L += [f's:Ge/{b}/Type = "TsBox"', f's:Ge/{b}/Parent = "Phantom"', f's:Ge/{b}/Material = "My{m}"', f"d:Ge/{b}/HLX = 200 mm",
          f"d:Ge/{b}/HLY = 200 mm", f"d:Ge/{b}/HLZ = {(z - a) / 2} mm", f"d:Ge/{b}/TransZ = {175 - (a + z) / 2} mm"]
L += [f"d:Ge/{b}/MaxStepSize = {STEP} mm" for b in ("Phantom", *BOXES)]
for g, hl, bins in (("Fine", 50, 100), ("Slab", 200, 1)):
    L += [f's:Ge/{g}/Type = "TsBox"', f's:Ge/{g}/Parent = "World"', f'b:Ge/{g}/IsParallel = "True"', f"d:Ge/{g}/HLX = {hl} mm", f"d:Ge/{g}/HLY = {hl} mm",
          f"d:Ge/{g}/HLZ = 175 mm", f"i:Ge/{g}/XBins = {bins}", f"i:Ge/{g}/YBins = {bins}", f"i:Ge/{g}/ZBins = 350"]
L += ["d:Ge/BeamPosition/TransZ = 176. mm", "d:Ge/BeamPosition/RotX = 180. deg", 's:So/Beam/Type = "Beam"', 's:So/Beam/Component = "BeamPosition"',
      's:So/Beam/BeamParticle = "proton"', "d:So/Beam/BeamEnergy = 150 MeV", "u:So/Beam/BeamEnergySpread = 0.",
      's:So/Beam/BeamPositionDistribution = "Gaussian"', 's:So/Beam/BeamPositionCutoffShape = "Rectangle"', "d:So/Beam/BeamPositionSpreadX = 3. mm",
      "d:So/Beam/BeamPositionSpreadY = 3. mm", "d:So/Beam/BeamPositionCutoffX = 30. mm", "d:So/Beam/BeamPositionCutoffY = 30. mm",
      's:So/Beam/BeamAngularDistribution = "None"', f"i:So/Beam/NumberOfHistoriesInRun = {n}", 's:Ph/Default/Type = "Geant4_Modular"']
if nuc:
    L += ['sv:Ph/Default/Modules = 6 "g4em-standard_opt0" "g4h-phy_QGSP_BIC_HP" "g4decay" "g4ion-binarycascade" "g4h-elastic_HP" "g4stopping"']
else:
    L += ['sv:Ph/Default/Modules = 1 "g4em-standard_opt0"']
L += ["d:Ph/Default/EMRangeMin = 100. eV", "d:Ph/Default/EMRangeMax = 600. MeV", "d:Ph/Default/CutForAllParticles = 0.05 mm"]
for g in ("Fine", "Slab"):
    for f, extra in (("edep", []), ("letS", []), ("letN", ["d:Sc/{s}/MaxScoredLET = 1e9 MeV/mm/(g/cm3)"]), ("letL", ['b:Sc/{s}/UsePreStepLookup = "True"'])):
        s = f + g
        L += [f's:Sc/{s}/Quantity = "{"EnergyDeposit" if f == "edep" else "ProtonLET"}"', f's:Sc/{s}/Component = "{g}"', f's:Sc/{s}/OutputType = "binary"',
              f's:Sc/{s}/OutputFile = "{s}"', f'sv:Sc/{s}/Report = 1 "Sum"'] + [x.format(s=s) for x in extra]
L += ["i:Ph/Verbosity = 1", 'b:Ts/PauseBeforeQuit = "False"', f"i:Ts/Seed = {seed}", f"i:Ts/NumberOfThreads = {threads}", "i:Ts/ShowHistoryCountAtInterval = 100000"]
d = f"topas/{case}_nuc{nuc}_s{seed}{tag}"
os.makedirs(d)  # refuses to reuse a run directory
with open(f"{d}/run.txt", "w") as f:
    f.write("\n".join(L) + "\n")
print(d)
