"""mk_topas_gap.py SEED HISTORIES THREADS LIST(off|bic|bert|noel) STEP_MM [TAG]: writes topas/LIST_stepSTEP_sSEED[_TAG]/run.txt.

150 MeV pencil (sigma 3 mm) in water, as ../mk_topas_let.py (beam, phantom, cuts and the "bic" list are copied from it).
"off" is electromagnetic option 0 alone; "bert" is the frozen list with QGSP_BERT_HP in place of QGSP_BIC_HP;
"noel" is the frozen list without g4h-elastic_HP.

Scorers, on two parallel boxes (a parallel or real cylinder with radial bins lost 3% of its steps in this TOPAS:
"scorer called for a hit in the non-parameterized volume"):
  Grid  80 x 80 columns of 1 mm round the axis, 35 depth bins of 10 mm     Slab  one 400 x 400 mm bin, 350 depth bins of 1 mm
  flP, flS   proton fluence (track length / volume), primary and secondary protons, in NE logarithmic bins of the
             energy at the START of the step (30 a decade from 1 keV). Everything analyse_gap.py tallies comes from these.
  ocS        (Slab only) number of secondary protons made, binned by the energy they are made with
  edep       energy deposited by everything
  letL       (Slab only) TOPAS's own ProtonLET with UsePreStepLookup, to check the tally made from flP and flS
"""
import os
import sys

NE, EMIN, EMAX = 159, 0.001, 0.001 * 10 ** (159 / 30)   # MeV; top edge 199.5 MeV

if __name__ == "__main__":
    seed, n, threads = map(int, sys.argv[1:4])
    plist, step = sys.argv[4], sys.argv[5]
    tag = "_" + sys.argv[6] if len(sys.argv) > 6 else ""
    L = ['s:Ge/World/Material = "Vacuum"', "d:Ge/World/HLX = 30 cm", "d:Ge/World/HLY = 30 cm", "d:Ge/World/HLZ = 30 cm",
         's:Ge/Phantom/Type = "TsBox"', 's:Ge/Phantom/Parent = "World"', 's:Ge/Phantom/Material = "G4_WATER"',
         "d:Ge/Phantom/HLX = 200 mm", "d:Ge/Phantom/HLY = 200 mm", "d:Ge/Phantom/HLZ = 175 mm", f"d:Ge/Phantom/MaxStepSize = {step} mm",
         's:Ge/Grid/Type = "TsBox"', 's:Ge/Grid/Parent = "World"', 'b:Ge/Grid/IsParallel = "True"', "d:Ge/Grid/HLX = 40 mm",
         "d:Ge/Grid/HLY = 40 mm", "d:Ge/Grid/HLZ = 175 mm", "i:Ge/Grid/XBins = 80", "i:Ge/Grid/YBins = 80", "i:Ge/Grid/ZBins = 35",
         's:Ge/Slab/Type = "TsBox"', 's:Ge/Slab/Parent = "World"', 'b:Ge/Slab/IsParallel = "True"', "d:Ge/Slab/HLX = 200 mm",
         "d:Ge/Slab/HLY = 200 mm", "d:Ge/Slab/HLZ = 175 mm", "i:Ge/Slab/ZBins = 350",
         "d:Ge/BeamPosition/TransZ = 176. mm", "d:Ge/BeamPosition/RotX = 180. deg", 's:So/Beam/Type = "Beam"', 's:So/Beam/Component = "BeamPosition"',
         's:So/Beam/BeamParticle = "proton"', "d:So/Beam/BeamEnergy = 150 MeV", "u:So/Beam/BeamEnergySpread = 0.",
         's:So/Beam/BeamPositionDistribution = "Gaussian"', 's:So/Beam/BeamPositionCutoffShape = "Rectangle"', "d:So/Beam/BeamPositionSpreadX = 3. mm",
         "d:So/Beam/BeamPositionSpreadY = 3. mm", "d:So/Beam/BeamPositionCutoffX = 30. mm", "d:So/Beam/BeamPositionCutoffY = 30. mm",
         's:So/Beam/BeamAngularDistribution = "None"', f"i:So/Beam/NumberOfHistoriesInRun = {n}", 's:Ph/Default/Type = "Geant4_Modular"']
    had = {"bic": "g4h-phy_QGSP_BIC_HP", "bert": "g4h-phy_QGSP_BERT_HP"}
    if plist == "off":
        L += ['sv:Ph/Default/Modules = 1 "g4em-standard_opt0"']
    elif plist == "noel":   # the frozen list without hadron elastic scattering: no recoil protons, no nuclear elastic deflection
        L += ['sv:Ph/Default/Modules = 5 "g4em-standard_opt0" "g4h-phy_QGSP_BIC_HP" "g4decay" "g4ion-binarycascade" "g4stopping"']
    else:
        L += [f'sv:Ph/Default/Modules = 6 "g4em-standard_opt0" "{had[plist]}" "g4decay" "g4ion-binarycascade" "g4h-elastic_HP" "g4stopping"']
    L += ["d:Ph/Default/EMRangeMin = 100. eV", "d:Ph/Default/EMRangeMax = 600. MeV", "d:Ph/Default/CutForAllParticles = 0.05 mm"]
    ebins = [f"i:Sc/{{s}}/EBins = {NE}", f"d:Sc/{{s}}/EBinMin = {EMIN} MeV", f"d:Sc/{{s}}/EBinMax = {EMAX:.9f} MeV", 'b:Sc/{s}/EBinLog = "True"',
             's:Sc/{s}/EBinEnergy = "PreStep"', 'sv:Sc/{s}/OnlyIncludeParticlesNamed = 1 "proton"']
    kinds = {"flP": ("Fluence", ebins + ['s:Sc/{s}/OnlyIncludeParticlesOfGeneration = "Primary"']),
             "flS": ("Fluence", ebins + ['s:Sc/{s}/OnlyIncludeParticlesOfGeneration = "Secondary"']),
             "ocS": ("OriginCount", ebins + ['s:Sc/{s}/OnlyIncludeParticlesOfGeneration = "Secondary"']),
             "edep": ("EnergyDeposit", []), "letL": ("ProtonLET", ['b:Sc/{s}/UsePreStepLookup = "True"'])}
    for g in ("Grid", "Slab"):
        for k, (q, extra) in kinds.items():
            if k in ("letL", "ocS") and g == "Grid":
                continue
            s = k + g
            L += [f's:Sc/{s}/Quantity = "{q}"', f's:Sc/{s}/Component = "{g}"', f's:Sc/{s}/OutputType = "binary"', f's:Sc/{s}/OutputFile = "{s}"',
                  f'sv:Sc/{s}/Report = 1 "Sum"'] + [x.format(s=s) for x in extra]
    L += ["i:Ph/Verbosity = 1", 'b:Ts/PauseBeforeQuit = "False"', f"i:Ts/Seed = {seed}", f"i:Ts/NumberOfThreads = {threads}", "i:Ts/ShowHistoryCountAtInterval = 100000"]
    d = f"topas/{plist}_step{step}_s{seed}{tag}"
    os.makedirs(d)  # refuses to reuse a run directory
    with open(f"{d}/run.txt", "w") as f:
        f.write("\n".join(L) + "\n")
    print(d)
