"""extract_pstar.py GEANT4_SOURCE_DIR: prints the proton electronic stopping power of liquid water below 2 MeV.

The numbers are the NIST PSTAR values that Geant4 11.3.2 carries for G4_WATER (G4PSTARStopping.cc, array e71; the energies
are the first 60 of T0 in G4NISTStoppingData.hh). Output: two columns, MeV and MeV cm2/g. The engine's own table has one
row every 0.5 MeV, which cannot describe a proton that is stopping; own_letd.py needs this one for the end of the track.
"""
import re
import sys
from pathlib import Path

d = sys.argv[1] + "/source/processes/electromagnetic/standard"
names = re.search(r"nameNIST\[74\] = \{(.*?)\};", Path(d + "/include/G4NISTStoppingData.hh").read_text(), re.DOTALL).group(1)
names = re.findall(r'"(G4_[^"]+)"', names)
assert names.index("G4_WATER") == 71, names.index("G4_WATER")
t0 = re.search(r"T0\[78\] = \{(.*?)\};", Path(d + "/include/G4NISTStoppingData.hh").read_text(), re.DOTALL).group(1)
t0 = [float(x) for x in re.findall(r"([0-9.]+)\*mvx", t0)][:60]
e = re.search(r"e71\[60\] = \{(.*?)\};", Path(d + "/src/G4PSTARStopping.cc").read_text(), re.DOTALL).group(1)
e = [float(x.strip().rstrip("f")) for x in e.split(",")]
assert len(t0) == 60 and len(e) == 60 and t0[0] == 0.001 and t0[-1] == 2.0
print("# proton electronic stopping power in liquid water, NIST PSTAR as carried by Geant4 11.3.2 (G4PSTARStopping.cc e71)")
print("# MeV  MeV cm2/g")
for a, b in zip(t0, e):
    print(f"{a:g} {b:g}")
