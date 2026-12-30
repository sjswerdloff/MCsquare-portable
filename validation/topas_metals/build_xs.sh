#!/bin/bash
# build_xs.sh: builds ./xs from xs.cc against the Studio's Geant4 11.3.2. Run in the study folder on the Studio.
set -euo pipefail
cd "$(dirname "$0")"
G4=/Users/stuartswerdloff/MonteCarlo/geant4-11.3.2
# geant4-config's flags are split into words on purpose.
# shellcheck disable=SC2046
nice -n 19 clang++ -O2 $("$G4/bin/geant4-config" --cflags) xs.cc $("$G4/bin/geant4-config" --libs) -Wl,-rpath,"$G4/lib" -o xs
echo BUILT
