#!/bin/bash
# The whole engine with the sanitizers, in the modes that `make test_engine_memory` does not reach (issue #191).
# Usage, from the repository root, after `make test_engine_memory`:  tests/test_engine_memory_modes.sh ./test_engine_memory_bin
#
# Existing checks drive the engine through 4D, dynamic delivery, beamlets, each beam, robustness scenarios and
# refused plans. They fail when the engine ends with an error, and with the sanitizers it does so for a read or write out
# of bounds, and on Linux for memory it lost. The last run scores prompt gammas and writes every kind of output.
set -euo pipefail

engine="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
work="$(mktemp -d)"
trap 'rm -r "$work"' EXIT

python3 tests/test_let_phases.py run "$engine"
python3 validation/let/phases_dynamic.py "$work/dynamic" "$engine"
python3 tests/test_scenario_breathing.py "$engine"
python3 tests/test_beamlet_fractions.py "$engine"
python3 tests/test_scenario_phases.py "$engine"
python3 tests/test_no_dose.py "$engine"

mkdir "$work/gammas"
{
  grep -v '^Output_Directory' Sample_input_data/smoke_test_config.txt
  printf '%s\n' "Output_Directory $work/gammas" 'Score_PromptGammas True' 'PG_Spectrum_NumBin 150' \
    'LET_MHD_Output True' 'Energy_MHD_Output True' 'Dose_Sparse_Output True' 'Dose_ASCII_Output True'
} > "$work/gammas.txt"
"$engine" "$work/gammas.txt"

# One line per bin: the engine used to write one more, read from after the end of the spectrum.
spectrum="$(find "$work/gammas" -name '*pectrum*')"
lines="$(wc -l < "$spectrum" | tr -d ' ')"
if [ "$lines" != 150 ]; then
  echo "FAIL: the prompt gamma spectrum has $lines lines, expected 150"
  exit 1
fi
echo "PASS: no memory errors in 4D, dynamic delivery, beamlets, scenarios, refused plans and prompt gammas"
