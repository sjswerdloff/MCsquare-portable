#!/bin/bash
# The whole engine with the sanitizers, in the modes that `make test_engine_memory` does not reach (issues #191, #194).
# Usage, from the repository root, after `make test_engine_memory`:  tests/test_engine_memory_modes.sh ./test_engine_memory_bin
#
# Existing checks drive the engine through 4D, dynamic delivery, beamlets, each beam, robustness scenarios, structures,
# refused plans and refused images. They fail when the engine ends with an error, and with the sanitizers it does so for a read or write out
# of bounds, and on Linux for memory it lost. One run scores prompt gammas and writes every kind of output. The last cases
# make the 4D images from each other, and give the engine inputs it must refuse.
#
# Each run works in a new folder in test_engine_memory_modes_output/ and deletes nothing.
set -euo pipefail

engine="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
mkdir -p test_engine_memory_modes_output
new_folder="$(mktemp -d test_engine_memory_modes_output/run_XXXXXX)"
if [ -z "$new_folder" ] || [ ! -d "$new_folder" ]; then
  echo "FAIL: no new folder for this run"
  exit 1
fi
work="$PWD/$new_folder"

python3 tests/test_let_phases.py run "$engine"
python3 validation/let/phases_dynamic.py "$work/dynamic" "$engine"
python3 tests/test_scenario_breathing.py "$engine"
python3 tests/test_beamlet_fractions.py "$engine"
python3 tests/test_scenario_phases.py "$engine"
python3 tests/test_no_dose.py "$engine"
python3 tests/test_image_files.py "$engine"
python3 tests/test_4d_inputs.py "$engine"
python3 tests/test_overrides_4d.py "$engine"
python3 tests/test_output_files.py "$engine"
python3 tests/test_damaged_data.py "$engine"
python3 tests/test_let_weight.py run "$engine" 20000 "$work/let_weight"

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

# The small 4D case of test_let_phases.py, 200 primaries. Every case below is a copy of it.
all="$work/all_files"
python3 tests/test_let_phases.py make "$all" "$PWD" 200 7
export MCsquare_Materials_Dir="$PWD/Materials"
cases=0
failures=0

# new_case NAME MISSING [CONFIG LINE]...: a copy in the folder $here without the files in the list MISSING, which are never
# made there. A config line replaces an earlier one with the same tag.
new_case() {
  local file missing
  name="$1"
  for missing in $2; do
    if [ ! -f "$all/$missing" ]; then
      echo "FAIL: $name: there is no file $missing to leave out"
      exit 1
    fi
  done
  cases=$((cases + 1))
  here="$work/case$cases"
  mkdir "$here" "$here/4DCT" "$here/Fields"
  for file in 4DCT/CT_{1,2}.{mhd,raw} Fields/Field_{phase1_to_Ref,phase2_to_Ref,Ref_to_phase1,Ref_to_phase2}.{mhd,raw} \
    HU_Density.txt HU_Material.txt plan.txt; do
    case " $2 " in
      *" $file "*) ;;
      *) cp "$all/$file" "$here/$file" ;;
    esac
  done
  cp "$all/config_separate.txt" "$here/config.txt"
  printf '%s\n' 'HU_Density_Conversion_File HU_Density.txt' 'HU_Material_Conversion_File HU_Material.txt' \
    'BDL_Plan_File plan.txt' 'Output_Directory out' 'CT_File 4DCT/CT_1.mhd' "${@:3}" >> "$here/config.txt"
}

# expect RC TEXT: runs the case. A refusal and a sanitizer report can both end with 1, so any report fails the case.
expect() {
  local rc=0 log="$here/log.txt"
  (cd "$here" && exec "$engine" config.txt) > "$log" 2>&1 || rc=$?
  if [ "$rc" = "$1" ] && grep -qF -- "$2" "$log" && ! grep -qE 'Sanitizer|runtime error:' "$log"; then
    echo "ok: $name"
  else
    echo "FAIL: $name: rc=$rc, expected $1 with \"$2\" and no sanitizer report"
    grep -E 'Sanitizer|runtime error:|^    #[0-3] ' "$log" | head -8 || true
    failures=$((failures + 1))
  fi
}
runs() { expect 0 'Nbr primaries simulated'; }
runs_scenario() { expect 0 'Robustness simulation (scenario 1/1 - fraction 1/1)'; }

from_phases='Create_Ref_from_4DCT True'
from_reference='Create_4DCT_from_Ref True'
velocity='Field_type Velocity'
random=('Robustness_Mode True' 'Scenario_selection Random' 'Num_Random_Scenarios 1')
steady=('Systematic_Amplitude_Error 0.0' 'Random_Amplitude_Error 0.0')

new_case 'reference image from the phases' '' "$from_phases"
runs
new_case 'phases from the reference image' '' "$from_reference"
runs
new_case 'reference image from the phases, new phases from it' '' "$from_phases" "$from_reference"
runs
new_case 'reference image from the phases, scenarios' '' "$from_phases" "${random[@]}" "${steady[@]}"
runs_scenario
new_case 'phases from the reference image, scenarios' '' "$from_reference" "${random[@]}" "${steady[@]}"
runs_scenario
new_case 'phases from the reference image, breathing amplitude scenarios' '' "$from_reference" "$velocity" "${random[@]}"
runs_scenario

new_case 'first phase without image data' '4DCT/CT_1.raw'
expect 1 'Unable to open "./4DCT/CT_1.raw"'
new_case 'last phase without image data' '4DCT/CT_2.raw'
expect 1 'Unable to open "./4DCT/CT_2.raw"'
new_case 'first phase with a damaged header' ''
echo 'NDims = 2' >> "$here/4DCT/CT_1.mhd"
expect 1 'NDims value must be 3 in "./4DCT/CT_1.mhd"'
new_case 'last phase with another voxel size' ''
echo 'ElementSpacing = 1 1 1' >> "$here/4DCT/CT_2.mhd"
expect 1 "doesn't have the same voxel size"
new_case 'no phases' '4DCT/CT_1.mhd 4DCT/CT_2.mhd'
expect 1 '4D-CT phases not found'
new_case 'only the second phase' '4DCT/CT_1.mhd'
expect 1 '"CT_2.mhd" would not be read'
new_case 'reference image from the phases, first phase without image data' '4DCT/CT_1.raw' "$from_phases"
expect 1 'Unable to open "./4DCT/CT_1.raw"'

new_case 'first velocity field without image data' 'Fields/Field_Ref_to_phase1.raw' "$from_reference" "$velocity"
expect 1 'Unable to open "./Fields/Field_Ref_to_phase1.raw"'
new_case 'last velocity field without image data' 'Fields/Field_Ref_to_phase2.raw' "$from_reference" "$velocity"
expect 1 'Unable to open "./Fields/Field_Ref_to_phase2.raw"'
new_case 'first velocity field with a damaged header' '' "$from_reference" "$velocity"
echo 'NDims = 2' >> "$here/Fields/Field_Ref_to_phase1.mhd"
expect 1 'NDims value must be 3 in "./Fields/Field_Ref_to_phase1.mhd"'
new_case 'first displacement field without image data' 'Fields/Field_phase1_to_Ref.raw' "$from_reference"
expect 1 'Unable to open "./Fields/Field_phase1_to_Ref.raw"'

for table in HU_Density.txt HU_Material.txt; do
  new_case "phases without $table" "$table"
  expect 1 "Unable to open \"$table\""
  new_case "phases from the reference image, without $table" "$table" "$from_reference"
  expect 1 "Unable to open \"$table\""
  new_case "3D without $table" "$table" '4D_Mode False'
  expect 1 "Unable to open \"$table\""
done
new_case '3D without the image data' '4DCT/CT_1.raw' '4D_Mode False'
expect 1 'Unable to open "4DCT/CT_1.raw"'
new_case 'phases from the reference image, without its image data' '4DCT/CT_1.raw' "$from_reference"
expect 1 'Unable to open "4DCT/CT_1.raw"'

grid_and_dvh=('Independent_scoring_grid True' 'Compute_DVH True')
new_case 'refused LET settings' '' 'LET_Calculation_Method DepositedEnergy' 'LET_In_Water True'
expect 1 'LET_In_Water needs'
new_case '3D, scoring grid with DVH' '' '4D_Mode False' "${grid_and_dvh[@]}"
expect 1 'The computation of DVH is not compatible'
new_case 'reference image from the phases, scoring grid with DVH' '' "$from_phases" "${grid_and_dvh[@]}"
expect 1 'The computation of DVH is not compatible'
new_case '3D, scoring grid with mass weighting' '' '4D_Mode False' 'Independent_scoring_grid True' 'Dose_weighting_algorithm Mass'
expect 1 'The mass weighting algorithm is not implemented'

# The shipped beam model with one damaged value.
new_case 'no beam model' '' '4D_Mode False' 'BDL_Machine_Parameter_File none.txt'
expect 1 'unable to open machine parameters'
new_case 'beam model with a damaged range shifter' '' '4D_Mode False' 'BDL_Machine_Parameter_File beam_model.txt'
sed 's/^RS_density = .*/RS_density = x/' BDL/BDL_default_DN_RangeShifter.txt > "$here/beam_model.txt"
expect 1 'Error: "x" is not a valid value'
new_case 'beam model with a damaged energy' '' "$from_phases" 'BDL_Machine_Parameter_File beam_model.txt'
sed 's/^105\.000/x/' BDL/BDL_default_DN_RangeShifter.txt > "$here/beam_model.txt"
expect 1 'Error: "x" is not a valid value for NominalEnergy'

echo "the files of this run are in $new_folder"
if [ "$failures" != 0 ]; then
  echo "FAIL: $failures of $cases cases of 4D images and refused inputs"
  exit 1
fi
echo "PASS: no memory errors in 4D, dynamic delivery, beamlets, scenarios, prompt gammas and $cases cases of 4D images and refused inputs"
