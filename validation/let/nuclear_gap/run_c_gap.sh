#!/bin/bash
# run_c_gap.sh ARM SEED PRIMARIES THREADS [ENGINE_DIR]: one C run of the nuclear-gap study, water, 150 MeV, StopPow, LET_Protons_Only.
#   ARM all   nuclear on, as the engine runs by default
#       prim  nuclear on, secondary protons not transported: the tally then holds primary protons only
#       off   nuclear off
# The tally of let_gap_diag.h goes to c/ARM_sSEED.bin; the secondary protons' tally is "all" minus "prim".
# ENGINE_DIR (default engine_diag) holds MCsquare_arm64; the run's own files go to c/work_ARM_sSEED_ENGINE_DIR.
# engine_plain writes no tally; any other ENGINE_DIR (a what-if build) writes c/ARM_sSEED_ENGINE_DIR.bin.
set -euo pipefail
cd "$(dirname "$0")"
arm=$1 s=$2 n=$3 t=$4 eng=${5:-engine_diag}
case $arm in
  all) phys=("Simulate_Nuclear_Interactions True") ;;
  prim) phys=("Simulate_Nuclear_Interactions True" "Simulate_Secondary_Protons False") ;;
  off) phys=("Simulate_Nuclear_Interactions False") ;;
  *) echo "ARM must be all, prim or off" >&2; exit 2 ;;
esac
o=c/work_${arm}_s${s}_$(basename "$eng"); out=$PWD/c/${arm}_s${s}.bin
[ ! -e "$o" ] || { echo "refusing: $o exists" >&2; exit 3; }
mkdir -p "$o"
printf '%s\n' "Num_Threads $t" "RNG_Seed $s" "Num_Primaries $n" "CT_File ../water/CT.mhd" "HU_Density_Conversion_File ../tables/HU_Density_Conversion.txt" \
  "HU_Material_Conversion_File ../tables/HU_Material_Conversion.txt" "BDL_Machine_Parameter_File ../bdl_150.txt" "BDL_Plan_File ../plan_150.txt" \
  "Output_Directory $o" "Dose_MHD_Output True" "LET_MHD_Output True" "LET_Calculation_Method StopPow" "LET_Protons_Only True" \
  "Compute_stat_uncertainty False" "${phys[@]}" > "$o/config.txt"
case $(basename "$eng") in   # only builds that hold the tally write one; a what-if build gets its own file name
  engine_diag) ;;
  engine_plain) out=/dev/null ;;
  *) out=$PWD/c/${arm}_s${s}_$(basename "$eng").bin ;;
esac
LET_GAP_DIAG_OUT=$out MCsquare_Materials_Dir=../engine/Materials nice -n 19 "$eng/MCsquare_arm64" "$o/config.txt" > "$o/log.txt" 2>&1
grep -q "Nbr primaries simulated: $n " "$o/log.txt" || { echo "engine did not report $n primaries" >&2; exit 4; }
echo "done $arm seed $s: $(grep 'MC computation time' "$o/log.txt")"
