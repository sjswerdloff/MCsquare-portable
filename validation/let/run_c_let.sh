#!/bin/bash
# run_c_let.sh CASE NUCLEAR(0|1|p) METHOD(DepositedEnergy|StopPow) SEED PRIMARIES THREADS [ENGINE [TAG [EXTRA_CONFIG_LINE]]]
# Runs the C engine with LET output into let/c/work (overwritten every time), then reduces it to let/c/CASE_nucN_METHOD_sSEED.npz.
# NUCLEAR p is nuclear on with deuterons and alphas not transported (their energy is left where they are made), so that only
# protons reach the LET scorer, as in TOPAS. Run from anywhere; paths are relative to the folder above let/.
set -euo pipefail
cd "$(dirname "$0")/.."
c=$1 nuc=$2 m=$3 s=$4 n=$5 t=$6 eng=${7:-engine/MCsquare_arm64}
tag=${8:-} extra=${9:-}
o=let/c/work; out=let/c/${c}_nuc${nuc}_${m}_s${s}${tag}.npz
[ ! -e "$out" ] || { echo "refusing: $out exists" >&2; exit 3; }
mkdir -p "$o"
case $nuc in
  0) phys=("Simulate_Nuclear_Interactions False") ;;
  1) phys=("Simulate_Nuclear_Interactions True") ;;
  p) phys=("Simulate_Nuclear_Interactions True" "Simulate_Secondary_Deuterons False" "Simulate_Secondary_Alphas False") ;;
  *) echo "NUCLEAR must be 0, 1 or p" >&2; exit 2 ;;
esac
printf '%s\n' "Num_Threads $t" "RNG_Seed $s" "Num_Primaries $n" "CT_File $c/CT.mhd" "HU_Density_Conversion_File tables/HU_Density_Conversion.txt" \
  "HU_Material_Conversion_File tables/HU_Material_Conversion.txt" "BDL_Machine_Parameter_File bdl_150.txt" "BDL_Plan_File plan_150.txt" \
  "Output_Directory $o" "Dose_MHD_Output True" "LET_MHD_Output True" "LET_Calculation_Method $m" "Compute_stat_uncertainty False" "${phys[@]}" ${extra:+"$extra"} > "$o/config.txt"
MCsquare_Materials_Dir=engine/Materials nice -n 19 "$eng" "$o/config.txt" > "$o/log.txt" 2>&1
grep -q "Nbr primaries simulated: $n " "$o/log.txt" || { echo "engine did not report $n primaries" >&2; exit 4; }
# The engine does not print the method it used; analyse.py shows that the two methods give different numbers.
nice -n 19 "$HOME/connor_mcsq_perf/kindled-idc-tools/.venv/bin/python" let/reduce_c.py "$o" "$c" "$out"
echo "done $out"
