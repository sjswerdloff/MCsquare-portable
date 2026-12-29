#!/bin/bash
# run_slow_ions.sh VARIANT CASE NUCLEAR(0|1) SEED [TAG [EXTRA_CONFIG_LINE]]
# One C run for the slow-ion LET work (issue #147): engine let_slow_ions/build/VARIANT/MCsquare_arm64, StopPow, 1e7 primaries,
# 7 threads, reduced by let/reduce_c.py to let_slow_ions/c/CASE_nucN_sSEED_VARIANT[TAG].npz.
# VARIANT: A = before (e0a2829f); B = ordinary slow steps from the integral, alphas still charge 2 (fix 1 alone);
# C = the alpha's last step from ASTAR, ordinary steps as before (fix 2 alone); D = the change as committed.
# Every variant uses the same threads and seed, so nearly all histories are shared and the LET differences can be paired.
# (Not all: with 7 threads the engine is not bit-reproducible. The dose identity is proved with 1 thread, dose_identity_slow_ions.sh.)
set -euo pipefail
cd "$(dirname "$0")/.."
v=$1 c=$2 nuc=$3 s=$4 tag=${5:-} extra=${6:-}
n=10000000; o=let_slow_ions/work; out=let_slow_ions/c/${c}_nuc${nuc}_s${s}_${v}${tag}.npz
[ ! -e "$out" ] || { echo "refusing: $out exists" >&2; exit 3; }
mkdir -p "$o" let_slow_ions/c
case $nuc in 0) phys="Simulate_Nuclear_Interactions False" ;; 1) phys="Simulate_Nuclear_Interactions True" ;; *) exit 2 ;; esac
printf '%s\n' "Num_Threads 7" "RNG_Seed $s" "Num_Primaries $n" "CT_File $c/CT.mhd" "HU_Density_Conversion_File tables/HU_Density_Conversion.txt" \
  "HU_Material_Conversion_File tables/HU_Material_Conversion.txt" "BDL_Machine_Parameter_File bdl_150.txt" "BDL_Plan_File plan_150.txt" \
  "Output_Directory $o" "Dose_MHD_Output True" "LET_MHD_Output True" "LET_Calculation_Method StopPow" "Compute_stat_uncertainty False" "$phys" ${extra:+"$extra"} > "$o/config.txt"
MCsquare_Materials_Dir=engine/Materials nice -n 19 "let_slow_ions/build/$v/MCsquare_arm64" "$o/config.txt" > "$o/log.txt" 2>&1
grep -q "Nbr primaries simulated: $n " "$o/log.txt" || { echo "engine did not report $n primaries" >&2; exit 4; }
nice -n 19 "$HOME/connor_mcsq_perf/kindled-idc-tools/.venv/bin/python" let/reduce_c.py "$o" "$c" "$out"
echo "done $out"
