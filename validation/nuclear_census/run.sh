#!/bin/bash
# run.sh ENGINE CASE ENERGY PRIMARIES SEED THREADS NUCLEAR OUT [extra config line ...]
# Runs one engine binary at nice 19 on a gpu-mc-step1 case (water, layered) from inside the census folder, which
# must sit in the gpu-mc-step1 folder. NUCLEAR is True or False. OUT is created under runs/. Exits non-zero if
# the engine does, or if its log lacks the line reporting the primaries simulated.
set -euo pipefail
cd "$(dirname "$0")"
engine=$1 c=$2 e=$3 n=$4 s=$5 t=$6 nuc=$7 o=runs/$8; shift 8
mkdir -p "$o"
printf '%s\n' "Num_Threads $t" "RNG_Seed $s" "Num_Primaries $n" "CT_File ../$c/CT.mhd" \
  "HU_Density_Conversion_File ../tables/HU_Density_Conversion.txt" "HU_Material_Conversion_File ../tables/HU_Material_Conversion.txt" \
  "BDL_Machine_Parameter_File ../bdl_$e.txt" "BDL_Plan_File ../plan_$e.txt" "Output_Directory $o" "Dose_MHD_Output True" \
  "Simulate_Nuclear_Interactions $nuc" "Compute_stat_uncertainty False" "$@" > "$o/config.txt"
MCsquare_Materials_Dir=../engine/Materials nice -n 19 "$engine" "$o/config.txt" > "$o/log.txt" 2>&1
grep -q 'Nbr primaries simulated' "$o/log.txt"
