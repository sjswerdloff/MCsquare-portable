#!/bin/bash
# run.sh ENGINE ENERGY PRIMARIES SEED THREADS NUCLEAR OUT [extra config line ...]
# One run at nice 19 on the water case of that energy. NUCLEAR is True or False. Exits non-zero if the engine does
# or if its log lacks the line reporting the primaries simulated.
set -euo pipefail
S=$(cd "$(dirname "$0")" && pwd)
W=${MCSQUARE_REPO:?set MCSQUARE_REPO to the repository root}
engine=$1 e=$2 n=$3 s=$4 t=$5 nuc=$6 o=$S/runs/$7; shift 7
mkdir -p "$o"
printf '%s\n' "Num_Threads $t" "RNG_Seed $s" "Num_Primaries $n" "CT_File $S/case_$e/water.mhd" \
  "HU_Density_Conversion_File $W/Scanners/Water_Phantom/HU_Density_Conversion.txt" \
  "HU_Material_Conversion_File $W/Scanners/Water_Phantom/HU_Material_Conversion.txt" \
  "BDL_Machine_Parameter_File $S/case_$e/bdl_E$e.txt" "BDL_Plan_File $S/case_$e/plan_E$e.txt" "Output_Directory $o" \
  "Dose_MHD_Output True" "Simulate_Nuclear_Interactions $nuc" "Compute_stat_uncertainty False" "$@" > "$o/config.txt"
cd "$o"
MCsquare_Materials_Dir=$W/Materials nice -n 19 "$engine" "$o/config.txt" > "$o/log.txt" 2>&1
grep -q 'Nbr primaries simulated' "$o/log.txt"
