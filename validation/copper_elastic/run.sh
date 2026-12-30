#!/bin/bash
# run.sh ENGINE CASE PRIMARIES SEED THREADS OUT [extra config line ...]
# One run at nice 19 of a case made by make_cases.py (slab, edge, water), 200 MeV, nuclear on. Exits non-zero if the
# engine does or if its log lacks the line reporting the primaries simulated.
set -euo pipefail
S=$(cd "$(dirname "$0")" && pwd)
W=${MCSQUARE_REPO:?set MCSQUARE_REPO to the repository root}
engine=$1 c=$2 n=$3 s=$4 t=$5 o=$S/runs/$6; shift 6
mkdir -p "$o"
printf '%s\n' "Num_Threads $t" "RNG_Seed $s" "Num_Primaries $n" "CT_File $S/cases/$c/water.mhd" \
  "HU_Density_Conversion_File $S/scanner/HU_Density_Conversion.txt" \
  "HU_Material_Conversion_File $S/scanner/HU_Material_Conversion.txt" \
  "BDL_Machine_Parameter_File $S/cases/$c/bdl_E200.txt" "BDL_Plan_File $S/cases/$c/plan_E200.txt" "Output_Directory $o" \
  "Dose_MHD_Output True" "Energy_MHD_Output True" "Simulate_Nuclear_Interactions True" "Compute_stat_uncertainty False" "$@" > "$o/config.txt"
cd "$o"
MCsquare_Materials_Dir=$W/Materials nice -n 19 "$engine" "$o/config.txt" > "$o/log.txt" 2>&1
grep -q 'Nbr primaries simulated' "$o/log.txt"
