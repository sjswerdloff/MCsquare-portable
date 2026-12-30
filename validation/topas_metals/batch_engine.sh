#!/bin/bash
# batch_engine.sh TREE FIRST_SEED LAST_SEED [MATERIALS_DIR SUFFIX]: the engine runs of the study (the report used seeds
# 201 to 210), one at a time, 4 threads, nice 19: arms line and hold, cases slab and water, 1e6 primaries.
# TREE is the copy of main that build_engines.sh used (for Materials/ and validation/copper_elastic/scanner).
# With MATERIALS_DIR and SUFFIX (the what-if of mk_brass_sp.py: "$PWD/materials_sp" SP) the engines read that
# materials folder instead, only the slab is run, and the arms are called lineSP and holdSP.
# Each run writes into runs_c/cur_ARM (overwritten by the next); its reduced energy is kept in
# results/c_ARM_CASE_sSEED.npz. Skips a run whose result exists.
set -euo pipefail
tree=$1; here=$(cd "$(dirname "$0")" && pwd)
materials=${4:-$tree/Materials}; suffix=${5:-}
cases="slab water"; [ -z "$suffix" ] || cases="slab"
PY=$HOME/connor_mcsq_perf/kindled-idc-tools/.venv/bin/python
cd "$here"
mkdir -p results runs_c
[ -d cases ] || PYTHONPATH=$tree/validation "$PY" "$tree/validation/copper_elastic/make_cases.py" "$here/cases"
cd "$here"
for seed in $(seq "$2" "$3"); do
  ./no_campaign.sh
  for c in $cases; do
    for arm in line hold; do
      tag="c_${arm}${suffix}_${c}_s$seed"
      [ ! -f "results/$tag.npz" ] || continue
      o=$here/runs_c/cur_$arm$suffix
      mkdir -p "$o"
      printf '%s\n' "Num_Threads 4" "RNG_Seed $seed" "Num_Primaries 1000000" "CT_File $here/cases/$c/water.mhd" \
        "HU_Density_Conversion_File $tree/validation/copper_elastic/scanner/HU_Density_Conversion.txt" \
        "HU_Material_Conversion_File $tree/validation/copper_elastic/scanner/HU_Material_Conversion.txt" \
        "BDL_Machine_Parameter_File $here/cases/$c/bdl_E200.txt" "BDL_Plan_File $here/cases/$c/plan_E200.txt" "Output_Directory $o" \
        "Dose_MHD_Output True" "Energy_MHD_Output True" "Simulate_Nuclear_Interactions True" "Compute_stat_uncertainty False" > "$o/config.txt"
      ( cd "$o" && MCsquare_Materials_Dir=$materials nice -n 19 "$here/engine_$arm/MCsquare_arm64" "$o/config.txt" > "$o/log.txt" 2>&1 )
      grep -q 'Nbr primaries simulated: 1000000 ' "$o/log.txt" || { echo "engine did not report 1000000 primaries: $tag" >&2; exit 4; }
      nice -n 19 "$PY" reduce.py engine "$o" "results/$tag.npz"
    done
  done
  echo "seed $seed done $(date +%T)"
done
echo ENGINE BATCH DONE
