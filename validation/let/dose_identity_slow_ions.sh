#!/bin/bash
# dose_identity_slow_ions.sh: the slow-ion LET change (issue #147) must not change the dose. Runs the engine before it
# (let_slow_ions/build/A, e0a2829f) and after it (build/D) with 1 thread and the same seed, and compares Dose.raw byte for byte.
# Cases: water and layered; nuclear off and on; LET off, LET on (StopPow), LET on with both options.
# Last line of each case: SAME or DIFFERENT. A control with another seed must say DIFFERENT. Exit 0 only if all is as it should be.
set -euo pipefail
cd "$(dirname "$0")/.."
N=200000; bad=0
run() {  # run ENGINE OUT SEED CASE NUCLEAR LET_LINES...
  local eng=$1 o=$2 seed=$3 c=$4 nuc=$5; shift 5
  mkdir -p "$o"
  printf '%s\n' "Num_Threads 1" "RNG_Seed $seed" "Num_Primaries $N" "CT_File $c/CT.mhd" "HU_Density_Conversion_File tables/HU_Density_Conversion.txt" \
    "HU_Material_Conversion_File tables/HU_Material_Conversion.txt" "BDL_Machine_Parameter_File bdl_150.txt" "BDL_Plan_File plan_150.txt" \
    "Output_Directory $o" "Dose_MHD_Output True" "Compute_stat_uncertainty False" "Simulate_Nuclear_Interactions $nuc" "$@" > "$o/config.txt"
  MCsquare_Materials_Dir=engine/Materials nice -n 19 "$eng" "$o/config.txt" > "$o/log.txt" 2>&1
  grep -q "Nbr primaries simulated: $N " "$o/log.txt" || { echo "engine failed in $o" >&2; exit 4; }
}
for c in water layered; do
  for nuc in False True; do
    for let in off on options; do
      old=(); new=()
      [ "$let" = off ] || { old=("LET_MHD_Output True" "LET_Calculation_Method StopPow"); new=("${old[@]}"); }
      [ "$let" != options ] || new+=("LET_In_Water True" "LET_Protons_Only True")
      run let_slow_ions/build/A/MCsquare_arm64 let_slow_ions/id_old 7 "$c" "$nuc" ${old[@]+"${old[@]}"}
      run let_slow_ions/build/D/MCsquare_arm64 let_slow_ions/id_new 7 "$c" "$nuc" ${new[@]+"${new[@]}"}
      if cmp -s let_slow_ions/id_old/Dose.raw let_slow_ions/id_new/Dose.raw; then r=SAME; else r=DIFFERENT; bad=1; fi
      echo "$c nuclear $nuc LET $let: Dose.raw $r  ($(shasum -a 256 let_slow_ions/id_new/Dose.raw | cut -c1-16))"
    done
  done
done
run let_slow_ions/build/D/MCsquare_arm64 let_slow_ions/id_new 8 water True
if cmp -s let_slow_ions/id_old/Dose.raw let_slow_ions/id_new/Dose.raw; then echo "control, other seed: SAME (the comparison cannot see a difference)"; bad=1; else echo "control, other seed and case: DIFFERENT, as it must be"; fi
exit $bad
