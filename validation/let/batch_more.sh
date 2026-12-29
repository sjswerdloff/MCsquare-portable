#!/bin/bash
# batch_more.sh: the follow-up runs, after batch_all.sh. Water, nuclear off. Stops at the first failure.
#   own transport (own_letd.py), 2e5 protons a seed, with the engine's cut-off of 0.5 MeV and with 0.1 MeV
#   C StopPow with E_Cut_Pro 0.1 instead of 0.5
#   TOPAS with a 0.01 mm step limit instead of 0.1, 1e5 histories a seed
set -euo pipefail
cd "$(dirname "$0")"
PY=$HOME/connor_mcsq_perf/kindled-idc-tools/.venv/bin/python
T=../engine/Materials/Water/G4_Stop_Pow.dat
mkdir -p own
for cut in 0.5 0.1; do
  name=own; [ "$cut" = 0.5 ] || name=owncut$cut
  pids=()
  for s in 1 2 3 4; do
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 nice -n 19 "$PY" own_letd.py "$s" 200000 "own/${name}_s$s.npz" "$T" pstar_water_g4.txt "$cut" > "own/${name}_s$s.log" 2>&1 &
    pids+=($!)
  done
  for p in "${pids[@]}"; do wait "$p"; done
  cat own/${name}_s?.log
done
for s in 1 2 3 4; do
  ./run_c_let.sh water 0 StopPow "$s" 10000000 12 engine/MCsquare_arm64 _cut0.1 "E_Cut_Pro 0.1"
done
for s in 1 2 3 4; do
  d=$("$PY" mk_topas_let.py water "$s" 100000 12 0 step0.01 0.01)
  ./run_topas_let.sh "$d"
  nice -n 19 "$PY" reduce_topas.py "$d" 100000 "$d.npz"
done
echo MORE DONE
