#!/bin/bash
# batch_nuc_fine.sh: TOPAS, water, nuclear on, 0.01 mm step limit, 1e5 histories a seed, 4 seeds.
set -euo pipefail
cd "$(dirname "$0")"
PY=$HOME/connor_mcsq_perf/kindled-idc-tools/.venv/bin/python
for s in 1 2 3 4; do
  d=$("$PY" mk_topas_let.py water "$s" 100000 12 1 step0.01 0.01)
  ./run_topas_let.sh "$d"
  nice -n 19 "$PY" reduce_topas.py "$d" 100000 "$d.npz"
done
echo NUC FINE DONE
