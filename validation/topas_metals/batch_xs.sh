#!/bin/bash
# batch_xs.sh: every Geant4 cross-section run of the study (PLAN.md, A2 and B), XS_PROCS processes side by side (default 18), nice 19.
#   print  bic and bert: the direct values
#   count  bic, 1e7 protons on 0.2 g/cm2 of O, Ca, Ti, Fe, Cu at the seven energies (35 runs)
#   count  bic, Cu at 200 MeV on 0.1 g/cm2: the foil is thin enough (control 3)
#   count  bert, Cu and Ti at 200 MeV: the other list through the tracking
# Results in xsout/*.txt. A run whose log exists is refused by run_xs.sh, so a second call fails instead of overwriting.
set -euo pipefail
cd "$(dirname "$0")"
./no_campaign.sh
./run_xs.sh print_bic print bic
./run_xs.sh print_bert print bert
{
  seed=1000
  for el in O Ca Ti Fe Cu; do
    for e in 100 130 150 170 200 225 250; do
      seed=$((seed + 1))
      echo "count_bic_${el}_${e} count bic $el $e 10000000 $seed 0.2"
    done
  done
  echo "count_bic_Cu_200_half count bic Cu 200 10000000 2001 0.1"
  echo "count_bert_Cu_200 count bert Cu 200 10000000 2002 0.2"
  echo "count_bert_Ti_200 count bert Ti 200 10000000 2003 0.2"
} | xargs -P "${XS_PROCS:-18}" -L 1 ./run_xs.sh
echo XS BATCH DONE
