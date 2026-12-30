#!/bin/bash
# no_campaign_control.sh: shows that no_campaign.sh can say "found". Starts a 6 s sleep from a folder called
# ctl/campaign9 inside this study's folder and expects no_campaign.sh to exit 1 while it runs and 0 afterwards.
set -uo pipefail
cd "$(dirname "$0")" || exit 2
mkdir -p ctl/campaign9
(cd ctl/campaign9 && exec sleep 6) &
sleep 1
./no_campaign.sh > /dev/null; during=$?
wait
./no_campaign.sh > /dev/null; after=$?
echo "while a process ran in ctl/campaign9: exit $during (expected 1); afterwards: exit $after (expected 0)"
[ "$during" -eq 1 ] && [ "$after" -eq 0 ]
