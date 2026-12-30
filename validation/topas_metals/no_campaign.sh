#!/bin/bash
# no_campaign.sh: exits 0 if no process on this host runs from, or names a file in, a campaign folder
# (campaign1/, campaign2/, or a script called campaign*.sh or campaign*.py); exits 1 and lists them otherwise.
# Run before every batch of this study: a formal test started there has priority, and this study then stops.
# A shell whose command line only mentions the word (a message being written, say) is not counted.
set -uo pipefail
found=$(ps -axo pid=,command= | grep -E 'campaign[0-9]*(/|[A-Za-z_]*\.(sh|py))' | grep -v -E 'grep -E|no_campaign(_control)?\.sh' || true)
cwds=$(lsof -d cwd 2> /dev/null | grep -E 'campaign[0-9]*(/|$)' || true)   # any process working in such a folder
if [ -n "$found$cwds" ]; then
  printf 'CAMPAIGN PROCESS FOUND\n%s\n%s\n' "$found" "$cwds"
  exit 1
fi
echo "no campaign process, $(date +%T), load $(sysctl -n vm.loadavg)"
