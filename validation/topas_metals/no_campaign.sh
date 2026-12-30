#!/bin/bash
# no_campaign.sh: is a process on this host running from, or naming a file in, a campaign folder
# (campaign1/, campaign2/, or a script called campaign*.sh or campaign*.py)?
#   exit 0  none found, and both listings were read
#   exit 1  found: they are listed
#   exit 2  could not look: ps or lsof failed. Its own error is printed. This is never "none found".
# Run before every batch of this study: a formal test started there has priority, and this study then stops
# (any non-zero exit stops a batch).
# A shell whose command line only mentions the word (a message being written, say) is not counted.
#
# How a failed listing is told from an empty one: each listing must contain this script's own process.
# ps must also exit 0. lsof exits 1 both when it fails and when some process could not be read, so its exit
# code is not used; a listing without our own working directory is a failure.
# Error messages are read into the listing itself, so no temporary file is needed. On a failure its last lines are printed.
set -uo pipefail

all=$(ps -axo pid=,command= 2>&1); rc=$?
if [ "$rc" -ne 0 ] || ! grep -q -E "^ *$$ " <<< "$all"; then
  echo "no_campaign.sh: COULD NOT LOOK: ps exit $rc (0 means its listing lacked our own process): $(tail -n 3 <<< "$all")" >&2
  exit 2
fi
found=$(grep -E 'campaign[0-9]*(/|[A-Za-z_]*\.(sh|py))' <<< "$all" | grep -v -E 'grep -E|no_campaign(_control)?\.sh')

dirs=$(lsof -d cwd 2>&1); rc=$?
if ! grep -q -E "^[^ ]+ +$$ " <<< "$dirs"; then
  echo "no_campaign.sh: COULD NOT LOOK: lsof exit $rc, own working directory not listed: $(tail -n 3 <<< "$dirs")" >&2
  exit 2
fi
cwds=$(grep -E 'campaign[0-9]*(/|$)' <<< "$dirs")   # any process working in such a folder

if [ -n "$found$cwds" ]; then
  printf 'CAMPAIGN PROCESS FOUND\n%s\n%s\n' "$found" "$cwds"
  exit 1
fi
echo "no campaign process, $(date +%T), load $(sysctl -n vm.loadavg)"
