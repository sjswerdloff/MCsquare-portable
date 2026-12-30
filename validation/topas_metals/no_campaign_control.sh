#!/bin/bash
# no_campaign_control.sh: shows that no_campaign.sh can give each of its three answers.
#   found      a 6 s sleep started from a folder called ctl/campaign9 inside this study's folder: exit 1 while it
#              runs, exit 0 afterwards
#   could not  a ps, then an lsof, that fails (a stand-in put first on PATH): exit 2 with the stand-in's own error.
#   look       Three stand-ins: ps failing; lsof failing with a message; lsof printing nothing and exiting 1, which
#              is what a real lsof does when it finds nothing.
set -uo pipefail
cd "$(dirname "$0")" || exit 2
mkdir -p ctl/campaign9 ctl/bad_ps ctl/bad_lsof ctl/empty_lsof
printf '#!/bin/bash\necho "stand-in ps: cannot list processes" >&2\nexit 1\n' > ctl/bad_ps/ps
printf '#!/bin/bash\necho "stand-in lsof: cannot open /dev/kmem" >&2\nexit 1\n' > ctl/bad_lsof/lsof
printf '#!/bin/bash\nexit 1\n' > ctl/empty_lsof/lsof
chmod +x ctl/bad_ps/ps ctl/bad_lsof/lsof ctl/empty_lsof/lsof

(cd ctl/campaign9 && exec sleep 6) &
sleep 1
./no_campaign.sh > /dev/null; during=$?
wait
./no_campaign.sh > /dev/null; after=$?
echo "while a process ran in ctl/campaign9: exit $during (expected 1); afterwards: exit $after (expected 0)"
ok=0
{ [ "$during" -eq 1 ] && [ "$after" -eq 0 ]; } || ok=1
for stand_in in bad_ps bad_lsof empty_lsof; do
  message=$(PATH="$PWD/ctl/$stand_in:$PATH" ./no_campaign.sh 2>&1 > /dev/null); rc=$?
  echo "with ctl/$stand_in first on PATH: exit $rc (expected 2): $message"
  { [ "$rc" -eq 2 ] && [[ "$message" == *"COULD NOT LOOK"* ]]; } || ok=1
done
exit "$ok"
