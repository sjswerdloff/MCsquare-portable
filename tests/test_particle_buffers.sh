#!/bin/bash
# Regression test for issue #130: the engine stops, and says which particles, before it writes past the end of a list of
# particles. Usage, from the repository root:  tests/test_particle_buffers.sh COMPILE...
#
# COMPILE is the command that builds the engine, without -o. In real runs the lists never come near full (at most 61 of
# 1024, and 25 of 150), so each case builds the engine with one list made too small. The sample plan has a range shifter.
set -euo pipefail

mkdir -p test_particle_buffers_output
work="$(mktemp -d "$PWD/test_particle_buffers_output/run_XXXXXX")"
[ -d "$work" ] || { echo "FAIL: no new folder for this run"; exit 1; }

# check NAME WHOSE [CONFIG LINE]...: the engine $work/engine must end with exit code 1 and name WHOSE particles.
check() {
  local name="$1" whose="$2" rc=0
  shift 2
  mkdir "$work/$name"
  {
    grep -v '^Output_Directory' Sample_input_data/smoke_test_config.txt
    printf '%s\n' "Output_Directory $work/$name" "$@"
  } > "$work/$name.txt"
  "$work/engine" "$work/$name.txt" > "$work/$name.log" 2>&1 || rc=$?
  if [ "$rc" != 1 ] || ! grep -q "Error: $whose would overrun the particle buffer" "$work/$name.log"; then
    tail -n 20 "$work/$name.log"
    echo "FAIL: $name: exit code $rc, expected 1 and an error about $whose ($work/$name.log)"
    exit 1
  fi
  echo "PASS: $name"
}

parallel=('Beamlet_Mode True' 'Beamlet_Parallelization True')

# 16 primaries are made at a time, and one step can add 3 particles for each of the 16 that are simulated together.
# (Of the 16, a few stop in the range shifter.)
"$@" -DHADRON_BUFFER_CAPACITY=5 -o "$work/engine"
check new_particles "new particles"
check new_particles_beamlets "new particles" "${parallel[@]}"

"$@" -DHADRON_BUFFER_CAPACITY=47 -o "$work/engine"
check patient "the patient's secondaries"
check patient_beamlets "the patient's secondaries" "${parallel[@]}"

"$@" -DNEW_HADRONS_CAPACITY=63 -o "$work/engine"
check range_shifter "the range shifter's secondaries"

echo "PASS: every list of particles is checked"
