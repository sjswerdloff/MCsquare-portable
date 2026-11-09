#!/usr/bin/env bash
# Refuse a job on the HP's WSL2 runner when D: has less than the floor free (#62).
#
# D: holds the WSL virtual disk (D:\wsl\Ubuntu-24.04\ext4.vhdx since 9 Nov 2026). The vhdx grows whenever Linux writes
# a block it has never used, and when the drive under it fills, the Linux filesystem goes read-only, which stops every
# Linux job on the HP. sjswerdloff, 9 Nov 2026: "leave 40 GB free on D: (refuse at below 40 GB)".
#
# Usage: hp-d-floor.sh [FLOOR_GB]   (default 40). Exit 0 at or above the floor, 1 below it or when D: cannot be read.
set -euo pipefail

floor_gb="${1:-40}"
mount=/mnt/d

if ! [[ "$floor_gb" =~ ^[0-9]+$ ]]; then
  echo "::error::floor must be whole GB, got '$floor_gb'"
  exit 1
fi
# Fail closed: a D: that can't be read must not pass as "enough space".
if ! mountpoint -q "$mount"; then
  echo "::error::$mount is not mounted, so D: free space can't be checked: refusing"
  exit 1
fi

free_kb="$(df -Pk "$mount" | awk 'NR == 2 { print $4 }')"
if ! [[ "$free_kb" =~ ^[0-9]+$ ]]; then
  echo "::error::could not read free space on $mount (got '$free_kb'): refusing"
  exit 1
fi
floor_kb=$((floor_gb * 1024 * 1024))
free_gb="$(awk -v k="$free_kb" 'BEGIN { printf "%.1f", k / 1048576 }')"

echo "D: ($mount) free: $free_gb GB; floor: $floor_gb GB"
df -h "$mount" /
if [ "$free_kb" -lt "$floor_kb" ]; then
  echo "::error::D: has $free_gb GB free, below the $floor_gb GB floor: refusing (#62)"
  exit 1
fi
