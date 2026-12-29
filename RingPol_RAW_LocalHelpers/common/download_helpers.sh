#!/usr/bin/env bash

###############################################################################
# Script name:
#   download_helpers.sh
#
# Purpose:
#   Small functions shared by the two download orchestrators,
#   DerivedDataHY/download_hyperloop.sh and
#   ConsumerResultsHY/download_consumer_results.sh. Not meant to be run: they
#   source it.
#
###############################################################################

# require_alien_paths <WORK_DIR>: alien_paths.txt must have been filled in
require_alien_paths() {
  if ! grep -qE '[^[:space:]]' "$1/alien_paths.txt"; then
    echo "Error: alien_paths.txt exists but appears to be empty: $1/alien_paths.txt"
    echo "Fill it with the AliEN directory paths from the Hyperloop interface."
    return 1
  fi
}

# lock_downloads <WORK_DIR>: one download at a time per wagon
#
# A second instance would empty the staging folder of the first one. The lock is
# released by the system when the calling script ends, however it ends.
lock_downloads() {
  exec 9> "$1/.download.lock"
  if ! flock -n 9; then
    echo "Error: another download is already running for: $1"
    return 1
  fi
}

# count_files <DIR> <FILE_PREFIX>: files of one type on disk
# Only complete files have their final name (see download_files.sh)
count_files() {
  find "$1" -maxdepth 1 -name "$2_*.root" 2>/dev/null | wc -l
}

# pct <COUNT> <TOTAL>: "NNN (PP.PP%)"
pct() {
  if [ "$2" -eq 0 ]; then
    echo "$1 (N/A)"
  else
    LC_NUMERIC=C awk -v count="$1" -v total="$2" 'BEGIN { printf "%d (%.2f%%)", count, count * 100 / total }'
  fi
}

# print_metrics <NAME> <LEDGER_ROWS> <COUNT_BEFORE> <COUNT_AFTER>: the summary of one file type
#   Total listed  : rows of the ledger
#   Already had   : files that were on disk before this run
#   Newly fetched : files downloaded in this run
#   Remaining     : files that still need to be downloaded
print_metrics() {
  echo "  $1 files"
  echo "  ---------------------"
  printf "  %-20s : %s\n" "Total listed"   "$(pct "$2"             "$2")"
  printf "  %-20s : %s\n" "Already had"    "$(pct "$3"             "$2")"
  printf "  %-20s : %s\n" "Newly fetched"  "$(pct "$(( $4 - $3 ))" "$2")"
  printf "  %-20s : %s\n" "Remaining"      "$(pct "$(( $2 - $4 ))" "$2")"
  echo ""
}
