#!/usr/bin/env bash

###############################################################################
# Script name:
#   align_registry.sh
#
# Purpose:
#   Lines up the columns of the train registries, so that a new row can be typed
#   with single spaces. Only the spaces between columns change: comments, blank
#   lines, the order of the rows and OBSERVATIONS stay as they are.
#
# Usage:
#   ./align_registry.sh [REGISTRY ...]
#
#   Without arguments: DerivedDataHY/train_registry.conf and
#   ConsumerResultsHY/consumer_registry.conf.
#
###############################################################################

# Stop on first error
set -e

COMMON_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REGISTRIES=("$@")
if [ ${#REGISTRIES[@]} -eq 0 ]; then
  REGISTRIES=("${COMMON_DIR}/../DerivedDataHY/train_registry.conf" "${COMMON_DIR}/../ConsumerResultsHY/consumer_registry.conf")
fi

ALIGNED=$(mktemp)
trap 'rm -f "$ALIGNED"' EXIT

for REGISTRY in "${REGISTRIES[@]}"; do
  # The file is read twice: first for the width of each column, then to print it. The line of column names is a comment,
  # "# TRAIN_RUN_ID  DATASET_NAME ...", whose "# TRAIN_RUN_ID" counts as one field.
  awk '
    function split_row(line,    i) {
      header = (line ~ /^# TRAIN_RUN_ID +DATASET_NAME/)
      if (header) sub(/^# /, "#\001", line)
      for (i = 1; i <= 6 && match(line, /[^ \t]+/); ++i) {
        field[i] = substr(line, RSTART, RLENGTH)
        line = substr(line, RSTART + RLENGTH)
      }
      nFields = i - 1
      if (header) sub(/\001/, " ", field[1])
      sub(/^[ \t]+/, "", line); sub(/[ \t]+$/, "", line)
      observations = line
    }
    /^[ \t]*$/ || (/^[ \t]*#/ && !/^# TRAIN_RUN_ID +DATASET_NAME/) { if (NR != FNR) print; next }
    { split_row($0) }
    NR == FNR { for (i = 1; i <= nFields; ++i) if (length(field[i]) > width[i]) width[i] = length(field[i]); next }
    {
      out = ""
      for (i = 1; i <= nFields; ++i) out = out sprintf("%-" (width[i] + 2) "s", field[i])
      out = out observations
      sub(/ +$/, "", out)
      print out
    }
  ' "$REGISTRY" "$REGISTRY" > "$ALIGNED"

  # Nothing but spaces may differ
  if [ "$(tr -d ' \t' < "$REGISTRY")" != "$(tr -d ' \t' < "$ALIGNED")" ]; then
    echo "Error: aligning ${REGISTRY} would change more than its spaces. Left as it was."
    exit 1
  fi
  if cmp -s "$REGISTRY" "$ALIGNED"; then
    echo "Already aligned: $(realpath "$REGISTRY")"
  else
    cat "$ALIGNED" > "$REGISTRY"
    echo "Aligned: $(realpath "$REGISTRY")"
  fi
done
