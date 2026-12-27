#!/usr/bin/env bash

###############################################################################
# Script name:
#   merge_analysis_results.sh
#
# Purpose:
#   Merges all individual AnalysisResults_N.root files downloaded from AliEN
#   into a single file using ROOT's hadd.
#
#   Input  : <WORK_DIR>/AnalysisResults/AnalysisResults_*.root
#   Output : <WORK_DIR>/AnalysisResults_merged.root
#
#   By default, nothing is merged unless every file of the ledger is on disk.
#   The individual files are kept after the merge, unless --purge is given.
#
#   If hadd fails, a previous AnalysisResults_merged.root is left untouched and
#   the individual files stay in place, so nothing has to be downloaded again.
#
# Arguments:
#   $1              : WORK_DIR -- absolute path to the per-wagon working directory
#   --purge         : delete the individual files once all of them are merged
#   --allow-missing : merge the files on disk even if some are missing (for files
#                     that are lost on the grid). Never deletes anything.
#
# Example:
#   ./merge_analysis_results.sh \
#       /home/users/cicerodm/RingPol/LHC25ae_pass2_small/ITSandTPC
#
# Dependencies:
#   hadd -- provided by the ROOT / O2 environment. Make sure the O2
#           environment is loaded before calling this script.
#
###############################################################################

# Stop on first error
set -e

###############################################################################
# Read and validate arguments
###############################################################################
WORK_DIR=""
PURGE=0
ALLOW_MISSING=0

for ARG in "$@"; do
  case "$ARG" in
    --purge)         PURGE=1         ;;
    --allow-missing) ALLOW_MISSING=1 ;;
    -*)              echo "Error: unknown option: ${ARG}"; exit 1 ;;
    *)               WORK_DIR="${ARG%/}" ;;
  esac
done

if [ -z "$WORK_DIR" ]; then
  echo "Usage: $0 <WORK_DIR> [--purge] [--allow-missing]"
  exit 1
fi

if [ $PURGE -eq 1 ] && [ $ALLOW_MISSING -eq 1 ]; then
  echo "Error: --purge needs every file, so it cannot be used with --allow-missing."
  exit 1
fi

LEDGER_FILE="${WORK_DIR}/download_ledger.txt"
INPUT_DIR="${WORK_DIR}/AnalysisResults"
OUTPUT_FILE="${WORK_DIR}/AnalysisResults_merged.root"

# Number of ledger rows inside OUTPUT_FILE, written after a complete merge. This is how download_hyperloop.sh knows that
# the individual files are no longer needed, even once they are purged.
MERGED_ROWS_FILE="${WORK_DIR}/.analysis_results_merged_rows"

if [ ! -f "$LEDGER_FILE" ]; then
  echo "Error: download_ledger.txt not found in: ${WORK_DIR}"
  exit 1
fi

LEDGER_ROWS=$(grep -vc '^#' "$LEDGER_FILE" || true)

if [ -f "$OUTPUT_FILE" ] && [ "$(cat "$MERGED_ROWS_FILE" 2>/dev/null)" = "$LEDGER_ROWS" ]; then

  echo "  AnalysisResults_merged.root already holds all ${LEDGER_ROWS} files."

else

  #############################################################################
  # List the files to merge, in ledger order, and count the missing ones
  #############################################################################
  # hadd reads the list from a file: with tens of thousands of inputs, the names no longer fit on a command line
  MERGE_LIST=$(mktemp)
  MERGE_STAGE="${WORK_DIR}/.AnalysisResults_merged_stage.root"
  trap 'rm -f "$MERGE_LIST" "$MERGE_STAGE"' EXIT

  MISSING=0
  while read -r INDEX GRID_DIRECTORY; do
    [ "$INDEX" = "#" ] && continue
    INPUT_FILE="${INPUT_DIR}/AnalysisResults_${INDEX}.root"
    if [ -f "$INPUT_FILE" ]; then
      echo "$INPUT_FILE" >> "$MERGE_LIST"
    else
      echo "  Missing: AnalysisResults_${INDEX}.root (${GRID_DIRECTORY})"
      (( MISSING += 1 ))
    fi
  done < "$LEDGER_FILE"

  if [ $MISSING -gt 0 ] && [ $ALLOW_MISSING -eq 0 ]; then
    echo "Error: ${MISSING} of ${LEDGER_ROWS} files are missing, nothing was merged."
    echo "Run download_hyperloop.sh again, or use --allow-missing if they are lost on the grid."
    exit 1
  fi

  if [ ! -s "$MERGE_LIST" ]; then
    echo "Error: No AnalysisResults_*.root files found in: ${INPUT_DIR}"
    exit 1
  fi

  echo "============================================================"
  echo "  Merging $(( LEDGER_ROWS - MISSING )) of ${LEDGER_ROWS} AnalysisResults file(s)"
  echo "  Input  : ${INPUT_DIR}/AnalysisResults_*.root"
  echo "  Output : ${OUTPUT_FILE}"
  echo "============================================================"

  #############################################################################
  # Run hadd
  #
  # hadd arguments:
  #   -f : overwrite the output file if it already exists
  #   @  : read the input files from a list
  #
  # hadd writes progressively, so it writes to a temporary file first. Tested with
  # "if" because of set -e, which would exit before any message.
  #############################################################################
  if ! hadd -f "$MERGE_STAGE" "@${MERGE_LIST}"; then
    echo ""
    echo "  [FAIL] hadd failed. The individual files are kept in: ${INPUT_DIR}"
    exit 1
  fi

  rm -f "$MERGED_ROWS_FILE"
  mv "$MERGE_STAGE" "$OUTPUT_FILE"

  echo ""
  if [ $MISSING -eq 0 ]; then
    echo "$LEDGER_ROWS" > "$MERGED_ROWS_FILE"
    echo "  [OK] hadd succeeded."
  else
    echo "  [WARNING] hadd succeeded, but ${MISSING} file(s) are NOT in the merged output."
  fi
fi

###############################################################################
# Remove the individual files, only on request
#
# Only reached with all of them merged: an incomplete merge either stopped above
# or was run with --allow-missing, which excludes --purge.
###############################################################################
if [ $PURGE -eq 1 ] && [ -d "$INPUT_DIR" ]; then
  echo "  Removing the individual files: ${INPUT_DIR}"
  rm -rf "$INPUT_DIR"
fi
