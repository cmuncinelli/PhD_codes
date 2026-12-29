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
#   Output : <WORK_DIR>/AnalysisResults_merged.root (or another name, see --output)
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
#   --output NAME   : name of the merged file inside WORK_DIR
#   --jobs N        : hadd processes (default: 1)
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
OUTPUT_NAME="AnalysisResults_merged.root"
JOBS=1

while [ $# -gt 0 ]; do
  case "$1" in
    --purge)         PURGE=1         ;;
    --allow-missing) ALLOW_MISSING=1 ;;
    --output)        OUTPUT_NAME="$2"; shift ;;
    --jobs)          JOBS="$2"; shift ;;
    -*)              echo "Error: unknown option: $1"; exit 1 ;;
    *)               WORK_DIR="${1%/}" ;;
  esac
  shift || true # An option without its value leaves nothing to shift
done

if [ -z "$WORK_DIR" ] || [ -z "$OUTPUT_NAME" ] || ! [[ "$JOBS" =~ ^[1-9][0-9]*$ ]]; then
  echo "Usage: $0 <WORK_DIR> [--purge] [--allow-missing] [--output NAME] [--jobs N]"
  exit 1
fi

if [ $PURGE -eq 1 ] && [ $ALLOW_MISSING -eq 1 ]; then
  echo "Error: --purge needs every file, so it cannot be used with --allow-missing."
  exit 1
fi

LEDGER_FILE="${WORK_DIR}/download_ledger.txt"
INPUT_DIR="${WORK_DIR}/AnalysisResults"
OUTPUT_FILE="${WORK_DIR}/${OUTPUT_NAME}"

# Number of ledger rows inside OUTPUT_FILE, written after a complete merge. This is how download_hyperloop.sh knows that
# the individual files are no longer needed, even once they are purged.
MERGED_ROWS_FILE="${WORK_DIR}/.analysis_results_merged_rows"

if [ ! -f "$LEDGER_FILE" ]; then
  echo "Error: download_ledger.txt not found in: ${WORK_DIR}"
  exit 1
fi

LEDGER_ROWS=$(grep -vc '^#' "$LEDGER_FILE" || true)

if [ -f "$OUTPUT_FILE" ] && [ "$(cat "$MERGED_ROWS_FILE" 2>/dev/null)" = "$LEDGER_ROWS" ]; then

  echo "  ${OUTPUT_NAME} already holds all ${LEDGER_ROWS} files."

else

  #############################################################################
  # List the files to merge, in ledger order, and count the missing ones
  #############################################################################
  # hadd reads the list from a file: with tens of thousands of inputs, the names no longer fit on a command line
  MERGE_LIST=$(mktemp)
  MERGE_STAGE="${WORK_DIR}/.AnalysisResults_merged_stage.root"
  PARTIAL_DIR="${WORK_DIR}/.merge_partials" # Partial files of a parallel hadd. Its own default, /tmp, may be small
  trap 'rm -rf "$MERGE_LIST" "$MERGE_STAGE" "$PARTIAL_DIR"' EXIT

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
    echo "Run the download script again, or use --allow-missing if they are lost on the grid."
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
  #   -j : number of processes, each merging a part of the list first
  #   -d : where these partial files go
  #
  # hadd writes progressively, so it writes to a temporary file first. Tested with
  # "if" because of set -e, which would exit before any message.
  #############################################################################
  HADD_OPTIONS=(-f)
  if [ "$JOBS" -gt 1 ]; then
    mkdir -p "$PARTIAL_DIR"
    HADD_OPTIONS+=(-j "$JOBS" -d "$PARTIAL_DIR")
  fi
  if ! hadd "${HADD_OPTIONS[@]}" "$MERGE_STAGE" "@${MERGE_LIST}"; then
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
