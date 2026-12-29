#!/usr/bin/env bash

###############################################################################
# Script name:
#   download_hyperloop.sh
#
# Purpose:
#   Orchestrates the full download pipeline for one Hyperloop train run.
#   Given a train run ID, it:
#
#     1. Looks up the dataset name and wagon shortname in the registry.
#     2. Reads <WORK_DIR>/alien_paths.txt, uses alien_ls to discover all output
#        folders and adds the new ones to <WORK_DIR>/download_ledger.txt
#        (convert_alien_paths.sh).
#     3. Downloads all AO2D files into <WORK_DIR>/AO2Ds/.
#     4. Downloads all AnalysisResults files into <WORK_DIR>/AnalysisResults/.
#     5. Generates the O2 input file list (input_data_storage.txt).
#     6. Merges the AnalysisResults files into a single
#        AnalysisResults_merged.root, if none is missing.
#     7. Writes a human-readable download summary log to <WORK_DIR>.
#
#   Safe to interrupt (Ctrl+C) and to re-run at any time: only the files that
#   are not on disk yet are downloaded.
#
#   Runs only on the machine that stores the train (HOST column of the registry).
#
# Usage:
#   ./download_hyperloop.sh [OPTIONS] <TRAIN_RUN_ID> [REGISTRY]
#
#   REGISTRY is optional. If omitted, the script uses the 'train_registry.conf'
#   located in the same directory as this script.
#
# Options:
#   -h, --help       Show usage
#   -j, --jobs N     Files downloaded at once (default: see download_files.sh)
#   --slow-download  No lower limit on the speed of a download (see download_files.sh)
#   --purge          Delete the individual AnalysisResults files once all of them
#                    are downloaded and merged (default: keep them)
#
# Example:
#   ./download_hyperloop.sh 634083
#
# Exit codes:
#   0 : everything is downloaded and merged
#   1 : error, or something is still incomplete (see the summary)
#
# Before running:
#   - Register the train run in train_registry.conf.
#   - Run "./init_wagon_structure.sh <TRAIN_RUN_ID>" to create the folder tree.
#   - Fill in <WORK_DIR>/alien_paths.txt with the comma-separated list of
#     AliEN directory paths copied from the Hyperloop interface.
#
###############################################################################

# Stop execution on first error
set -e

###############################################################################
# Absolute path to this script's directory (the DerivedDataHY repo folder)
###############################################################################
FRAMEWORK_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

###############################################################################
# Paths to helper scripts and registry (all absolute)
###############################################################################
COMMON_DIR="${FRAMEWORK_DIR}/../common"
CONVERT_ALIEN_SCRIPT="${COMMON_DIR}/convert_alien_paths.sh"
GEN_PATHS_SCRIPT="${FRAMEWORK_DIR}/gen_input_paths.sh"
DOWNLOAD_SCRIPT="${COMMON_DIR}/download_files.sh"
MERGE_SCRIPT="${COMMON_DIR}/merge_analysis_results.sh"
DEFAULT_REGISTRY="${FRAMEWORK_DIR}/train_registry.conf"

source "${COMMON_DIR}/train_registry.sh"
source "${COMMON_DIR}/download_helpers.sh"

###############################################################################
# Read arguments
###############################################################################
usage() {
  echo "Usage: $0 [-j N] [--slow-download] [--purge] <TRAIN_RUN_ID> [REGISTRY]"
  echo "Example: $0 634083"
  echo ""
  echo "  -j, --jobs N : files downloaded at once (default: see download_files.sh)"
  echo "  --slow-download : no lower limit on the speed of a download"
  echo "  --purge      : delete the individual AnalysisResults files once all are merged"
  echo "  REGISTRY     : registry file (default: ${DEFAULT_REGISTRY})"
}

PARALLEL_FILES=""
SLOW_OPTION=()
PURGE_OPTION=()
POSITIONAL=()

while [ $# -gt 0 ]; do
  case "$1" in
    -h|--help) usage; exit 0 ;;
    -j|--jobs) PARALLEL_FILES="$2"; shift ;;
    --slow-download) SLOW_OPTION=(--slow-download) ;;
    --purge)   PURGE_OPTION=(--purge) ;;
    -*)        echo "Error: unknown option: $1"; usage; exit 1 ;;
    *)         POSITIONAL+=("$1") ;;
  esac
  shift || true # "-j" as the last argument leaves nothing to shift
done

TRAIN_RUN_ID="${POSITIONAL[0]}"
REGISTRY="${POSITIONAL[1]:-$DEFAULT_REGISTRY}"

if [ -z "$TRAIN_RUN_ID" ]; then
  usage
  exit 1
fi

###############################################################################
# Verify all helper scripts and registry exist
###############################################################################
for REQUIRED in "$CONVERT_ALIEN_SCRIPT" "$GEN_PATHS_SCRIPT" \
                "$DOWNLOAD_SCRIPT" "$MERGE_SCRIPT" "$REGISTRY"; do
  if [ ! -f "$REQUIRED" ]; then
    echo "Error: Required file not found: ${REQUIRED}"
    exit 1
  fi
done

###############################################################################
# Look up the train run in the registry
###############################################################################
read_registry "$REGISTRY" || exit 1
find_train "$TRAIN_RUN_ID" || exit 1

DATASET_NAME="${REG_DATASETS[$REG_ROW]}"
WAGON_SHORTNAME="${REG_WAGONS[$REG_ROW]}"
WORK_DIR="${REG_DIRS[$REG_ROW]}"

if [ "${REG_HOSTS[$REG_ROW]}" != "$THIS_HOST" ]; then
  echo "Error: train ${TRAIN_RUN_ID} is stored on ${REG_HOSTS[$REG_ROW]}, and this is ${THIS_HOST}. Run this script there."
  exit 1
fi

echo "============================================================"
echo "  Train run ID   : ${TRAIN_RUN_ID}"
echo "  Dataset        : ${DATASET_NAME}"
echo "  Wagon          : ${WAGON_SHORTNAME}"
echo "  Working dir    : ${WORK_DIR}"
echo "============================================================"

###############################################################################
# Sanity checks
###############################################################################
if [ ! -f "${WORK_DIR}/alien_paths.txt" ]; then
  echo "Error: alien_paths.txt not found in: ${WORK_DIR}"
  echo "Run './init_wagon_structure.sh ${TRAIN_RUN_ID}', then fill it with the AliEN directory paths from the Hyperloop interface."
  exit 1
fi

check_folder_train "${WORK_DIR}/.initialized_consumer" "$TRAIN_RUN_ID" || exit 1

require_alien_paths "$WORK_DIR" || exit 1
lock_downloads "$WORK_DIR" || exit 1

# Ctrl+C: download_files.sh cleans up after itself, then this script stops too
trap 'echo "Interrupted."; exit 130' INT TERM HUP

LEDGER_FILE="${WORK_DIR}/download_ledger.txt"

###############################################################################
# Step 1: Discover the grid folders via alien_ls, and update the ledger
###############################################################################
echo ""
echo "[Step 1] Updating the ledger via alien_ls..."
LISTING_STATUS="OK"
"$CONVERT_ALIEN_SCRIPT" "$WORK_DIR" || {
  # 3: some paths could not be listed. The others can still be downloaded.
  [ $? -eq 3 ] || exit 1
  LISTING_STATUS="INCOMPLETE (some paths of alien_paths.txt could not be listed, see Step 1)"
}

LEDGER_ROWS=$(grep -vc '^#' "$LEDGER_FILE" || true)

AOD_BEFORE=$(count_files "${WORK_DIR}/AO2Ds" "AO2D")
AR_BEFORE=$(count_files "${WORK_DIR}/AnalysisResults" "AnalysisResults")

###############################################################################
# Step 2: Download AO2D files into AO2Ds/
#
# Files still missing (exit code 1) do not stop the script: the summary reports
# them. An interrupt (130) does. The same holds for Step 3.
###############################################################################
echo ""
echo "[Step 2] Downloading AO2D files..."
"$DOWNLOAD_SCRIPT" "$LEDGER_FILE" "${WORK_DIR}/AO2Ds" "AO2D" "$PARALLEL_FILES" "${SLOW_OPTION[@]}" || [ $? -ne 130 ] || exit 130

###############################################################################
# Step 3: Download AnalysisResults files into AnalysisResults/
#
# Not needed if all of them are already merged, in particular after a --purge
# (merge_analysis_results.sh records the number of ledger rows it merged).
###############################################################################
echo ""
echo "[Step 3] Downloading AnalysisResults files..."
AR_MERGED_ROWS=$(cat "${WORK_DIR}/.analysis_results_merged_rows" 2>/dev/null || true)
if [ -f "${WORK_DIR}/AnalysisResults_merged.root" ] && [ "$AR_MERGED_ROWS" = "$LEDGER_ROWS" ]; then
  echo "  All ${LEDGER_ROWS} files are already in AnalysisResults_merged.root."
  AR_BEFORE=$LEDGER_ROWS
  AR_AFTER=$LEDGER_ROWS
else
  "$DOWNLOAD_SCRIPT" "$LEDGER_FILE" "${WORK_DIR}/AnalysisResults" "AnalysisResults" "$PARALLEL_FILES" "${SLOW_OPTION[@]}" || [ $? -ne 130 ] || exit 130
  AR_AFTER=$(count_files "${WORK_DIR}/AnalysisResults" "AnalysisResults")
fi

###############################################################################
# Step 4: Generate O2 input file list
###############################################################################
echo ""
echo "[Step 4] Generating O2 input list (${LEDGER_ROWS} files)..."
"$GEN_PATHS_SCRIPT" "$WORK_DIR" "$LEDGER_ROWS"

###############################################################################
# Step 5: Merge AnalysisResults
###############################################################################
echo ""
echo "[Step 5] Merging AnalysisResults files..."
if [ "$AR_AFTER" -lt "$LEDGER_ROWS" ]; then
  MERGE_STATUS="SKIPPED ($(( LEDGER_ROWS - AR_AFTER )) AnalysisResults file(s) missing)"
  echo "  ${MERGE_STATUS}"
elif "$MERGE_SCRIPT" "$WORK_DIR" "${PURGE_OPTION[@]}"; then
  MERGE_STATUS="OK"
else
  MERGE_STATUS="FAILED (see Step 5)"
fi

###############################################################################
# Step 6: Write download summary log
#
# Writes a human-readable report to a timestamped log file in WORK_DIR, from
# the files on disk before and after the downloads.
###############################################################################
echo ""
echo "[Step 6] Writing download summary log..."

AOD_AFTER=$(count_files "${WORK_DIR}/AO2Ds" "AO2D")

TIMESTAMP="$(date '+%Y-%m-%d %H:%M:%S')"
TIMESTAMP_FILE="$(date '+%Y%m%d_%H%M%S')"
LOG_FILE="${WORK_DIR}/download_summary_${TIMESTAMP_FILE}.log"

TOTAL_REMAINING=$(( LEDGER_ROWS - AOD_AFTER + LEDGER_ROWS - AR_AFTER ))

ALL_COMPLETE=0
if [ "$LISTING_STATUS" = "OK" ] && [ "$TOTAL_REMAINING" -eq 0 ] && [ "$MERGE_STATUS" = "OK" ]; then
  ALL_COMPLETE=1
fi

{
  echo "============================================================"
  echo "  Download Summary"
  echo "  Train run ID : ${TRAIN_RUN_ID}"
  echo "  Dataset      : ${DATASET_NAME}"
  echo "  Wagon        : ${WAGON_SHORTNAME}"
  echo "  Timestamp    : ${TIMESTAMP}"
  echo "============================================================"
  echo ""
  print_metrics "AO2D"            "$LEDGER_ROWS" "$AOD_BEFORE" "$AOD_AFTER"
  print_metrics "AnalysisResults" "$LEDGER_ROWS" "$AR_BEFORE"  "$AR_AFTER"
  echo "  Listing : ${LISTING_STATUS}"
  echo "  Merge   : ${MERGE_STATUS}"
  if [ $ALL_COMPLETE -eq 1 ]; then
    echo "  Status  : ALL FILES COMPLETE -- no further runs needed."
  else
    echo "  Status  : INCOMPLETE, ${TOTAL_REMAINING} file(s) still pending. Re-run download_hyperloop.sh."
    echo "            Reasons of failed downloads: download_failures.log in AO2Ds/ and AnalysisResults/."
  fi
  echo "============================================================"
} | tee "$LOG_FILE"

echo ""
echo "  Log written to : ${LOG_FILE}"
echo "  Ledger         : ${LEDGER_FILE}"
echo "  AO2D files     : ${WORK_DIR}/AO2Ds/"
echo "  O2 input list  : ${WORK_DIR}/input_data_storage.txt"
echo "  Merged results : ${WORK_DIR}/AnalysisResults_merged.root"
echo "============================================================"

[ $ALL_COMPLETE -eq 1 ]
