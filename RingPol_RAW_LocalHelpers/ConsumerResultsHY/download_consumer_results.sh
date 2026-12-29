#!/usr/bin/env bash

###############################################################################
# Script name:
#   download_consumer_results.sh
#
# Purpose:
#   Downloads the output of a Hyperloop train that already ran the derived-data
#   consumer, and turns it into the ConsumerResults files that our macros read:
#
#     1. Adds the output folders of <WORK_DIR>/alien_paths.txt to
#        <WORK_DIR>/download_ledger.txt (common/convert_alien_paths.sh --flat).
#     2. Downloads the AnalysisResults.root of each one into
#        <WORK_DIR>/AnalysisResults/ (common/download_files.sh). These individual
#        files are kept: row N of the ledger says where AnalysisResults_N.root is from.
#     3. Merges them, if none is missing, into <WORK_DIR>/AllSubwagons_merged.root
#        (common/merge_analysis_results.sh), and looks for NaN values in the result
#        (find_nonfinite.sh). The files listed in <WORK_DIR>/excluded_files.txt are
#        left out of the merge.
#     4. Splits that file by species and configuration into
#        <WORK_DIR>/results_consumer/ConsumerResults_*.root (split_consumer_results.sh).
#     5. Links the merged QA of the train that produced the derived data, for the V0
#        selection cut flow of signalExtractionRing.cxx.
#     6. Writes a summary log to <WORK_DIR>.
#
#   The first run on a new train only creates its folder and an empty
#   alien_paths.txt: paste the AliEN paths there, and run it again.
#
#   Safe to interrupt (Ctrl+C) and to re-run at any time: only the files that
#   are not on disk yet are downloaded.
#
# Usage:
#   ./download_consumer_results.sh [OPTIONS] <TRAIN_RUN_ID> [REGISTRY]
#
#   REGISTRY is optional: consumer_registry.conf, next to this script, by default.
#
# Options:
#   -h, --help         Show usage
#   -j, --jobs N       Files downloaded at once (default: see download_files.sh)
#   --slow-download    No lower limit on the speed of a download (see download_files.sh)
#   --merge-jobs N     hadd processes (default: MERGE_JOBS below)
#
# Example:
#   ./download_consumer_results.sh 839031
#
# Exit codes:
#   0 : everything is downloaded, merged and split
#   1 : error, or something is still incomplete (see the summary)
#
# Then, for the post-processing:
#   ../DerivedDataHY/run_all_wagons.sh --hy-results
#
###############################################################################

# Stop execution on first error
set -e

MERGE_JOBS=16

FRAMEWORK_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
COMMON_DIR="${FRAMEWORK_DIR}/../common"
DEFAULT_REGISTRY="${FRAMEWORK_DIR}/consumer_registry.conf"
PRODUCER_REGISTRY="${FRAMEWORK_DIR}/../DerivedDataHY/train_registry.conf"
WAGONS_CONF="${FRAMEWORK_DIR}/hy_wagons.conf"

source "${COMMON_DIR}/train_registry.sh"
source "${COMMON_DIR}/download_helpers.sh"

###############################################################################
# Read arguments
###############################################################################
usage() {
  echo "Usage: $0 [-j N] [--slow-download] [--merge-jobs N] <TRAIN_RUN_ID> [REGISTRY]"
  echo "Example: $0 839031"
  echo ""
  echo "  -j, --jobs N   : files downloaded at once (default: see download_files.sh)"
  echo "  --slow-download: no lower limit on the speed of a download"
  echo "  --merge-jobs N : hadd processes (default: ${MERGE_JOBS})"
  echo "  REGISTRY       : registry file (default: ${DEFAULT_REGISTRY})"
}

PARALLEL_FILES=""
SLOW_OPTION=()
POSITIONAL=()

while [ $# -gt 0 ]; do
  case "$1" in
    -h|--help)    usage; exit 0 ;;
    -j|--jobs)    PARALLEL_FILES="$2"; shift ;;
    --slow-download) SLOW_OPTION=(--slow-download) ;;
    --merge-jobs) MERGE_JOBS="$2"; shift ;;
    -*)           echo "Error: unknown option: $1"; usage; exit 1 ;;
    *)            POSITIONAL+=("$1") ;;
  esac
  shift || true # An option without its value leaves nothing to shift
done

TRAIN_RUN_ID="${POSITIONAL[0]}"
if [ -z "$TRAIN_RUN_ID" ]; then
  usage
  exit 1
fi

###############################################################################
# Look up the train run in the registry
###############################################################################
read_registry "${POSITIONAL[1]:-$DEFAULT_REGISTRY}" || exit 1
find_train "$TRAIN_RUN_ID" || exit 1
WAGON_LABEL="${REG_LABELS[$REG_ROW]}"
WORK_DIR="${REG_DIRS[$REG_ROW]}"

if [ "${REG_HOSTS[$REG_ROW]}" != "$THIS_HOST" ]; then
  echo "Error: train ${TRAIN_RUN_ID} is stored on ${REG_HOSTS[$REG_ROW]}, and this is ${THIS_HOST}. Run this script there."
  exit 1
fi

echo "============================================================"
echo "  Train run ID   : ${TRAIN_RUN_ID}"
echo "  Dataset        : ${WAGON_LABEL}"
echo "  Working dir    : ${WORK_DIR}"
echo "============================================================"

###############################################################################
# First run: create the wagon folder
###############################################################################
SENTINEL="${WORK_DIR}/.initialized_hy_results"
check_folder_train "$SENTINEL" "$TRAIN_RUN_ID" || exit 1
mkdir -p "${WORK_DIR}/results_consumer/logs"
if [ ! -f "$SENTINEL" ]; then
  echo "train_run_id=${TRAIN_RUN_ID}"  >  "$SENTINEL"
  echo "created=$(date -Iseconds)"     >> "$SENTINEL"
fi
[ -f "${WORK_DIR}/alien_paths.txt" ] || touch "${WORK_DIR}/alien_paths.txt"

require_alien_paths "$WORK_DIR" || exit 1
lock_downloads "$WORK_DIR" || exit 1

# Ctrl+C: download_files.sh cleans up after itself, then this script stops too
trap 'echo "Interrupted."; exit 130' INT TERM HUP

LEDGER_FILE="${WORK_DIR}/download_ledger.txt"

###############################################################################
# Step 1: Update the ledger
###############################################################################
echo ""
echo "[Step 1] Updating the ledger via alien_ls..."
LISTING_STATUS="OK"
"${COMMON_DIR}/convert_alien_paths.sh" "$WORK_DIR" --flat || {
  # 3: some paths hold no AnalysisResults.root. The others can still be downloaded.
  [ $? -eq 3 ] || exit 1
  LISTING_STATUS="INCOMPLETE (some paths of alien_paths.txt gave no file, see Step 1)"
}

LEDGER_ROWS=$(grep -vc '^#' "$LEDGER_FILE" || true)
if [ "$LEDGER_ROWS" -eq 0 ]; then
  echo "Error: the ledger is empty. Check the grid token (alien-token-info) and alien_paths.txt."
  exit 1
fi

###############################################################################
# Step 2: Download the AnalysisResults files
###############################################################################
echo ""
echo "[Step 2] Downloading AnalysisResults files..."
AR_BEFORE=$(count_files "${WORK_DIR}/AnalysisResults" "AnalysisResults")
"${COMMON_DIR}/download_files.sh" "$LEDGER_FILE" "${WORK_DIR}/AnalysisResults" "AnalysisResults" "$PARALLEL_FILES" "${SLOW_OPTION[@]}" || [ $? -ne 130 ] || exit 130
AR_AFTER=$(count_files "${WORK_DIR}/AnalysisResults" "AnalysisResults")
MISSING=$(( LEDGER_ROWS - AR_AFTER ))

###############################################################################
# Steps 3 and 4: Merge, then split
#
# Not named AnalysisResults_merged.root: signalExtractionRing.cxx looks for the
# producer's QA under that name (Step 5).
###############################################################################
echo ""
echo "[Step 3] Merging AnalysisResults files..."
MERGE_STATUS="OK"
FINITE_STATUS="not checked (not merged)"
SPLIT_STATUS="SKIPPED (not merged)"
if [ "$MISSING" -gt 0 ]; then
  MERGE_STATUS="SKIPPED (${MISSING} AnalysisResults file(s) missing)"
  echo "  ${MERGE_STATUS}"
elif ! "${COMMON_DIR}/merge_analysis_results.sh" "$WORK_DIR" --output AllSubwagons_merged.root --jobs "$MERGE_JOBS"; then
  MERGE_STATUS="FAILED (see Step 3)"
else
  echo ""
  echo "  Looking for NaN values..."
  FINITE_STATUS="OK"
  # 3: there are some. Not a reason to stop: everything else in the files is fine
  "${FRAMEWORK_DIR}/find_nonfinite.sh" "$WORK_DIR" "$MERGE_JOBS" || {
    [ $? -eq 3 ] && FINITE_STATUS="WARNING: the merged file has some, see Step 3 and nonfinite_report.txt" || FINITE_STATUS="FAILED (see Step 3)"
  }

  echo ""
  echo "[Step 4] Splitting by species and configuration..."
  SPLIT_STATUS="OK"
  "${FRAMEWORK_DIR}/split_consumer_results.sh" "$WORK_DIR" || SPLIT_STATUS="FAILED (see Step 4)"
fi

###############################################################################
# Step 5: Link the QA of the producer train
#
# Optional: without it, signalExtractionRing.cxx only skips the V0 selection cut flow.
###############################################################################
echo ""
echo "[Step 5] Linking the producer's QA..."
QA_LINK="${WORK_DIR}/AnalysisResults_merged.root"
QA_STATUS="none"
PRODUCER_ID=$(awk -v id="$TRAIN_RUN_ID" '$1 == "producer" && $2 == id { print $3 }' "$WAGONS_CONF")
if [ -z "$PRODUCER_ID" ]; then
  QA_STATUS="no producer line for train ${TRAIN_RUN_ID} in hy_wagons.conf"
elif read_registry "$PRODUCER_REGISTRY" && find_train "$PRODUCER_ID"; then
  PRODUCER_QA="${REG_DIRS[$REG_ROW]}/AnalysisResults_merged.root"
  if [ -f "$PRODUCER_QA" ]; then
    ln -sfn "$PRODUCER_QA" "$QA_LINK"
    QA_STATUS="linked to ${PRODUCER_QA}"
  else
    QA_STATUS="not found: ${PRODUCER_QA}"
  fi
fi
echo "  ${QA_STATUS}"

###############################################################################
# Step 6: Write download summary log
###############################################################################
echo ""
echo "[Step 6] Writing download summary log..."
LOG_FILE="${WORK_DIR}/download_summary_$(date '+%Y%m%d_%H%M%S').log"

ALL_COMPLETE=0
if [ "$LISTING_STATUS" = "OK" ] && [ "$MERGE_STATUS" = "OK" ] && [ "$SPLIT_STATUS" = "OK" ]; then
  ALL_COMPLETE=1
fi

{
  echo "============================================================"
  echo "  Download Summary (consumer results)"
  echo "  Train run ID : ${TRAIN_RUN_ID}"
  echo "  Dataset      : ${WAGON_LABEL}"
  echo "  Timestamp    : $(date '+%Y-%m-%d %H:%M:%S')"
  echo "============================================================"
  echo ""
  print_metrics "AnalysisResults" "$LEDGER_ROWS" "$AR_BEFORE" "$AR_AFTER"
  echo "  Listing     : ${LISTING_STATUS}"
  echo "  Merge       : ${MERGE_STATUS}"
  if [ -s "${WORK_DIR}/excluded_files.txt" ]; then
    echo "  Excluded    : $(awk '$1 ~ /^[0-9]+$/ { print $1 }' "${WORK_DIR}/excluded_files.txt" | sort -nu | tr '\n' ' ')(excluded_files.txt)"
  fi
  echo "  NaN values  : ${FINITE_STATUS}"
  echo "  Split       : ${SPLIT_STATUS}"
  echo "  Producer QA : ${QA_STATUS}"
  if [ $ALL_COMPLETE -eq 1 ]; then
    echo "  Status      : COMPLETE. Next: ../DerivedDataHY/run_all_wagons.sh --hy-results"
  else
    echo "  Status      : INCOMPLETE, ${MISSING} file(s) still pending. Re-run download_consumer_results.sh."
    echo "                Reasons of failed downloads: AnalysisResults/download_failures.log"
  fi
  echo "============================================================"
} | tee "$LOG_FILE"

echo ""
echo "  Log written to   : ${LOG_FILE}"
echo "  Ledger           : ${LEDGER_FILE}"
echo "  Individual files : ${WORK_DIR}/AnalysisResults/"
echo "  Consumer results : ${WORK_DIR}/results_consumer/"
echo "============================================================"

[ $ALL_COMPLETE -eq 1 ]
