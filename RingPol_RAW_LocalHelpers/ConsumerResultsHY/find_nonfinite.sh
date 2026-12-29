#!/usr/bin/env bash

###############################################################################
# Script name:
#   find_nonfinite.sh
#
# Purpose:
#   Looks for NaN and infinite values in the merged output of a Hyperloop consumer
#   train and, if there are any, finds which of the individual files they come from
#   (findNonFinite.cxx).
#
#   One NaN in one file is enough to spoil the same bin of the merged file, so the
#   way out is to merge without the files that hold them: list their indices in
#
#     <WORK_DIR>/excluded_files.txt
#
#   This script never does it by itself, since it discards data. The definitive
#   solution is to correct the consumer, and to run the train again.
#
#   Input  : <WORK_DIR>/AllSubwagons_merged.root, <WORK_DIR>/AnalysisResults/
#   Output : <WORK_DIR>/nonfinite_report.txt, one line per file and object
#
# Arguments:
#   $1 : WORK_DIR -- absolute path to the wagon folder
#   $2 : JOBS     -- (optional) files scanned at once (default: 16)
#
# Exit codes:
#   0 : no such value
#   1 : error
#   3 : there are some, see the report
#
# Dependencies:
#   root-config and g++ -- load the O2 environment first.
#
###############################################################################

# Stop on first error
set -e
set -o pipefail

FRAMEWORK_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCAN_EXE="${FRAMEWORK_DIR}/findNonFinite.exe"

WORK_DIR="${1%/}"
JOBS="${2:-16}"
MERGED_FILE="${WORK_DIR}/AllSubwagons_merged.root"
REPORT="${WORK_DIR}/nonfinite_report.txt"
if [ -z "$WORK_DIR" ] || [ ! -f "$MERGED_FILE" ]; then
  echo "Usage: $0 <WORK_DIR> [JOBS]   (with AllSubwagons_merged.root in it, see download_consumer_results.sh)"
  exit 1
fi

g++ -O2 -Wall -Wextra $(root-config --cflags) -o "$SCAN_EXE" "${FRAMEWORK_DIR}/findNonFinite.cxx" $(root-config --glibs)

"$SCAN_EXE" "$MERGED_FILE" > "$REPORT"
if [ ! -s "$REPORT" ]; then
  rm -f "$REPORT"
  echo "  No NaN or infinite value in $(basename "$MERGED_FILE")."
  exit 0
fi
echo "  $(wc -l < "$REPORT") object(s) of $(basename "$MERGED_FILE") hold NaN or infinite values. Looking for the files they come from..."

# Every scan writes whole lines at its end, so those of parallel scans do not mix
find "${WORK_DIR}/AnalysisResults" -maxdepth 1 -name 'AnalysisResults_*.root' -print0 | sort -zV \
  | xargs -0 -P "$JOBS" -I{} bash -c 'LINES=$("$0" "$1") && { [ -z "$LINES" ] || printf "%s\n" "$LINES"; }' "$SCAN_EXE" {} \
  | sort -V >> "$REPORT"

echo ""
printf '    %-6s  %-8s  %s\n' "INDEX" "OBJECTS" "GRID_DIRECTORY"
awk -F'\t' '
  NR == FNR { directory[$1] = $2; next }
  $1 ~ /^AnalysisResults_/ { index_ = $1; gsub(/[^0-9]/, "", index_); if (!(index_ in objects)) order[++n] = index_; ++objects[index_] }
  END { for (i = 1; i <= n; ++i) printf "    %-6s  %-8s  %s\n", order[i], objects[order[i]], directory[order[i]] }
' "${WORK_DIR}/download_ledger.txt" "$REPORT"
echo ""
echo "  Every object, with the position of its first bad bin: ${REPORT}"
echo "  To merge without these files, write their indices in ${WORK_DIR}/excluded_files.txt,"
echo "  one per line, and run download_consumer_results.sh again."
exit 3
