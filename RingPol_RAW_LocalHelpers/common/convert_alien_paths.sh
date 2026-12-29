#!/usr/bin/env bash

###############################################################################
# Script name:
#   convert_alien_paths.sh
#
# Purpose:
#   Reads a list of AliEN directory paths from:
#
#     <WORK_DIR>/alien_paths.txt
#
#   Each path points to a Hyperloop output folder (e.g. .../hy_XXXXXXX/AOD).
#   The script uses alien_ls to enumerate the one-level-deep subdirectories
#   inside each path (e.g. 001, 002, ...) and adds the new ones to the ledger:
#
#     <WORK_DIR>/download_ledger.txt
#
#   With --flat, for trains that only produce AnalysisResults.root, the path itself
#   (.../hy_XXXXXXX) goes to the ledger, if it holds that file. Its subdirectories
#   (0001, 0002, ...) are the pieces that Hyperloop merged into it, and must not be
#   added on top of it.
#
#   The ledger has one row per grid directory: its INDEX and its full path.
#   Row N stands for the files of that directory:
#
#     <GRID_DIRECTORY>/AO2D.root            -> AO2Ds/AO2D_N.root
#     <GRID_DIRECTORY>/AnalysisResults.root -> AnalysisResults/AnalysisResults_N.root
#
#   Rows are only ever appended, never rewritten or renumbered. The index of a
#   file therefore never changes, however alien_paths.txt is edited later and
#   whichever listings fail along the way.
#
# Input format (alien_paths.txt):
#   Paths may be comma-separated on one line (paste directly from HY),
#   one per line, or any mix of both. Blank lines and surrounding whitespace
#   are ignored.
#
#   Example (single pasted line from HY):
#     /alice/.../hy_4387490/AOD,/alice/.../hy_4387489/AOD
#
#   Example (one per line):
#     /alice/.../hy_4387490/AOD
#     /alice/.../hy_4387489/AOD
#
# Arguments:
#   $1 : WORK_DIR -- absolute path to the per-wagon working directory
#   $2 : --flat   -- (optional) the files are directly in the paths, see above
#
# Exit codes:
#   0 : every path was listed
#   1 : error, the ledger was not touched
#   3 : the ledger was updated, but at least one path could not be listed
#
# Example:
#   ./convert_alien_paths.sh \
#       /home/users/cicerodm/RingPol/LHC25ae_pass2_small/ITSandTPC
#
###############################################################################

# Stop on first error
set -e

###############################################################################
# Read and validate WORK_DIR
###############################################################################
WORK_DIR="$1"
LAYOUT="$2"

if [ -z "$WORK_DIR" ] || [[ -n "$LAYOUT" && "$LAYOUT" != "--flat" ]]; then
  echo "Usage: $0 <WORK_DIR> [--flat]"
  exit 1
fi

if [ ! -d "$WORK_DIR" ]; then
  echo "Error: WORK_DIR does not exist: ${WORK_DIR}"
  exit 1
fi

ALIEN_PATHS_FILE="${WORK_DIR}/alien_paths.txt"
LEDGER_FILE="${WORK_DIR}/download_ledger.txt"

if [ ! -f "$ALIEN_PATHS_FILE" ]; then
  echo "Error: alien_paths.txt not found in: ${WORK_DIR}"
  echo "Create it with the AliEN paths of the train, copied from the Hyperloop interface."
  exit 1
fi

# Without a ledger, nothing says which grid file each file on disk came from, so
# a new ledger could give their indices to other files
FILES_DIR="AO2Ds"
[ "$LAYOUT" = "--flat" ] && FILES_DIR="AnalysisResults"
if [ ! -f "$LEDGER_FILE" ] && [ -d "${WORK_DIR}/${FILES_DIR}" ] \
   && [ -n "$(find "${WORK_DIR}/${FILES_DIR}" -maxdepth 1 -name '*_*.root' -print -quit)" ]; then
  echo "Error: ${WORK_DIR}/${FILES_DIR} holds files, but there is no download_ledger.txt."
  echo "This wagon was downloaded before the ledger existed. Use a new wagon folder,"
  echo "or empty ${FILES_DIR}/ to download it again from scratch."
  exit 1
fi

###############################################################################
# Parse alien_paths.txt
#
# Strategy:
#   1. Replace all commas with newlines so the paste-as-is format is handled.
#   2. Trim surrounding whitespace and trailing slashes from each token.
#   3. Drop blank lines.
#
# The result is a clean newline-separated list of AliEN directory paths
# stored in the PATHS variable.
###############################################################################
PATHS=$(tr ',' '\n' < "$ALIEN_PATHS_FILE" \
  | sed 's/^[[:space:]]*//; s/[[:space:]]*$//; s/\/*$//' \
  | grep -v '^$' || true)

if [ -z "$PATHS" ]; then
  echo "Error: No paths found in ${ALIEN_PATHS_FILE}."
  exit 1
fi

# The header line also keeps the ledger non-empty, which the NR == FNR tests below need to tell their two inputs apart
if [ ! -f "$LEDGER_FILE" ]; then
  echo "# INDEX  GRID_DIRECTORY   (rows are only ever appended: do not edit or reorder)" > "$LEDGER_FILE"
fi

###############################################################################
# alien_ls each provided directory
#
# Expected structure (one level deep, confirmed by user):
#   <ALIEN_DIR>/001/AO2D.root
#   <ALIEN_DIR>/001/AnalysisResults.root
#   <ALIEN_DIR>/002/AO2D.root
#   ...
#
# Expected structure with --flat:
#   <ALIEN_DIR>/AnalysisResults.root
#   <ALIEN_DIR>/0001/            <- already inside the file above
#   ...
###############################################################################
PARALLEL_LISTINGS=8 # With --flat. alien_ls takes a second or so per path, and there can be more than a thousand
MAX_PRINTED=10      # Paths that could not be listed, with --flat

TOTAL_PATHS=0
UNLISTED_PATHS=0
GRID_DIRS_FOUND=$(mktemp)
trap 'rm -f "$GRID_DIRS_FOUND"' EXIT

list_subdirectories() {
  while IFS= read -r ALIEN_DIR; do

    (( TOTAL_PATHS += 1 ))

    # The exit code of alien_ls is not used: some O2 environments return non-zero
    # even on a successful listing. A path counts as listed when it gives at least
    # one numeric subdirectory. Other entries, such as "aod_collection.xml", are
    # not output folders.
    LISTING=$(alien_ls "$ALIEN_DIR" < /dev/null 2>&1) || true
    SUBDIRS=$(echo "$LISTING" | sed 's/\/$//' | grep -E '^[0-9]+$' || true)

    if [ -z "$SUBDIRS" ]; then
      echo "  Warning: no subdirectories listed for ${ALIEN_DIR}. alien_ls said:"
      echo "    ${LISTING:-(nothing)}"
      (( UNLISTED_PATHS += 1 ))
      continue
    fi

    echo "$SUBDIRS" | sed "s|^|${ALIEN_DIR}/|" >> "$GRID_DIRS_FOUND"

  done <<< "$PATHS"
}

# Prints the path if AnalysisResults.root is directly in it
check_flat_path() {
  if alien_ls "$1" < /dev/null 2>/dev/null | grep -x "AnalysisResults.root" > /dev/null; then echo "$1"; fi
}

# Only the paths that are not in the ledger yet: the others cannot give anything new
list_flat_paths() {
  local NEW_PATHS LISTED
  NEW_PATHS=$(awk 'NR == FNR { known[$2] = 1; next } !($1 in known) { known[$1] = 1; print $1 }' "$LEDGER_FILE" <(echo "$PATHS"))
  TOTAL_PATHS=$(echo "$PATHS" | sort -u | wc -l)
  [ -n "$NEW_PATHS" ] || return 0

  echo "  Listing $(echo "$NEW_PATHS" | wc -l) new path(s), ${PARALLEL_LISTINGS} at a time..."
  export -f check_flat_path
  LISTED=$(echo "$NEW_PATHS" | xargs -P "$PARALLEL_LISTINGS" -I{} bash -c 'check_flat_path "$1"' _ {})

  # The listings end in any order: back to the order of alien_paths.txt
  echo "$NEW_PATHS" | grep -xF -f <(echo "$LISTED") >> "$GRID_DIRS_FOUND" || true
  UNLISTED_PATHS=$(( $(echo "$NEW_PATHS" | wc -l) - $(wc -l < "$GRID_DIRS_FOUND") ))
  if [ "$UNLISTED_PATHS" -gt 0 ]; then
    echo "  Warning: no AnalysisResults.root seen in ${UNLISTED_PATHS} path(s):"
    echo "$NEW_PATHS" | grep -vxF -f "$GRID_DIRS_FOUND" | head -n "$MAX_PRINTED" | sed 's/^/    /'
    [ "$UNLISTED_PATHS" -le "$MAX_PRINTED" ] || echo "    ..."
  fi
}

if [ "$LAYOUT" = "--flat" ]; then list_flat_paths; else list_subdirectories; fi

###############################################################################
# Append the new directories to the ledger
###############################################################################
ROWS_BEFORE=$(grep -vc '^#' "$LEDGER_FILE" || true)

NEW_ROWS=$(awk '
  NR == FNR { if ($1 != "#") { known[$2] = 1; lastIndex = $1 } next }
  !($1 in known) { known[$1] = 1; print ++lastIndex "\t" $1 }
' "$LEDGER_FILE" "$GRID_DIRS_FOUND")

if [ -n "$NEW_ROWS" ]; then
  echo "$NEW_ROWS" >> "$LEDGER_FILE"
fi

ROWS_AFTER=$(grep -vc '^#' "$LEDGER_FILE" || true)

###############################################################################
# Summary
###############################################################################
echo ""
echo "Done."
echo "  Processed    : ${TOTAL_PATHS} AliEN director(ies), ${UNLISTED_PATHS} could not be listed"
echo "  Ledger rows  : ${ROWS_AFTER} ($(( ROWS_AFTER - ROWS_BEFORE )) new)"
echo "  Ledger       : ${LEDGER_FILE}"

if [ "$UNLISTED_PATHS" -gt 0 ]; then
  exit 3
fi
