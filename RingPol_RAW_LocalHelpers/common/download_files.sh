#!/usr/bin/env bash

###############################################################################
# Script name:
#   download_files.sh
#
# Purpose:
#   Generic AliEN file downloader. For every row of the ledger written by
#   convert_alien_paths.sh, downloads:
#
#     <GRID_DIRECTORY>/<FILE_PREFIX>.root -> <OUTPUT_DIR>/<FILE_PREFIX>_<INDEX>.root
#
#   Several files are downloaded at once. Each one goes to <OUTPUT_DIR>/.staging/
#   first and only gets its final name once alien_cp succeeds, which includes its
#   md5 check against the AliEN catalogue. A file with its final name is therefore
#   always complete, and an interrupted download is resumed by running the same
#   command again: files already in place are skipped.
#
#   Failed files are tried again after all the others, up to MAX_PASSES times.
#   A transfer slower than MIN_RATE counts as failed, since another attempt is often
#   faster. That lower limit is lifted, and only a transfer that stopped is dropped:
#     - from the second pass on, once few files are left (SLOW_PASS_PERCENT);
#     - in every pass, with --slow-download.
#   What alien_cp said about each failure goes to:
#
#     <OUTPUT_DIR>/download_failures.log
#
# Arguments:
#   $1 : LEDGER_FILE    -- full path to download_ledger.txt
#   $2 : OUTPUT_DIR     -- full path to the destination directory
#   $3 : FILE_PREFIX    -- file name on the grid without ".root", also used as
#                          the output prefix ("AO2D" or "AnalysisResults")
#   $4 : PARALLEL_FILES -- (optional) number of files downloaded at once
#   --slow-download     -- (optional, anywhere) no lower limit on the speed
#
# Exit codes:
#   0   : every file of the ledger is on disk
#   1   : some files are still missing
#   130 : interrupted
#
###############################################################################

###############################################################################
# Tunables
###############################################################################
PARALLEL_FILES=4            # Files downloaded at once (each one is a separate alien_cp)
MIN_RATE=500000             # Slowest acceptable download, in bytes/s...
RATE_WINDOW=300             # ...averaged over this many seconds
STALL_WINDOW=1800           # Without that lower limit, drop a transfer only after this many seconds with nothing new
MAX_PASSES=2                # Times the list of missing files is gone through
SLOW_PASS_PERCENT=10        # From the second pass on, no lower limit if at most this % of the ledger is missing
MAX_FAILURES_IN_A_ROW=20    # Stop there: the token, the network or the disk is the problem, not the files
MIN_FREE_GB=100             # Start no new download with less free disk space than this

###############################################################################
# Read and validate arguments
###############################################################################
SLOW_DOWNLOAD=0
ARGUMENTS=()
for ARG in "$@"; do
  if [ "$ARG" = "--slow-download" ]; then SLOW_DOWNLOAD=1; else ARGUMENTS+=("$ARG"); fi
done
set -- "${ARGUMENTS[@]}"

if [ -z "$1" ] || [ -z "$2" ] || [ -z "$3" ]; then
  echo "Usage: $0 <LEDGER_FILE> <OUTPUT_DIR> <FILE_PREFIX> [PARALLEL_FILES] [--slow-download]"
  echo ""
  echo "  LEDGER_FILE    : full path to download_ledger.txt"
  echo "  OUTPUT_DIR     : full path to the destination directory"
  echo "  FILE_PREFIX    : AO2D or AnalysisResults"
  echo "  PARALLEL_FILES : (optional) files downloaded at once (default: ${PARALLEL_FILES})"
  echo "  --slow-download: (optional) no lower limit on the speed"
  exit 1
fi

LEDGER_FILE="$1"
OUTPUT_DIR="${2%/}"
FILE_PREFIX="$3"
PARALLEL_FILES="${4:-$PARALLEL_FILES}"

if [ ! -f "$LEDGER_FILE" ]; then
  echo "Error: LEDGER_FILE not found: ${LEDGER_FILE}"
  exit 1
fi

if ! [[ "$PARALLEL_FILES" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: PARALLEL_FILES must be a positive integer, not: ${PARALLEL_FILES}"
  exit 1
fi

# Same filesystem as the final folder, so that the final rename is atomic. The consumer and the forensics macro only
# look for AO2D_*.root directly inside AO2Ds/, so they never see a file in here.
STAGING_DIR="${OUTPUT_DIR}/.staging"
FAILURES_LOG="${OUTPUT_DIR}/download_failures.log"

mkdir -p "$OUTPUT_DIR"
rm -rf "$STAGING_DIR" # Leftovers of a run that was killed, partial by definition
mkdir -p "$STAGING_DIR"

# Print one complete timestamped line (several downloads share the terminal)
say() { printf '%(%m-%d %H:%M:%S)T  %s\n' -1 "$*"; }

###############################################################################
# Download one file. Runs as a background subshell, one per file.
#
#   $1 : INDEX,  $2 : GRID_DIRECTORY,  $3 : position in this pass, for printing
###############################################################################
download_one_file() {
  local INDEX="$1"
  local LFN="$2/${FILE_PREFIX}.root"
  local LABEL="[${FILE_PREFIX} $3] ${FILE_PREFIX}_${INDEX}.root"
  local STAGED="${STAGING_DIR}/${FILE_PREFIX}_${INDEX}.root"
  local CP_LOG="${STAGED}.log"
  local START=$SECONDS
  local SIZE LAST_SIZE=0
  local REASON=""
  local CP_PID="" CP_EXIT

  # Ctrl+C reaches this subshell directly, any other signal comes through handle_interrupt. Without its own trap, the
  # subshell would just die and leave alien_cp running.
  trap 'trap "" INT TERM HUP
        [ -n "$CP_PID" ] && kill -- "-$CP_PID" "$CP_PID" 2>/dev/null && wait "$CP_PID"
        exit 130' INT TERM HUP

  # setsid gives alien_cp its own process group, so that it can be stopped as a whole, and no terminal. Without a terminal:
  #   - Ctrl+C does not reach it. It would not stop anyway: it finishes its file first, and then exits with 0.
  #   - it fails, rather than waits for a passphrase, if the grid token expires halfway through a long download.
  setsid alien_cp "alien:${LFN}" "file:${STAGED}" > "$CP_LOG" 2>&1 < /dev/null &
  CP_PID=$!

  # Minimum rate: every WINDOW seconds, the staged file must have grown by MIN_GROWTH (see the main loop). This also
  # catches a stuck transfer, which is all it does without a lower limit on the speed.
  # WINDOW has to be long: alien_cp writes in blocks of 4 MiB, and the first window includes its start-up.
  # Not done with alien_cp's own options: "-ratethreshold" sets a MAXIMUM rate (XRootD 5.9.8 mixes up its arguments), and
  # "-timeout" is for the whole file, whatever its size.
  while true; do
    timeout "$WINDOW" tail --pid="$CP_PID" -s 0.2 -f /dev/null & # Ends with alien_cp, or after WINDOW
    wait $! && break
    SIZE=$(stat -c %s "$STAGED" 2>/dev/null || echo 0)
    if (( SIZE - LAST_SIZE < MIN_GROWTH )); then
      REASON="too slow: $(( (SIZE - LAST_SIZE) / WINDOW / 1000 )) kB/s in the last ${WINDOW} s"
      kill -- "-$CP_PID" 2>/dev/null
      break
    fi
    LAST_SIZE=$SIZE
  done

  wait "$CP_PID"
  CP_EXIT=$?

  if [ -z "$REASON" ] && [ $CP_EXIT -eq 0 ] && [ -f "$STAGED" ]; then
    SIZE=$(stat -c %s "$STAGED")
    mv "$STAGED" "${OUTPUT_DIR}/${FILE_PREFIX}_${INDEX}.root"
    rm -f "$CP_LOG"
    say "${LABEL}  -> OK  ($(( SIZE / 1000000 )) MB, $(( SECONDS - START )) s)"
    return 0
  fi

  REASON="${REASON:-alien_cp exit code ${CP_EXIT}}"
  say "${LABEL}  -> FAILED  (${REASON})"
  # One printf, so that entries of parallel downloads do not mix
  printf '%s\n' "$(say "${LABEL}  (${REASON})"; echo "  alien:${LFN}"; sed 's/^/    /' "$CP_LOG")" >> "$FAILURES_LOG"
  rm -f "$STAGED" "$CP_LOG"
  return 1
}

###############################################################################
# Ctrl+C: stop the active downloads and remove their partial files
###############################################################################
handle_interrupt() {
  trap '' INT TERM HUP
  echo ""
  echo "!!! INTERRUPT DETECTED (Ctrl+C) !!!"
  echo "    Stopping the active downloads and removing their partial files..."
  kill $(jobs -p) 2>/dev/null
  wait
  rm -rf "$STAGING_DIR"
  echo "    Done. Run the same command again to resume."
  exit 130
}

trap handle_interrupt INT TERM HUP

###############################################################################
# Wait for any one download to end, and count it
###############################################################################
RUNNING=0
FETCHED=0
FAILURES_IN_A_ROW=0

wait_for_one_file() {
  if wait -n; then
    (( FETCHED += 1 ))
    FAILURES_IN_A_ROW=0
  else
    (( FAILURES_IN_A_ROW += 1 ))
  fi
  (( RUNNING -= 1 ))
}

###############################################################################
# Fill MISSING with the ledger rows whose file is not on disk
###############################################################################
MISSING=()

find_missing_files() {
  local INDEX GRID_DIRECTORY
  MISSING=()
  while read -r INDEX GRID_DIRECTORY; do
    [ "$INDEX" = "#" ] && continue
    [ -f "${OUTPUT_DIR}/${FILE_PREFIX}_${INDEX}.root" ] || MISSING+=("${INDEX} ${GRID_DIRECTORY}")
  done < "$LEDGER_FILE"
}

###############################################################################
# Main download loop
###############################################################################
STOP_REASON=""
LEDGER_ROWS=$(grep -vc '^#' "$LEDGER_FILE")
BYTES_BEFORE=$(du -sb "$OUTPUT_DIR" | cut -f1)

for (( PASS = 1; PASS <= MAX_PASSES; PASS++ )); do

  find_missing_files
  [ ${#MISSING[@]} -eq 0 ] && break

  # What download_one_file asks of a transfer in this pass
  if (( SLOW_DOWNLOAD == 1 || (PASS > 1 && ${#MISSING[@]} * 100 <= SLOW_PASS_PERCENT * LEDGER_ROWS) )); then
    WINDOW=$STALL_WINDOW
    MIN_GROWTH=1
    SPEED_LIMIT="any speed"
  else
    WINDOW=$RATE_WINDOW
    MIN_GROWTH=$(( MIN_RATE * RATE_WINDOW ))
    SPEED_LIMIT="at least $(( MIN_RATE / 1000 )) kB/s each"
  fi
  echo "  Pass ${PASS}/${MAX_PASSES}: ${#MISSING[@]} ${FILE_PREFIX} file(s) to download, ${PARALLEL_FILES} at a time, ${SPEED_LIMIT}"

  POSITION=0
  for ROW in "${MISSING[@]}"; do

    # Keep at most PARALLEL_FILES downloads running
    while (( RUNNING >= PARALLEL_FILES )); do wait_for_one_file; done

    if (( FAILURES_IN_A_ROW >= MAX_FAILURES_IN_A_ROW )); then
      STOP_REASON="${FAILURES_IN_A_ROW} failures in a row. Check the grid token (alien-token-info), the network and the disk."
      break
    fi
    if (( $(df --output=avail -B1G "$OUTPUT_DIR" | tail -1) < MIN_FREE_GB )); then
      STOP_REASON="less than ${MIN_FREE_GB} GB free on the disk of ${OUTPUT_DIR}."
      break
    fi

    (( POSITION += 1 ))
    read -r INDEX GRID_DIRECTORY <<< "$ROW"
    download_one_file "$INDEX" "$GRID_DIRECTORY" "${POSITION}/${#MISSING[@]}" &
    (( RUNNING += 1 ))
  done

  # Let the last downloads of this pass finish
  while (( RUNNING > 0 )); do wait_for_one_file; done

  [ -n "$STOP_REASON" ] && break
done

rm -rf "$STAGING_DIR"

###############################################################################
# Summary
###############################################################################
find_missing_files
BYTES_FETCHED=$(( $(du -sb "$OUTPUT_DIR" | cut -f1) - BYTES_BEFORE ))

echo ""
if [ -n "$STOP_REASON" ]; then
  echo "  [STOPPED] ${STOP_REASON}"
fi
echo "  Downloaded ${FETCHED} file(s), $(( BYTES_FETCHED / 1000000000 )) GB, in $(( SECONDS / 60 )) min ($(( BYTES_FETCHED / 1000000 / (SECONDS > 0 ? SECONDS : 1) )) MB/s in total)"
echo "  Still missing: ${#MISSING[@]} file(s)"
if [ ${#MISSING[@]} -gt 0 ] && [ $SLOW_DOWNLOAD -eq 0 ]; then
  echo "  If they were only too slow (see ${FAILURES_LOG}), run again with --slow-download"
fi
echo "  Files are in: ${OUTPUT_DIR}"

[ ${#MISSING[@]} -eq 0 ]
