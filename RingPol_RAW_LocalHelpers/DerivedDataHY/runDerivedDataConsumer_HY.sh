#!/usr/bin/env bash

###############################################################################
# Script name:
#   runDerivedDataConsumer_HY.sh
#
# Purpose:
#   Runs the ALICE O2 derived-data consumer task on AO2D files downloaded
#   from Hyperloop, processing them in batches to avoid overwhelming the DPL
#   shared-memory scheduler on large datasets (400+ files).
#
#   For each batch the consumer produces a single AnalysisResults.root which
#   is renamed to ConsumerResults_<SUFFIX>_<BATCH_ID>.root and kept in the
#   temporary staging area. After all batches finish, hadd merges the
#   surviving results into a single file inside the staging area, which is then
#   moved into results_consumer/ in one rename, and the staging area (including
#   all intermediate per-batch files) is deleted on exit. The one exception is a
#   failed hadd: the staging area is then kept, so the batch results survive.
#
#   The files are split evenly and contiguously over ceil(N / FILES_PER_BATCH)
#   batches, so there is never a short tail batch. Every batch must hold at least
#   as many dataframes (DFs) as pipeline devices: a device that never receives a
#   DF segfaults at end of stream (an O2 Framework bug, DataSender::mPresent left
#   empty). A batch with fewer files than THREADS has its DFs counted, and its
#   pipeline narrowed to that count.
#
#   Every batch reports its wall time and its busy cores (CPU time / wall time,
#   i.e. how many of the THREADS devices were working on average), and the
#   whole run reports both once more on its "Timing" line, and how many batches
#   made it into the merge on its "Batches" line.
#
#   Input  : <WORK_DIR>/AO2Ds/AO2D_*.root
#   Output : <WORK_DIR>/results_consumer/ConsumerResults_<CONS_SUFFIX>.root
#   Logs   : <WORK_DIR>/results_consumer/logs/batches/batch_<BATCH_ID>_<CONS_SUFFIX>.log
#   Config : <WORK_DIR>/results_consumer/used_configs/consumer-config_<CONS_SUFFIX>.json
#
# Usage:
#   ./runDerivedDataConsumer_HY.sh <WORK_DIR> <consumer_config.json> [NUMA_NODE] [STAT_FRACTION]
#
# Arguments:
#   $1 : WORK_DIR          -- absolute path to the per-wagon working directory
#                             (e.g. /home/users/cicerodm/RingPol/LHC25ae_pass2/ITSandTPC_min3ITS)
#   $2 : consumer_config   -- path to the consumer dpl-config JSON file
#                             (e.g. dpl-config-DerivedConsumer-JustLambda.json)
#   $3 : NUMA_NODE         -- optional NUMA node index. When given, the whole O2
#                             workflow (all THREADS pipeline devices plus the reader)
#                             is bound to that node with --cpunodebind and --membind.
#                             Binding the workflow as a unit is deliberate: splitting
#                             the pipeline across sockets was measured at roughly a
#                             5x slowdown on this machine, all of it inter-socket
#                             traffic. Omit the argument to run unbound.
#   $4 : STAT_FRACTION     -- optional fraction of the AO2D files to process, taken
#                             from the start of the index-sorted list (default 1.0).
#                             A value with a decimal point given as $3 is read as
#                             this fraction, so the NUMA node can be left out.
#
# Example:
#   ./runDerivedDataConsumer_HY.sh \
#       /home/users/cicerodm/RingPol/LHC25ae_pass2/ITSandTPC_min3ITS \
#       /home/users/cicerodm/RingPol/LHC25ae_pass2/ITSandTPC_min3ITS/dpl-config-DerivedConsumer-JustLambda.json
#
###############################################################################

# ==============================================================================
# TUNING KNOBS
# ==============================================================================
FILES_PER_BATCH=30           # Largest number of AO2D files per batch (the split is even,
                             # so batches hold between about half of it and all of it).
                             # Reduce if DPL still reports scheduling stalls on this machine.
SHM_SIZE="64000000000"       # Shared memory: 64 GB
MEM_RATE_LIMIT="12000000000" # AOD memory rate limit: 12 GB/s
THREADS=16                   # Pipeline threads for the consumer task. 24 left each device idle about two
                             # thirds of the time, paced by the single AOD reader: 16 should cost no wall
                             # time, and let four workflows share one NUMA node (4 x 17 of its 84 cores)
# READERS=5                   # Parallel AOD reader threads

# ==============================================================================
# 1. ARGUMENT PARSING AND VALIDATION
# ==============================================================================
WORK_DIR="$1"
JSON_CONSUMER_CONFIG="$2"
NUMA_NODE="$3" # Optional. Empty means "do not bind".
STAT_FRACTION="${4:-1.0}" # Optional. Defaults to 1.0 (100% of files)

# Safety check: if $3 is a fraction (it has a decimal point), the user omitted the NUMA node.
# A bare integer stays a NUMA node: "1" as $3 means node 1, never "100% of the files".
if [[ "$NUMA_NODE" =~ ^[0-9]*\.[0-9]+$ ]]; then
  STAT_FRACTION="$NUMA_NODE"
  NUMA_NODE=""
fi

if [ -z "$WORK_DIR" ] || [ -z "$JSON_CONSUMER_CONFIG" ]; then
  echo "Usage: $0 <WORK_DIR> <consumer_config.json> [NUMA_NODE] [STAT_FRACTION]"
  echo ""
  echo "  WORK_DIR        : per-wagon working directory containing AO2Ds/"
  echo "  consumer_config : dpl-config JSON for the consumer task"
  echo "  NUMA_NODE       : optional; binds the whole O2 workflow to this node"
  echo "  STAT_FRACTION   : optional fraction of the AO2D files to process (default 1.0)"
  exit 1
fi

WORK_DIR="$(realpath "$WORK_DIR")"
JSON_CONSUMER_CONFIG="$(realpath "$JSON_CONSUMER_CONFIG")"

if [ ! -d "$WORK_DIR" ]; then
  echo "Error: WORK_DIR does not exist: ${WORK_DIR}"
  exit 1
fi

if [ ! -f "$JSON_CONSUMER_CONFIG" ]; then
  echo "Error: Consumer config not found: ${JSON_CONSUMER_CONFIG}"
  exit 1
fi

# Built as an array so the empty case expands to nothing at all, rather than to an
# empty string that the shell would then try to execute.
NUMA_PREFIX=()
if [ -n "$NUMA_NODE" ]; then
  if [ -d "/sys/devices/system/node/node${NUMA_NODE}" ]; then
    # membind rather than preferred: preferred silently spills to the other socket once
    # the node fills, which is exactly the remote-access penalty we are trying to avoid.
    # Nearly all of a filled node here is reclaimable page cache, so membind reclaims
    # instead of failing.
    NUMA_PREFIX=(numactl --cpunodebind="$NUMA_NODE" --membind="$NUMA_NODE")
  else
    echo "Warning: NUMA node ${NUMA_NODE} not found. Running unbound."
    NUMA_NODE=""
  fi
fi

AOD_DIR="${WORK_DIR}/AO2Ds"

if [ ! -d "$AOD_DIR" ]; then
  echo "Error: AO2Ds/ directory not found in: ${WORK_DIR}"
  echo "Run download_hyperloop.sh first."
  exit 1
fi

# ==============================================================================
# 2. DYNAMIC NAMING
#
# Output files are named after the consumer config suffix only.
#
# Example:
#   dpl-config-DerivedConsumer-JustLambda.json  ->  CONS_SUFFIX = JustLambda
#   Final output: ConsumerResults_JustLambda.root
# ==============================================================================
CONS_BASENAME=$(basename "$JSON_CONSUMER_CONFIG" .json)
CONS_SUFFIX="${CONS_BASENAME#dpl-config-DerivedConsumer-}"

# ==============================================================================
# 3. DIRECTORY SETUP
# ==============================================================================
CONSUMER_RESULTS="${WORK_DIR}/results_consumer"
CONSUMER_LOGS="${CONSUMER_RESULTS}/logs/batches" # Now organizing into small subfolders to keep everything tidy
CONSUMER_CONFIGS="${CONSUMER_RESULTS}/used_configs"
# Staging area is per-config, not per-wagon: several configs of the same wagon now run
# concurrently, and a shared staging path would have them deleting each other's batch
# splits, merge lists and per-batch results at startup and on exit.
CONSUMER_TEMP="${WORK_DIR}/temp_consumer_stage_${CONS_SUFFIX}"

mkdir -p "$CONSUMER_RESULTS"
mkdir -p "$CONSUMER_LOGS"
mkdir -p "$CONSUMER_CONFIGS"

# Remove any leftover staging area from a previous run
rm -rf "$CONSUMER_TEMP"
mkdir -p "$CONSUMER_TEMP"

# ==============================================================================
# 4. SIGNAL HANDLING
# ==============================================================================
cleanup() {
  if [ -d "$CONSUMER_TEMP" ]; then
    echo "  [Cleanup] Removing staging area: ${CONSUMER_TEMP}"
    rm -rf "$CONSUMER_TEMP" 2>/dev/null
  fi
}

handle_interrupt() {
  echo ""
  echo "!!! INTERRUPT DETECTED (Ctrl+C) !!!"
  # echo "    Stopping child processes..."
  # pkill -P $$ 2>/dev/null
  echo "    Waiting for ALICE O2 framework to gracefully shut down and free memory..."
  wait # Wait for all background/child processes to finish their own cleanup.
       # Otherwise, /dev/shm can get full really fast, as FairMQ will not have time to clean up!
  exit 130
}

trap cleanup EXIT
trap handle_interrupt INT TERM

# ==============================================================================
# 5. BUILD FULL SORTED FILE LIST AND SPLIT INTO BATCHES
#
# Files are sorted by numeric index (AO2D_1.root, AO2D_2.root, ...) using
# version sort, then split into fixed-size chunks written to the staging area.
# ==============================================================================
FULL_LIST="${CONSUMER_TEMP}/all_inputs.txt"

find "$AOD_DIR" -maxdepth 1 -name "AO2D_*.root" \
  | sort -t_ -k2 -V \
  > "$FULL_LIST"

TOTAL_FILES=$(wc -l < "$FULL_LIST")

if [ "$TOTAL_FILES" -eq 0 ]; then
  echo "Error: No AO2D_*.root files found in: ${AOD_DIR}"
  exit 1
fi

if [ "$STAT_FRACTION" != "1.0" ] && [ "$STAT_FRACTION" != "1" ]; then
  # Calculate subset. If the fraction yields < 1 but we have files, force it to 1.
  # Force LC_NUMERIC=C so awk doesn't fail on locales expecting a comma (e.g. pt_BR, but it should never be the case...)
  FILES_TO_KEEP=$(LC_NUMERIC=C awk -v t="$TOTAL_FILES" -v f="$STAT_FRACTION" '
    BEGIN { val = int(t * f); if (val < 1 && t > 0) val = 1; print val }
  ')
  
  head -n "$FILES_TO_KEEP" "$FULL_LIST" > "${FULL_LIST}.tmp"
  mv "${FULL_LIST}.tmp" "$FULL_LIST"
  
  TOTAL_FILES=$(wc -l < "$FULL_LIST")
fi

# Split into batch files: batch_00, batch_01, ... (no "file:" prefix yet; that is added per-batch when building
# the O2 input list below).
# Even and contiguous rather than "split -l": fixed-size chunks leave whatever remains for the last batch, as little
# as one file, and too few DFs for the pipeline (see the header). File i (from 0) goes to batch floor(i * B / N), so
# every batch holds floor(N / B) or ceil(N / B) files, in index order: with N >= FILES_PER_BATCH, at least half of
# FILES_PER_BATCH. The IDs are zero-padded to the width of the largest one, so that "sort" keeps them in order.
NUM_BATCHES=$(( (TOTAL_FILES + FILES_PER_BATCH - 1) / FILES_PER_BATCH ))
BATCH_ID_WIDTH=$(( ${#NUM_BATCHES} > 2 ? ${#NUM_BATCHES} : 2 ))
# Each batch file is closed once the next one starts, which keeps a single file open however many batches there are
awk -v n="$TOTAL_FILES" -v b="$NUM_BATCHES" -v fmt="${CONSUMER_TEMP}/batch_%0${BATCH_ID_WIDTH}d" '
  { out = sprintf(fmt, int((NR - 1) * b / n)); if (out != prev) { if (prev != "") close(prev); prev = out }; print > out }
' "$FULL_LIST"

echo "========================================================"
echo "  HY Derived Data Consumer (batched)"
echo "  WORK_DIR         : ${WORK_DIR}"
echo "  Consumer suffix  : ${CONS_SUFFIX}"
echo "  Total AOD files  : ${TOTAL_FILES} (Fraction used: ${STAT_FRACTION})"
echo "  Files per batch  : up to ${FILES_PER_BATCH} (split evenly)"
echo "  NUMA binding     : ${NUMA_NODE:-none (unbound)}"
echo "  Number of batches: ${NUM_BATCHES}"
echo "  Final output     : ${CONSUMER_RESULTS}/ConsumerResults_${CONS_SUFFIX}.root"
echo "========================================================"

# ==============================================================================
# 6. BATCH LOOP
# ==============================================================================
MERGE_LIST="${CONSUMER_TEMP}/merge_list.txt"
> "$MERGE_LIST"

# One "wall user sys" line per batch, in seconds, summed into the Timing line at the end.
# TIMEFORMAT makes bash's time keyword print exactly that, instead of its usual three-line report.
# Named so that it does not match "batch_*": the loop below would take it for one more batch split.
BATCH_TIMES="${CONSUMER_TEMP}/o2_times.txt"
: > "$BATCH_TIMES"
TIMEFORMAT="%3R %3U %3S"

FAILED_BATCHES=()

for BATCH_FILE in $(find "$CONSUMER_TEMP" -maxdepth 1 -name "batch_*" | sort); do

  BATCH_ID="${BATCH_FILE##*batch_}"
  BATCH_SIZE=$(wc -l < "$BATCH_FILE")

  echo "--------------------------------------------------------"
  echo "  Batch ${BATCH_ID} / $(( NUM_BATCHES - 1 ))  (${BATCH_SIZE} files)"
  echo "--------------------------------------------------------"

  # Pipeline width: THREADS, unless the batch holds fewer DFs (see the header). Every AO2D holds at least one DF, so
  # a batch of at least THREADS files is safe without opening anything; only a smaller one, which the even split
  # leaves only when the whole run has fewer than THREADS files (a small STAT_FRACTION), has its DFs counted.
  PIPELINE_WIDTH=$THREADS
  if [ "$BATCH_SIZE" -lt "$THREADS" ]; then
    # One ROOT call over the whole batch, its paths spliced in as a braced list. An unreadable file makes the count
    # negative, since O2 would fail on it anyway
    BATCH_PATHS_CXX=$(awk '{ printf "%s\"%s\"", (NR > 1 ? ", " : ""), $0 }' "$BATCH_FILE")
    BATCH_DFS=$(root -l -b -q -e "int n = 0; for (auto path : {${BATCH_PATHS_CXX}}) { TFile f(path); if (f.IsZombie()) { n = -1; break; } for (auto key : *f.GetListOfKeys()) if (TString(key->GetName()).BeginsWith(\"DF_\")) ++n; } printf(\"NDF=%d\\n\", n);" 2>/dev/null \
                | sed -n 's/^NDF=//p')
    if ! [[ "$BATCH_DFS" =~ ^[0-9]+$ ]] || [ "$BATCH_DFS" -eq 0 ]; then
      echo "  [FAIL] Batch ${BATCH_ID}: could not count its DFs, or it holds none (got '${BATCH_DFS}'). Skipping."
      FAILED_BATCHES+=("$BATCH_ID")
      continue
    fi
    if [ "$BATCH_DFS" -lt "$THREADS" ]; then
      PIPELINE_WIDTH=$BATCH_DFS
      echo "  [Cap] Batch ${BATCH_ID}: ${BATCH_DFS} DFs, fewer than THREADS = ${THREADS} --> pipeline width ${PIPELINE_WIDTH}"
    fi
  fi

  # Per-batch working directory: O2 scratch files stay contained here
  BATCH_WORK_DIR="${CONSUMER_TEMP}/work_${BATCH_ID}"
  mkdir -p "$BATCH_WORK_DIR"

  # Build the O2 input list for this batch (prepend "file:" prefix)
  BATCH_INPUT_LIST="${BATCH_WORK_DIR}/inputs.txt"
  awk '{print "file:"$0}' "$BATCH_FILE" > "$BATCH_INPUT_LIST"

  BATCH_LOG="${CONSUMER_LOGS}/batch_${BATCH_ID}_${CONS_SUFFIX}.log"
  # Per-batch result files live in the temp staging area alongside the batch
  # split files. They are deleted after hadd; only the merged final output
  # lands in results_consumer/.
  BATCH_OUTPUT="${CONSUMER_TEMP}/ConsumerResults_${CONS_SUFFIX}_${BATCH_ID}.root"

  # Run the consumer from inside the batch work directory
  cd "$BATCH_WORK_DIR" || exit 1

  echo "  [O2] Launching consumer for batch ${BATCH_ID}..."

  # time \
  # o2-analysis-lf-lambdajetpolarizationionsderived \
  #     -b \
  #     --configuration "json://${JSON_CONSUMER_CONFIG}" \
  #     --pipeline "lambdajetpolarizationionsderived:${THREADS}" \
  #     --readers "$READERS" \
  #     --aod-file "@${BATCH_INPUT_LIST}" \
  #     --aod-memory-rate-limit "$MEM_RATE_LIMIT" \
  #     --shm-segment-size "$SHM_SIZE" \
  #     > "$BATCH_LOG" 2>&1
  # The braces catch only the time report: O2's own output is already redirected to BATCH_LOG inside them.
  { time \
  "${NUMA_PREFIX[@]}" \
  o2-analysis-lf-lambdajetpolarizationionsderived \
      -b \
      --configuration "json://${JSON_CONSUMER_CONFIG}" \
      --pipeline "lambdajetpolarizationionsderived:${PIPELINE_WIDTH}" \
      --aod-file "@${BATCH_INPUT_LIST}" \
      --aod-memory-rate-limit "$MEM_RATE_LIMIT" \
      --shm-segment-size "$SHM_SIZE" \
      > "$BATCH_LOG" 2>&1 ; } 2> "${BATCH_WORK_DIR}/time.txt"

  EXIT_CODE=$?

  cd "$WORK_DIR" || exit 1

  # Busy cores = CPU time / wall time. The CPU time covers every pipeline device, not only the driver: the driver
  # reaps its devices, and a reaped child's CPU time is added to its parent's. The tr guards against a locale that
  # writes the time with a decimal comma.
  tail -n 1 "${BATCH_WORK_DIR}/time.txt" | tr ',' '.' >> "$BATCH_TIMES"
  tail -n 1 "$BATCH_TIMES" | awk -v id="$BATCH_ID" \
    '{ printf "  [Time] Batch %s: wall %.1f min, busy cores %.1f\n", id, $1 / 60, ($1 > 0 ? ($2 + $3) / $1 : 0) }'

  # ==============================================================================
  # --- LOG CLEANUP STEP --- Remove I/O and DPL reader logs in-place:
  # (those pesky "[3893260:internal-dpl-aod-reader]: [01:15:44][INFO]" lines that consume the whole file!)
  # ==============================================================================
  echo "  [Log Cleanup] Removing verbose I/O lines from batch ${BATCH_ID} log..."
  sed -i -E '/lfn=.*total_df=|internal-dpl-aod-reader.*Opening file: lfn=/d' "$BATCH_LOG"

  if [ $EXIT_CODE -eq 0 ]; then
    if [ -f "${BATCH_WORK_DIR}/AnalysisResults.root" ]; then
      mv "${BATCH_WORK_DIR}/AnalysisResults.root" "$BATCH_OUTPUT"
      echo "$BATCH_OUTPUT" >> "$MERGE_LIST"
      echo "  [OK] Batch ${BATCH_ID} done -> $(basename "$BATCH_OUTPUT")"
    else
      echo "  [WARN] Batch ${BATCH_ID}: O2 exited 0 but AnalysisResults.root not found."
      echo "         Check log: ${BATCH_LOG}"
      FAILED_BATCHES+=("$BATCH_ID")
    fi
  else
    echo "  [FAIL] Batch ${BATCH_ID} exited with code ${EXIT_CODE}. Skipping."
    echo "         Check log: ${BATCH_LOG}"
    FAILED_BATCHES+=("$BATCH_ID")
  fi

  # Remove the per-batch work directory regardless of outcome; logs are safe
  # in CONSUMER_LOGS and batch results (if any) are in CONSUMER_TEMP.
  rm -rf "$BATCH_WORK_DIR"

done

# ==============================================================================
# 7. REPORT FAILED BATCHES
# ==============================================================================
if [ ${#FAILED_BATCHES[@]} -gt 0 ]; then
  echo ""
  echo "========================================================"
  echo "  WARNING: The following batches failed or produced no output:"
  for B in "${FAILED_BATCHES[@]}"; do
    echo "    batch_${B}  ->  log: ${CONSUMER_LOGS}/batch_${B}_${CONS_SUFFIX}.log"
  done
  echo "  The final merged file will be based on the successful batches only."
  echo "========================================================"
fi

# ==============================================================================
# 8. MERGE BATCH RESULTS
# ==============================================================================
SUCCESSFUL=$(wc -l < "$MERGE_LIST")
FINAL_OUTPUT="${CONSUMER_RESULTS}/ConsumerResults_${CONS_SUFFIX}.root"

echo ""
echo "========================================================"
echo "  Merging ${SUCCESSFUL} / ${NUM_BATCHES} batch result(s)..."
echo "========================================================"

if [ "$SUCCESSFUL" -eq 0 ]; then
  echo "Error: No batches produced output. Nothing to merge."
  exit 1
fi

# The final file only ever reaches results_consumer/ through a rename, which is atomic within one filesystem (the
# staging area sits inside WORK_DIR, next to it). hadd writes its output progressively, and since run_all_wagons.sh
# processes several wagons at once, another wagon's Step 6 may be reading this very file as its MC or pp reference
# while it is being produced: with the rename, a reader sees either the previous complete file or the new one.
MERGED_STAGE="${CONSUMER_TEMP}/ConsumerResults_${CONS_SUFFIX}.root"
if [ "$SUCCESSFUL" -eq 1 ]; then
  # Only one batch succeeded: rename instead of running hadd on a single file
  mv "$(cat "$MERGE_LIST")" "$FINAL_OUTPUT"
else
  if ! hadd -f "$MERGED_STAGE" $(cat "$MERGE_LIST"); then
    # The staging area holds the only copy of the per-batch results, so the EXIT cleanup must not remove it
    trap - EXIT
    echo "Error: hadd failed. Per-batch results kept in: ${CONSUMER_TEMP}"
    echo "       (until the next run of this config, which clears that folder at startup)"
    exit 1
  fi
  mv "$MERGED_STAGE" "$FINAL_OUTPUT"
fi

# Delete intermediate per-batch result files (keep only the merged output)
while IFS= read -r BATCH_RESULT || [ -n "$BATCH_RESULT" ]; do
  [ -f "$BATCH_RESULT" ] && rm -f "$BATCH_RESULT"
done < "$MERGE_LIST"

# Save a copy of the config used for this run
cp "$JSON_CONSUMER_CONFIG" "${CONSUMER_CONFIGS}/consumer-config_${CONS_SUFFIX}.json"

# Summed over every batch, failed ones included (their time was spent all the same).
# run_all_wagons.sh copies this line, after "Timing  : ", onto its own [1/7] progress line.
TIMING_SUMMARY=$(awk -v threads="$THREADS" '{ wall += $1; cpu += $2 + $3; n++ }
  END { if (wall > 0) printf "wall %.1f min, busy cores %.1f/%d over %d batch(es)", wall / 60, cpu / wall, threads, n }' "$BATCH_TIMES")

echo ""
echo "SUCCESS."
echo "  Timing  : ${TIMING_SUMMARY}"
# Merged / total. run_all_wagons.sh reads this line too: a shortfall turns its [1/7] line into PARTIAL, since the
# exit code is 0 and the output file exists either way
echo "  Batches : ${SUCCESSFUL}/${NUM_BATCHES}"
echo "  Output  : ${FINAL_OUTPUT}"
echo "  Logs    : ${CONSUMER_LOGS}/"
echo "  Config  : ${CONSUMER_CONFIGS}/consumer-config_${CONS_SUFFIX}.json"
if [ ${#FAILED_BATCHES[@]} -gt 0 ]; then
  echo "  NOTE    : ${#FAILED_BATCHES[@]} batch(es) failed -- results are partial."
fi