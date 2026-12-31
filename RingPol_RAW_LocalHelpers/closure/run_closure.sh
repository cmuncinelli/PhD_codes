#!/usr/bin/env bash

###############################################################################
# Script name:
#   run_closure.sh
#
# Purpose:
#   Closure test of the post-processing: after a change that should not alter any
#   result (a cleanup, a file that was split, a folder that moved), are the plots,
#   the numbers and the logs still the same?
#
#   It takes two versions of RingPol_RAW_LocalHelpers/: an earlier commit, and this
#   checkout as it is now, with its uncommitted changes. Each one is copied to a
#   sandbox, compiled, and run there with its own run_all_wagons.sh (Steps 2 to 7)
#   on the same inputs. Then every output is compared. Neither the checkout nor the
#   real wagons are written to.
#
#   While they run, the terminal shows the progress of the new version, and of the
#   earlier one only the lines of its coordinator ([main]) and its failures.
#
#   What is compared:
#     - the outcome of each step (OK, FAILED, SKIPPED)
#     - every object of every .root file (comparePostProcessing.cxx)
#     - the logs, line by line, without folder names and times
#
# Usage:
#   ./run_closure.sh [OPTIONS] [BEFORE]
#
#   BEFORE : the commit, branch or tag to compare with (default: master). Not older
#            than this folder, since run_all_wagons.sh had no sandbox mode before it.
#
# Options:
#   -q, --quick          A smaller test: only the pp wagon (whose summary also has the OO column),
#                        fewer configurations, and fewer replicas of the template. For the changes
#                        along the way: the last word is the full test.
#   -r, --real ID        Use the ConsumerResults files of train ID (in either registry)
#                        instead of synthetic ones, with the real reference folders. Can be
#                        given more than once. Step 7 is skipped.
#   -s, --self           Compare this checkout with itself. Anything but CLOSED means that
#                        something in the code is random.
#   -m, --map FILE       What moved, was removed or is new on purpose (comparePostProcessing.cxx).
#   -t, --tolerance T    Relative tolerance of the numbers in the .root files (default: 0).
#   -j, --slots N        Slots of each of the two runs (default: 4).
#   -w, --work-dir DIR   Where the sandboxes go (default: WORK_DIR below).
#       --clean          Delete the outputs of earlier tests, and exit.
#   -h, --help           Show this help message.
#
# Exit codes:
#   0 : closed
#   1 : there are differences
#   2 : the test could not be made
#
# The outputs of BEFORE are kept, so testing another change against the same commit
# only runs the new version. The work folder:
#
#   bin/    : the two tools of this folder, compiled. bin/before/ and bin/after/ link to the
#             programs of the two versions of the latest test
#   data/   : the synthetic files, one folder per version of their recipe
#   runs/   : one folder per run, with its repo/, its wagons/ and its coordinator.out. The
#             report of a test is closure.txt, in the folder of the new version
#
# On the compilation:
#   Both versions are compiled with -O2 -ffp-contract=off, and not with the flags of a
#   normal run. With -march=native the compiler merges products and sums into single
#   instructions (FMA) that round differently, and which ones it merges depends on the
#   code around them: moving a function to another file could change the last digit of
#   a result. Without it, the same operations always give the same bits.
#
###############################################################################

set -o pipefail

WORK_DIR="/home/users/cicerodm/RingPol/closure"

# ==============================================================================
# THE SYNTHETIC WAGONS
# ==============================================================================
# An OO wagon, the full pp one, the part of pp that was analysed first, and a small MC reference. Together they feed every
# block of the summaries. Each list has the suffixes of the configurations, "" being the nominal one.
# The quick test runs the pp wagon alone: its summary has the OO column too, from its reference, and it is the only one with
# SubsampleComparison/. Of the configurations, it only has those that some block needs to draw anything at all.
OO_CONFIGS=("" _analysisCuts _MixedEventProxies _MixedEventProxies_analysisCuts _maxCent50 _MixedEventProxies_maxCent50 _MixedEventProxies_maxCent50_10resamples
            _forceRandJet _forceRandJet_maxCent50 _forceRotatedJet_maxCent50 _forcePerpToJet _excludeOutOfPeak _useRingZ _useRingZ_MixedEventProxies
            _useRingZ_maxCent50 _useRingZ_MixedEventProxies_maxCent50)
OO_CONFIGS_QUICK=("" _MixedEventProxies _maxCent50 _MixedEventProxies_maxCent50 _forceRotatedJet_maxCent50 _useRingZ_maxCent50 _useRingZ_MixedEventProxies_maxCent50)
PP_CONFIGS=("" _analysisCuts _MixedEventProxies _useRingZ _useRingZ_MixedEventProxies) # As in the Hyperloop train
PP_CONFIGS_QUICK=("" _MixedEventProxies _useRingZ _useRingZ_MixedEventProxies)

# ==============================================================================
# ARGUMENTS
# ==============================================================================
print_help() {
  awk '/^# Usage:/{show=1} show && /^##########/{exit} show' "$0" | sed 's/^# \{0,1\}//'
  exit 0
}

fail() {
  echo "Error: $*" >&2
  exit 2
}

QUICK=0
SELF=0
CLEAN=0
SLOTS=4
REAL_TRAINS=()
COMPARE_OPTIONS=()
BEFORE=""
while [ $# -gt 0 ]; do
  case "$1" in
    -h|--help)      print_help ;;
    -q|--quick)     QUICK=1; shift ;;
    -s|--self)      SELF=1; shift ;;
    --clean)        CLEAN=1; shift ;;
    -r|--real)      REAL_TRAINS+=("$2"); shift 2 || fail "--real needs a train ID" ;;
    -m|--map)       COMPARE_OPTIONS+=(--map "$(realpath "$2")"); [ -f "$2" ] || fail "map not found: $2"; shift 2 ;;
    -t|--tolerance) COMPARE_OPTIONS+=(--tolerance "$2"); shift 2 || fail "--tolerance needs a value" ;;
    -j|--slots)     SLOTS="$2"; shift 2 || fail "--slots needs a value" ;;
    -w|--work-dir)  WORK_DIR="$2"; shift 2 || fail "--work-dir needs a folder" ;;
    -*)             fail "unknown option: $1. Use --help for usage." ;;
    *)              [ -z "$BEFORE" ] || fail "only one commit to compare with, got ${BEFORE} and $1"; BEFORE="$1"; shift ;;
  esac
done
[[ "$SLOTS" =~ ^[1-9][0-9]*$ ]] || fail "the number of slots must be a positive integer, got: '${SLOTS}'"
[ $SELF -eq 1 ] && [ -n "$BEFORE" ] && fail "--self compares this checkout with itself: it takes no commit"
BEFORE="${BEFORE:-master}"

CLOSURE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(git -C "$CLOSURE_DIR" rev-parse --show-toplevel)" || fail "not inside a git repository: ${CLOSURE_DIR}"
FRAMEWORK="RingPol_RAW_LocalHelpers"

mkdir -p "$WORK_DIR" || exit 2
WORK_DIR="$(cd "$WORK_DIR" && pwd)"
MARKER="${WORK_DIR}/.ringpol_closure" # Says that this folder is ours: --clean only works where it is
if [ ! -f "$MARKER" ] && [ -n "$(ls -A "$WORK_DIR")" ]; then
  fail "${WORK_DIR} is not empty, and was not made by this script. Choose another --work-dir."
fi
touch "$MARKER"
mkdir -p "${WORK_DIR}/bin" "${WORK_DIR}/data" "${WORK_DIR}/runs"

if [ $CLEAN -eq 1 ]; then
  shopt -s nullglob
  OLD_RUNS=("${WORK_DIR}"/runs/before_* "${WORK_DIR}"/runs/after_*)
  if [ ${#OLD_RUNS[@]} -gt 0 ]; then
    du -sch "${OLD_RUNS[@]}"
    rm -r -- "${OLD_RUNS[@]}"
  fi
  rm -f -- "${WORK_DIR}"/bin/before/*.exe "${WORK_DIR}"/bin/after/*.exe # They link to what was just deleted
  echo "Deleted ${#OLD_RUNS[@]} run(s) from ${WORK_DIR}/runs."
  exit 0
fi

command -v root-config > /dev/null || fail "root-config not found: load the O2 environment first"
export DISPLAY="${DISPLAY:-none}" # Nothing here opens a window. Without any value, every ROOT program warns about it
export RINGPOL_HOST="${RINGPOL_HOST:-$(hostname -s)}" # Read by common/train_registry.sh, here and in the sandboxes

BEFORE_COMMIT="" # Stays empty with --self
if [ $SELF -eq 0 ]; then
  BEFORE_COMMIT=$(git -C "$REPO" rev-parse --verify --quiet "${BEFORE}^{commit}") || fail "not a commit, branch or tag of this repository: ${BEFORE}"
  coordinator_has() { git -C "$REPO" grep -q "$1" "$BEFORE_COMMIT" -- "$FRAMEWORK/*run_all_wagons.sh"; }
  coordinator_has RINGPOL_SETTINGS || fail "${BEFORE} is older than this test: its run_all_wagons.sh has no sandbox mode (RINGPOL_SETTINGS)"
fi

# ==============================================================================
# TOOLS AND INPUTS
# ==============================================================================
for TOOL in makeSyntheticConsumer comparePostProcessing; do
  if [ ! -x "${WORK_DIR}/bin/${TOOL}.exe" ] || [ "${CLOSURE_DIR}/${TOOL}.cxx" -nt "${WORK_DIR}/bin/${TOOL}.exe" ]; then
    echo "Compiling ${TOOL}.cxx..."
    g++ -O2 -Wall -Wextra $(root-config --cflags) -o "${WORK_DIR}/bin/${TOOL}.exe" "${CLOSURE_DIR}/${TOOL}.cxx" $(root-config --glibs) || exit 2
  fi
done
MAKE_SYNTHETIC="${WORK_DIR}/bin/makeSyntheticConsumer.exe"
LAYOUT="${CLOSURE_DIR}/consumer_layout.txt"

if [ $QUICK -eq 1 ]; then
  OO_CONFIGS=("${OO_CONFIGS_QUICK[@]}")
  PP_CONFIGS=("${PP_CONFIGS_QUICK[@]}")
fi

# Writes the synthetic files in $1. BothHyperons is the sum of the two species, and the full pp sample is the sum of its
# medium part and the rest, as in the data. The mixed events of the two pp samples are not related: each run borrowed its own jets.
write_synthetic_data() {
  local OUT="$1" SUFFIX SPECIES SEED=100
  mkdir -p "$OUT"/{OO,PP,PPmedium,MC}/results_consumer "$OUT"/{OO,PP}/AO2Ds "$OUT/PPrest" || return 1
  for SPECIES in JustLambda JustAntiLambda; do
    for SUFFIX in "${OO_CONFIGS[@]}"; do
      echo "$OUT/OO/results_consumer/ConsumerResults_${SPECIES}${SUFFIX}.root $(( SEED += 1 )) 0.3 0.05"
    done
    for SUFFIX in "${PP_CONFIGS[@]}"; do
      echo "$OUT/PPmedium/results_consumer/ConsumerResults_${SPECIES}${SUFFIX}.root $(( SEED += 1 )) 0.1 0.01"
      if [[ "$SUFFIX" == *MixedEvent* ]]; then
        echo "$OUT/PP/results_consumer/ConsumerResults_${SPECIES}${SUFFIX}.root $(( SEED += 1 )) 0.6 0.01"
      else
        echo "$OUT/PPrest/ConsumerResults_${SPECIES}${SUFFIX}.root $(( SEED += 1 )) 0.5 0.01"
      fi
    done
    echo "$OUT/MC/results_consumer/ConsumerResults_${SPECIES}.root $(( SEED += 1 )) 0.3 0.0"
  done | xargs -P 4 -L 1 "$MAKE_SYNTHETIC" "$LAYOUT" > /dev/null || return 1
  {
    for SUFFIX in "${OO_CONFIGS[@]}"; do
      printf '%s\0' "$OUT/OO/results_consumer/ConsumerResults_BothHyperons${SUFFIX}.root" "$OUT/OO/results_consumer/ConsumerResults_Just"{Lambda,AntiLambda}"${SUFFIX}.root"
    done
    printf '%s\0' "$OUT/MC/results_consumer/ConsumerResults_BothHyperons.root" "$OUT/MC/results_consumer/ConsumerResults_Just"{Lambda,AntiLambda}.root
    for SPECIES in JustLambda JustAntiLambda; do
      for SUFFIX in "${PP_CONFIGS[@]}"; do
        [[ "$SUFFIX" == *MixedEvent* ]] && continue
        printf '%s\0' "$OUT/PP/results_consumer/ConsumerResults_${SPECIES}${SUFFIX}.root" "$OUT/PPmedium/results_consumer/ConsumerResults_${SPECIES}${SUFFIX}.root" \
                      "$OUT/PPrest/ConsumerResults_${SPECIES}${SUFFIX}.root"
      done
    done
  } | xargs -0 -P 4 -n 3 hadd > /dev/null 2>&1 || return 1
  rm -r -- "$OUT/PPrest"
  local WAGON FILE
  for WAGON in OO PP; do
    for FILE in 1 2 3; do
      "$MAKE_SYNTHETIC" --ao2d "$OUT/$WAGON/AO2Ds/AO2D_${FILE}.root" $(( SEED += 1 )) 1500 > /dev/null || return 1
    done
  done
}

if [ ${#REAL_TRAINS[@]} -eq 0 ]; then
  # The recipe of the files: the layout, the code that writes them, and the lists above
  DATA_KEY=$({ cat "$LAYOUT" "${CLOSURE_DIR}/makeSyntheticConsumer.cxx"; declare -f write_synthetic_data; echo "${OO_CONFIGS[*]} | ${PP_CONFIGS[*]}"; } | sha1sum | cut -c1-10)
  DATA_DIR="${WORK_DIR}/data/${DATA_KEY}"
  if [ ! -d "$DATA_DIR" ]; then
    echo "Writing the synthetic files (once)..."
    PARTIAL_DIR="${DATA_DIR}.partial_$$" # Renamed at the end, so an interrupted attempt is never taken for a finished one
    write_synthetic_data "$PARTIAL_DIR" || fail "could not write the synthetic files, see ${PARTIAL_DIR}"
    mv "$PARTIAL_DIR" "$DATA_DIR" || exit 2
  fi
  WAGON_ROWS=() # ID, dataset, wagon, system, real folder
  [ $QUICK -eq 0 ] && WAGON_ROWS+=("1 OO Synthetic OO ${DATA_DIR}/OO")
  WAGON_ROWS+=("2 PP Synthetic pp ${DATA_DIR}/PP")
else
  source "${REPO}/${FRAMEWORK}/common/train_registry.sh" || exit 2
  WAGON_ROWS=()
  for TRAIN in "${REAL_TRAINS[@]}"; do
    FOUND=0
    for REGISTRY in "${REPO}/${FRAMEWORK}"/{DerivedDataHY/train_registry.conf,ConsumerResultsHY/consumer_registry.conf}; do
      read_registry "$REGISTRY" || exit 2
      find_train "$TRAIN" > /dev/null || continue
      FOUND=1
      ls "${REG_DIRS[$REG_ROW]}"/results_consumer/ConsumerResults_*.root > /dev/null 2>&1 || fail "no ConsumerResults_*.root in ${REG_DIRS[$REG_ROW]}/results_consumer"
      WAGON_ROWS+=("$TRAIN ${REG_DATASETS[$REG_ROW]} ${REG_WAGONS[$REG_ROW]} ${REG_SYSTEMS[$REG_ROW]} ${REG_DIRS[$REG_ROW]}")
    done
    [ $FOUND -eq 1 ] || fail "train ${TRAIN} is in neither registry"
  done
  DATA_KEY="real-$(IFS=-; echo "${REAL_TRAINS[*]}")"
  # The files may have changed since BEFORE ran on them
  DATA_KEY+="-$(for ROW in "${WAGON_ROWS[@]}"; do stat -L -c '%n %s %Y' "${ROW##* }"/results_consumer/ConsumerResults_*.root; done | sha1sum | cut -c1-10)"
fi

# In an older version, a summary did not wait for a reference wagon of the same run, so its output depended on the timing
if [ $SELF -eq 0 ] && [ ${#WAGON_ROWS[@]} -gt 1 ] && ! coordinator_has wait_for_jobs; then
  fail "in ${BEFORE}, run_all_wagons.sh does not wait for the reference wagons: compare it on one wagon at a time (--quick, or one --real)"
fi

# ==============================================================================
# THE TWO RUNS
# ==============================================================================

# Copies a version of the framework to $2/repo. $1: a commit, or "" for the files of this checkout
export_version() {
  mkdir -p "$2/repo" || return 1
  if [ -n "$1" ]; then
    git -C "$REPO" archive "$1" "$FRAMEWORK" | tar -x -C "$2/repo"
  else
    # Tracked and new files, but not the ignored ones (the executables). A file that was deleted but not committed is still listed
    (cd "$REPO" && git ls-files -z --cached --others --exclude-standard -- "$FRAMEWORK" | while IFS= read -r -d '' FILE; do [ -e "$FILE" ] && printf '%s\0' "$FILE"; done \
      | tar --null -T - -c) | tar -x -C "$2/repo"
  fi
}

# Links the inputs in $1/wagons, and writes the registry and the settings of its coordinator
prepare_sandbox() {
  local RUN="$1" ROW ID DATASET WAGON SYSTEM SOURCE FOLDER FILE NAME
  mkdir -p "$RUN/configs"
  : > "$RUN/registry.conf"
  : > "$RUN/coordinator.out"
  {
    echo "PROCESSING_HOST=\"${RINGPOL_HOST}\""
    echo "COORD_LOG_DIR=\"${RUN}/coordinator_logs\""
    echo "NUM_SLOTS=${SLOTS}"
    echo "POLL_INTERVAL=1"
    echo "FORENSICS_JOBS=${SLOTS}"
    echo "OPTIMIZATION_FLAGS_OVERRIDE=\"-O2 -ffp-contract=off$( [ $QUICK -eq 1 ] && echo " -DRINGPOL_QUICK_CLOSURE" )\""
  } > "$RUN/settings.sh"
  for ROW in "${WAGON_ROWS[@]}"; do
    read -r ID DATASET WAGON SYSTEM SOURCE <<< "$ROW"
    FOLDER="$RUN/wagons/$DATASET"
    [ "$WAGON" != "-" ] && FOLDER+="/$WAGON"
    mkdir -p "$FOLDER/results_consumer"
    echo "$ID $DATASET $WAGON $RUN/wagons $RINGPOL_HOST $SYSTEM true" >> "$RUN/registry.conf"
    for FILE in "$SOURCE"/results_consumer/ConsumerResults_*.root; do
      ln -s "$FILE" "$FOLDER/results_consumer/"
      NAME=$(basename "$FILE" .root)
      # With -p the coordinator only reads the names of the configurations
      touch "$RUN/configs/dpl-config-DerivedConsumer-${NAME#ConsumerResults_}.json"
    done
    if [ ${#REAL_TRAINS[@]} -eq 0 ]; then
      ln -s "$SOURCE/AO2Ds" "$FOLDER/AO2Ds"
    else
      # A wagon that is the reference of the others has to recognise itself in the sandbox
      echo "[ \"\$PP_REF_DIR\" = \"${SOURCE}/results_consumer\" ] && PP_REF_DIR=\"${FOLDER}/results_consumer\"" >> "$RUN/settings.sh"
      echo "[ \"\$OO_REF_DIR\" = \"${SOURCE}/results_consumer\" ] && OO_REF_DIR=\"${FOLDER}/results_consumer\"" >> "$RUN/settings.sh"
    fi
  done
  if [ ${#REAL_TRAINS[@]} -eq 0 ]; then
    {
      echo "OO_REF_DIR=\"$( [ $QUICK -eq 1 ] && echo "$DATA_DIR/OO" || echo "$RUN/wagons/OO/Synthetic" )/results_consumer\""
      echo "PP_REF_DIR=\"${RUN}/wagons/PP/Synthetic/results_consumer\""
      echo "PP_SUBSAMPLE_DIR=\"${DATA_DIR}/PPmedium/results_consumer\""
      echo "MC_REF_DIR=\"${DATA_DIR}/MC/results_consumer\""
      echo "TOY_MODEL_PATH=\"\"" # There is no synthetic toy model: only --real covers its plots
    } >> "$RUN/settings.sh"
  fi
  echo "true" >> "$RUN/settings.sh" # The exit code of the file must not be the one of its last test
}

# Runs the coordinator of the version in $1, which leaves its exit code and its duration there
run_version() {
  local RUN="$1" COORDINATOR EXIT_CODE=0 START=$SECONDS OPTIONS=(-p)
  COORDINATOR=$(find "$RUN/repo/$FRAMEWORK" -name run_all_wagons.sh)
  [ ${#REAL_TRAINS[@]} -gt 0 ] && OPTIONS+=(-f)
  # In a process group of its own, so that stop_runs can reach the coordinator and everything it started
  RINGPOL_REPO_DIR="$RUN/repo" RINGPOL_SETTINGS="$RUN/settings.sh" \
    setsid bash "$COORDINATOR" "${OPTIONS[@]}" "$RUN/registry.conf" "$RUN/configs" >> "$RUN/coordinator.out" 2>&1 < /dev/null &
  local COORDINATOR_PID=$!
  echo $COORDINATOR_PID > "$RUN/coordinator.pid"
  wait $COORDINATOR_PID || EXIT_CODE=$?
  while pgrep -g $COORDINATOR_PID > /dev/null; do sleep 0.2; done # Its output goes through a tee, which can be a little behind
  echo "$EXIT_CODE $(( SECONDS - START ))" > "$RUN/finished"
}

# Shows the output of the run in $1 as it is written, until process $2 ends. $3: "all", or "main" for the coordinator's own
# lines and the failures
show_progress() {
  local LABEL="after " FILTER='.*'
  [ "$1" = "$BEFORE_RUN" ] && LABEL="before"
  [ "$3" = "main" ] && FILTER='\[main\]|FAILED|[Ee]rror:'
  tail -n +1 -f --pid="$2" "$1/coordinator.out" 2> /dev/null | grep --line-buffered -E "$FILTER" | sed -u "s/^/  ${LABEL} | /"
}

# Ctrl+C does not reach what a script runs in the background, so the two runs would go on without us
stop_runs() {
  echo ""
  echo "Interrupted: stopping the runs. They cannot be reused."
  kill "${RUN_PIDS[@]}" 2> /dev/null # First, or they would take the interrupted coordinators for finished ones
  local RUN
  for RUN in "${TO_RUN[@]}"; do
    [ -f "$RUN/coordinator.pid" ] && kill -TERM -- "-$(cat "$RUN/coordinator.pid")" 2> /dev/null
  done
  exit 2
}

MODE=$( [ $QUICK -eq 1 ] && echo quick || echo full )
STAMP=$(date '+%Y-%m-%d_%H-%M-%S')
AFTER_RUN="${WORK_DIR}/runs/after_${STAMP}"
if [ $SELF -eq 1 ]; then
  BEFORE_RUN="${WORK_DIR}/runs/before_self_${STAMP}"
  BEFORE_LABEL="this checkout as well (--self)"
else
  BEFORE_RUN="${WORK_DIR}/runs/before_${BEFORE_COMMIT:0:10}_${MODE}_${DATA_KEY}"
  BEFORE_LABEL="${BEFORE} ($(git -C "$REPO" log -1 --format='%h %s' "$BEFORE_COMMIT" | cut -c1-70))"
fi

TO_RUN=()
if [ -f "$BEFORE_RUN/finished" ]; then
  BEFORE_LABEL+=", from an earlier test"
else
  if [ -d "$BEFORE_RUN" ]; then # Interrupted: nothing in it can be used
    rm -r -- "$BEFORE_RUN"
  fi
  export_version "$BEFORE_COMMIT" "$BEFORE_RUN" || fail "could not copy the version of ${BEFORE}"
  TO_RUN+=("$BEFORE_RUN")
fi
export_version "" "$AFTER_RUN" || fail "could not copy this checkout"
TO_RUN+=("$AFTER_RUN")
for RUN in "${TO_RUN[@]}"; do
  COORDINATORS=$(find "$RUN/repo/$FRAMEWORK" -name run_all_wagons.sh | wc -l)
  [ "$COORDINATORS" -eq 1 ] || fail "expected one run_all_wagons.sh in ${RUN}/repo, found ${COORDINATORS}"
  prepare_sandbox "$RUN" || fail "could not prepare ${RUN}"
done

REPORT="${AFTER_RUN}/closure.txt"
{
  echo "========================================================"
  echo "  run_closure.sh"
  echo "  Before : ${BEFORE_LABEL}"
  echo "  After  : this checkout ($(git -C "$REPO" log -1 --format=%h)$( [ -n "$(git -C "$REPO" status --porcelain -- "$FRAMEWORK")" ] && echo ", with uncommitted changes" ))"
  echo "  Test   : ${MODE}, on $( [ ${#REAL_TRAINS[@]} -eq 0 ] && echo "synthetic files" || echo "the real files of ${REAL_TRAINS[*]}" )"
  echo "  Folders: ${BEFORE_RUN}"
  echo "           ${AFTER_RUN}"
  echo "========================================================"
} | tee "$REPORT"
echo "Running $( [ ${#TO_RUN[@]} -eq 2 ] && echo "both versions at the same time" || echo "the new version" )..."
RUN_PIDS=()
PROGRESS_PIDS=()
trap stop_runs INT TERM
for RUN in "${TO_RUN[@]}"; do
  run_version "$RUN" &
  RUN_PIDS+=($!)
  show_progress "$RUN" $! "$( [ "$RUN" = "$AFTER_RUN" ] && echo all || echo main )" &
  PROGRESS_PIDS+=($!)
done
wait "${RUN_PIDS[@]}"
wait "${PROGRESS_PIDS[@]}"
trap - INT TERM

# From here on, everything goes to the report as well. The tee has to end before the script does, or its last lines would come
# after the prompt
exec > >(tee -a "$REPORT") 2>&1
TEE_PID=$!
finish_report() {
  local EXIT_CODE=$?
  exec >&- 2>&-
  wait "$TEE_PID"
  exit $EXIT_CODE
}
trap finish_report EXIT

echo ""
echo "---- Times (compilation included in the first two) ----"
for RUN in "$BEFORE_RUN" "$AFTER_RUN"; do
  read -r EXIT_CODE DURATION < "$RUN/finished"
  echo "  $( [ "$RUN" = "$BEFORE_RUN" ] && echo "Before" || echo "After " ) : $(( DURATION / 60 )) min $(( DURATION % 60 )) s"
  if [ "$EXIT_CODE" -ne 0 ] && ! grep -q '\[2/7\]' "$RUN/coordinator.out"; then # Exit codes of failed steps are for the comparison below
    tail -n 15 "$RUN/coordinator.out"
    mv "$RUN/finished" "$RUN/failed"
    fail "the coordinator did not get to run any step, see ${RUN}/coordinator.out"
  fi
done

# Seconds that Step 6 took for the wagon $2 in the run $1, from the times on the coordinator's lines
summary_seconds() {
  awk -v label="$2" '
    index($0, "[main] " label " [6/7]") {
      split($2, t, ":"); now = t[1] * 3600 + t[2] * 60 + t[3]
      if (/: running/) start = now
      if (/: -> OK/) { print (now - start + 86400) % 86400; exit } # Past midnight, the clock starts again
    }' "$1/coordinator.out"
}
for ROW in "${WAGON_ROWS[@]}"; do
  read -r _ DATASET WAGON _ <<< "$ROW"
  LABEL="$DATASET"
  [ "$WAGON" != "-" ] && LABEL+="/$WAGON"
  echo "  Summary plots of ${LABEL} : $(summary_seconds "$BEFORE_RUN" "$LABEL") s before, $(summary_seconds "$AFTER_RUN" "$LABEL") s after"
done

echo ""
echo "---- Programs ----"
# The same source gives the same program, byte by byte, so this also shows that the two versions were really compiled apart
for SIDE in before after; do
  mkdir -p "${WORK_DIR}/bin/${SIDE}"
  rm -f -- "${WORK_DIR}/bin/${SIDE}"/*.exe
  while IFS= read -r PROGRAM; do
    ln -s "$PROGRAM" "${WORK_DIR}/bin/${SIDE}/"
  done < <(find "$( [ $SIDE = before ] && echo "$BEFORE_RUN" || echo "$AFTER_RUN" )/repo/$FRAMEWORK" -name '*.exe')
done
SAME_PROGRAMS=0
while IFS= read -r PROGRAM; do
  if [ ! -e "${WORK_DIR}/bin/before/${PROGRAM}" ] || [ ! -e "${WORK_DIR}/bin/after/${PROGRAM}" ]; then
    echo "  ${PROGRAM} : only $( [ -e "${WORK_DIR}/bin/before/${PROGRAM}" ] && echo before || echo after )"
  elif cmp -s "${WORK_DIR}/bin/before/${PROGRAM}" "${WORK_DIR}/bin/after/${PROGRAM}"; then
    SAME_PROGRAMS=$(( SAME_PROGRAMS + 1 ))
  else
    echo "  ${PROGRAM} : two different programs"
    echo "    ${WORK_DIR}/bin/before/${PROGRAM}"
    echo "    ${WORK_DIR}/bin/after/${PROGRAM}"
  fi
done < <(cd "${WORK_DIR}/bin" && ls before after | grep '\.exe$' | sort -u)
echo "  ${SAME_PROGRAMS} with the same bytes in both versions: nothing changed in their source, or only comments"

# ==============================================================================
# THE COMPARISON
# ==============================================================================
CLOSED=1

echo ""
echo "---- Steps ----"
# "[S2] PP/Synthetic [3/7] sigExtract : JustLambda  -> OK": without the time, the slot, and the path of the log
step_outcomes() {
  grep -E '\[[0-9-]+/7\].*(->|SKIPPED)' "$1/coordinator.out" | sed -E 's/^[0-9-]+ [0-9:]+ +//; s/^\[[A-Za-z0-9]+\] //; s/ *\(log: [^)]*\)//' | sort
}
FAILED_IN_BOTH=$(comm -12 <(step_outcomes "$BEFORE_RUN") <(step_outcomes "$AFTER_RUN") | grep -c FAILED)
if diff <(step_outcomes "$BEFORE_RUN") <(step_outcomes "$AFTER_RUN") > "$AFTER_RUN/steps.diff"; then
  echo " Same outcome in all $(step_outcomes "$AFTER_RUN" | wc -l) steps (${FAILED_IN_BOTH} of them FAILED in both)"
  step_outcomes "$AFTER_RUN" | grep FAILED | head -n 5 | sed 's/^/   /'
else
  CLOSED=0
  echo " DIFFERENT (< before, > after):"
  head -n 20 "$AFTER_RUN/steps.diff" | sed 's/^/   /'
fi

echo ""
echo "---- Plots and histograms ----"
"${WORK_DIR}/bin/comparePostProcessing.exe" "$BEFORE_RUN/wagons" "$AFTER_RUN/wagons" "${COMPARE_OPTIONS[@]}" --report "$AFTER_RUN/plots.txt"
COMPARE_EXIT=$?
[ $COMPARE_EXIT -le 1 ] || fail "the plots could not be compared, so this test says nothing. See ${AFTER_RUN}/coordinator.out"
[ $COMPARE_EXIT -eq 0 ] || CLOSED=0

echo ""
echo "---- Logs ----"
# Every other file of the wagons: today, the logs. Folder names, durations and process IDs are not results
text_files() { (cd "$1/wagons" && find . -type f ! -name '*.root' | sort); }
comparable() { sed -E -e "s#$1#<RUN>#g; s/ \[[0-9]+ s\]//g; s/(forensics_batches_)[0-9]+/\1<PID>/g" -e 's/[0-9]+(\.[0-9]+)? ?(s|ms|min|h)\b/<TIME>/g; s/[0-9]+:[0-9]{2}(:[0-9]{2})?/<TIME>/g' "$2"; }
diff <(text_files "$BEFORE_RUN") <(text_files "$AFTER_RUN") > "$AFTER_RUN/logs.diff" || { echo " Not the same files (< before, > after):"; head -n 10 "$AFTER_RUN/logs.diff" | sed 's/^/   /'; CLOSED=0; }
SAME_LOGS=0
CHANGED_LOGS=()
while IFS= read -r FILE; do
  if LOG_DIFF=$(diff <(comparable "$BEFORE_RUN" "$BEFORE_RUN/wagons/$FILE") <(comparable "$AFTER_RUN" "$AFTER_RUN/wagons/$FILE")); then
    SAME_LOGS=$(( SAME_LOGS + 1 ))
  else
    CHANGED_LOGS+=("$FILE")
    printf '\n%s\n%s\n' "==== ${FILE}" "$LOG_DIFF" >> "$AFTER_RUN/logs.diff"
  fi
done < <(comm -12 <(text_files "$BEFORE_RUN") <(text_files "$AFTER_RUN"))
echo " ${SAME_LOGS} identical, ${#CHANGED_LOGS[@]} DIFFERENT"
if [ ${#CHANGED_LOGS[@]} -gt 0 ]; then
  CLOSED=0
  printf '   %s\n' "${CHANGED_LOGS[@]:0:8}"
  [ ${#CHANGED_LOGS[@]} -gt 8 ] && echo "   ... and $(( ${#CHANGED_LOGS[@]} - 8 )) more"
  echo " The first lines (< before, > after). All of them: ${AFTER_RUN}/logs.diff"
  grep -E '^[<>]' "$AFTER_RUN/logs.diff" | head -n 10 | cut -c1-200 | sed 's/^/   /'
fi

echo ""
echo "---- To look at the summary plots yourself ----"
for ROW in "${WAGON_ROWS[@]}"; do
  read -r _ DATASET WAGON _ <<< "$ROW"
  FOLDER="wagons/${DATASET}"
  [ "$WAGON" != "-" ] && FOLDER+="/$WAGON"
  for RUN in "$BEFORE_RUN" "$AFTER_RUN"; do
    [ -f "$RUN/$FOLDER/results_consumer/auxiliarySummaryPlots.root" ] || continue
    echo "  $( [ "$RUN" = "$BEFORE_RUN" ] && echo "Before" || echo "After " ) : $RUN/$FOLDER/results_consumer/auxiliarySummaryPlots.root"
  done
done

echo ""
echo "========================================================"
echo "  RESULT: $( [ $CLOSED -eq 1 ] && echo "CLOSED" || echo "NOT CLOSED" )"
[ $FAILED_IN_BOTH -gt 0 ] && echo "  WARNING: ${FAILED_IN_BOTH} steps FAILED in both versions, so nothing they write was compared"
echo "  This report: ${REPORT}"
echo "  The outputs of every test so far take $(du -sh "${WORK_DIR}/runs" | cut -f1) (--clean deletes them)"
echo "========================================================"
[ $CLOSED -eq 1 ]
