#!/usr/bin/env bash

###############################################################################
# Script name:
#   run_all_wagons.sh
#
# Purpose:
#   Optional end-to-end wrapper that runs the full analysis chain for every
#   enabled wagon of a train registry file, against every consumer config
#   found in a given directory.
#
#   For each (wagon, config) pair it will:
#
#     1. Run runDerivedDataConsumer_HY.sh -> results_consumer/ConsumerResults_<SUFFIX>.root
#     2. Run extractDeltaErrors.cxx (ROOT) -> results_DeltaErr/
#     3. Run signalExtractionRing.cxx (ROOT) -> results_SigExtract/
#     4. Run makeCumulativeDCAdauProfile.cxx (ROOT)-> results_CumulativePlots/
#     5. Run auxiliaryPerConfigPlots.cxx (ROOT) -> results_AuxPerConfig/
#     6. Run auxiliarySummaryPlots.cxx (ROOT) -> results_consumer/auxiliarySummaryPlots.root (Cross-config)
#     7. Run zvtxBitForensics.cxx (ROOT) -> results_consumer/zvtxBitForensics.root (Per-wagon, parallel)
#
#   Steps 2, 4, and 5 each write into their own dedicated folder, mirroring how step 3 already uses results_SigExtract/,
#   instead of writing back into results_consumer/ itself.
#
#   Steps 2, 3, 4 and 5 are skipped for a given pair if step 1 fails or if the 
#   ConsumerResults file is missing.
#
#   Steps 6 and 7 run once per wagon rather than once per config. Step 7 reads the
#   raw AO2Ds instead of the consumer output, so it runs even in post-process-only
#   mode; it is skipped (not failed) when the AO2Ds/ folder is absent or empty.
#
# Usage:
#   ./run_all_wagons.sh [OPTIONS] [REGISTRY] [CONSUMER_CONFIGS_DIR]
#
# Options:
#   -h, --help                 Show this help message.
#   -p, --post-process-only    Skip Step 1 (consumer) and run only the ROOT
#                              macros (Steps 2, 3, 4, 5) on existing output.
#   -r, --hy-results           Post-process the trains whose consumers already ran on
#                              Hyperloop (ConsumerResultsHY/): Steps 2 to 6 on the
#                              ConsumerResults files found in each wagon, whatever is in
#                              CONSUMER_CONFIGS_DIR. Implies -p and -f, and the default
#                              registry becomes ConsumerResultsHY/consumer_registry.conf.
#   -s, --skip-sig-extract     Skip Step 3 (signal extraction) during execution.
#   -f, --skip-forensics       Skip Step 7 (AO2D bit forensics). Useful when the
#                              AO2Ds have already been checked or deleted.
#   -j, --slots N              Run N jobs at once (default: NUM_SLOTS below).
#   -frac, --fraction F        Process only the fraction F of each wagon's AO2D
#                              files (the first ones, in index order). Default 1.0.
#   -d, --debug                Build every macro for debugging (-O0 -g, assert() and
#                              std container bounds checks on) and run Step 6 under
#                              gdb. On a crash, the full backtrace with every local
#                              variable goes to its log. gdb turns address-space
#                              randomisation off, so a layout-dependent crash
#                              reproduces as it does under setarch -R.
#       --cleanup              Remove the compiled macro executables and exit.
#                              They are no longer deleted automatically: g++ always
#                              rebuilds from source on every run, so a stale binary
#                              can never be picked up, and keeping them costs a few
#                              tens of MB.
#       --compile              Compile the macro executables and exit, without running
#                              anything. Combine with --debug for the debug build.
#
# Concurrency:
#   Every (wagon, config) pair is one job in a single queue, ordered wagon by wagon
#   and, within a wagon, variation by variation, with the three species of each
#   variation side by side, so that every species yields results early. NUM_SLOTS
#   slots, each bound to one NUMA node, take the next job as soon as they free up and
#   run Steps 1-5 on it, so they move on to the next wagon while the current one is
#   still finishing. Steps 6 and 7 run in the main shell (the coordinator), once per
#   wagon: Step 7 straight away, as it only reads the AO2Ds, and Step 6 once every
#   config of that wagon has been through Steps 1-5. If a reference of its summary (MC,
#   pp or OO) is another wagon of the same run, Step 6 waits for that wagon as well: put
#   the reference wagons first in the registry, and it waits less.
#
# Logs:
#   Everything printed here also goes to a coordinator log named after the start
#   time of the run, in COORD_LOG_DIR; logBashCoordinator_latest.log there always
#   points at the newest one.
#
# Arguments:
#   REGISTRY (optional):
#     Path to a train_registry.conf file.
#     Defaults to:
#       ${FRAMEWORK_DIR}/train_registry.conf
#
#   CONSUMER_CONFIGS_DIR (optional):
#     Directory containing dpl-config-DerivedConsumer-*.json files.
#     Defaults to:
#       /home/users/cicerodm/RingPol/consumer_configs
#
# Examples:
#   ./run_all_wagons.sh
#   ./run_all_wagons.sh /path/to/my_registry.conf
#   ./run_all_wagons.sh /path/to/my_registry.conf /path/to/my_configs
#
###############################################################################

# ==============================================================================
# CONFIGURATION
# ==============================================================================

# Root of the PhD_codes git repository. All macro paths are derived from here.
# (RINGPOL_REPO_DIR and RINGPOL_SETTINGS, at the end of this section, are for closure/run_closure.sh, which runs two
# versions of this script on a sandbox. In normal use neither is set.)
REPO_DIR="${RINGPOL_REPO_DIR:-/home/users/cicerodm/PhD_codes}"

# The only machine that runs this script ("hostname -s"). The others only store and download: without this check,
# hadrex2 would start consumers on the wagons it stores.
PROCESSING_HOST="jarvis15"

# Absolute paths to the ROOT macros used in the post-processing steps.
EXTRACT_DELTA_MACRO="${REPO_DIR}/RingPol_RAW_LocalHelpers/extractDeltaErrors.cxx"
SIGNAL_EXTRACT_MACRO="${REPO_DIR}/RingPol_RAW_LocalHelpers/signalExtractionRing.cxx"
CUMUL_DCA_MACRO="${REPO_DIR}/RingPol_RAW_LocalHelpers/makeCumulativeDCAdauProfile.cxx"
AUX_PERCONFIG_MACRO="${REPO_DIR}/RingPol_RAW_LocalHelpers/auxiliaryPerConfigPlots.cxx"
AUXILIARY_PLOTS_MACRO="${REPO_DIR}/RingPol_RAW_LocalHelpers/auxiliarySummaryPlots.cxx"
FORENSICS_MACRO="${REPO_DIR}/RingPol_RAW_LocalHelpers/zvtxBitForensics.cxx"

# Absolute path to the consumer launcher script.
FRAMEWORK_DIR="${REPO_DIR}/RingPol_RAW_LocalHelpers/DerivedDataHY"
CONSUMER_SCRIPT="${FRAMEWORK_DIR}/runDerivedDataConsumer_HY.sh"
DEFAULT_REGISTRY="${FRAMEWORK_DIR}/train_registry.conf"
HY_RESULTS_REGISTRY="${REPO_DIR}/RingPol_RAW_LocalHelpers/ConsumerResultsHY/consumer_registry.conf" # Default with --hy-results
source "${REPO_DIR}/RingPol_RAW_LocalHelpers/common/train_registry.sh" || exit 1
# Directory containing dpl-config-DerivedConsumer-*.json files.
# Can be overridden by passing a path as $2.
DEFAULT_CONFIGS_DIR="/home/users/cicerodm/RingPol/consumer_configs"

# Folder for the coordinator logs, one per run (see COORDINATOR LOG below).
COORD_LOG_DIR="/home/users/cicerodm/RingPol/coordinator_logs" # You can go ahead and edit this. I am making it my default.

# Directory containing the MC reference ConsumerResults files for Auxiliary Plots
# Leave empty ("") if you do not want to overlay MC.
MC_REF_DIR="/home/users/cicerodm/RingPol/LHC25h3c/ITSandTPC_min3ITS/results_consumer"

# Same thing, but for the pp baseline dataset:
# PP_REF_DIR="/home/users/cicerodm/RingPol/LHC23_pass4_Thin_small/ITSandTPC_min3ITS/results_consumer"
# Using the medium-sized dataset:
# PP_REF_DIR="/home/users/cicerodm/RingPol/LHC23_pass4_Thin_medium/ITSandTPC-pp/results_consumer"
# Updating to use pp25 datasets instead (closer reconstruction algorithms to the LHC25ae OO datasets, so R_fake is better):
# PP_REF_DIR="/home/users/cicerodm/RingPol/LHC25_pass1_MinBias/ITSandTPC-pp25/results_consumer"
# Now a larger dataset other than just MinBias, a pp26 dataset with already 3x more statistics (LHC26ac_pass1_Thin_medium)!
# PP_REF_DIR="/home/users/cicerodm/RingPol/LHC26ac_pass1_Thin_medium/ITSandTPC-pp25/results_consumer"
# The full pp26 dataset, about 30x the statistics of the medium one. Its consumers ran on Hyperloop (train 839031, see
# ConsumerResultsHY/), with fewer configurations: no BothHyperons, and mixed events as the only proxy distortion, without
# resampling or analysis-level cuts. The pp curves that need the others are absent from the summary (and listed in its log).
PP_REF_DIR="/home/users/cicerodm/RingPol/LF_LHC26_pass1_LambdaJetPol/results_consumer"

# A part of the PP_REF_DIR data that was analysed first, on its own: did its results survive the full statistics? Wherever
# the pp column of the summary is PP_REF_DIR, its points join those of pp in StatisticsQA/ (inside
# TemplateCorrection/NoSubtraction/), and the summary of the PP_REF_DIR wagon also gets SubsampleComparison/. Leave
# PP_SUBSAMPLE_DIR empty to skip both. The labels are how the plots call the two samples.
PP_SUBSAMPLE_DIR="/home/users/cicerodm/RingPol/LHC26ac_pass1_Thin_medium/ITSandTPC-pp25/results_consumer"
PP_SUBSAMPLE_LABEL="pp 2026 (medium dataset)"
PP_REF_LABEL="pp 2026 (full dataset)"

# And the latest OO dataset. The summary of a pp wagon (SYSTEM column of the registry) takes it as its reference instead of
# PP_REF_DIR: in the plots that set OO against pp, the wagon is then the pp column, and this the OO one.
OO_REF_DIR="/home/users/cicerodm/RingPol/LHC25ae_pass2/ITSandTPC/results_consumer"

# Absolute path to the Toy Model ROOT file for Auxiliary Plots (chose the Toy Model representative whose configurations are 
# closest to what an actual data selection would do in data processing, as an attempt to keep everything consistent)
# Leave empty ("") if you do not want to overlay the Toy Model.
TOY_MODEL_PATH="/home/users/cicerodm/RingPol/HelicityToyModel/9_RealisticAlice/alice_an_std/helicity_alice_an_std.root"

# One-vs-one comparison canvases in auxiliarySummaryPlots (Data vs each single variation, one canvas
# per pair). That block alone is close to half of the whole output, and the overlays plus the pull
# panels already cover the same ground, so it is OFF by default. Set to 1 when a specific pairwise
# comparison is actually needed.
AUX_DO_INDIVIDUAL_COMPARISONS=0
# Testing with other model configurations:
# TOY_MODEL_PATH="/home/users/cicerodm/RingPol/HelicityToyModel/9_RealisticAlice/alice_std/helicity_alice_std.root"

# Signal extraction configs:
# SIGMA is one fixed width from earlier fits, for APPROXIMATE mass windows only: it is not the resolution of any
# particular pT interval of the daughters. It must match the consumer's LambdaMassSigma, the unit its CheapSigExtract
# windows are set in (PeakWindowNSigma, SidebandInnerNSigma, SidebandOuterNSigma); auxiliarySummaryPlots receives it
# (Step 6) only to name those windows in its StreamlinedStory keys.
LAMBDA_MASS=1.1156830
SIGMA=0.0017127606
# SIGEXTRACT_OPTS=(--bkgMethod=window)
# SIGEXTRACT_OPTS=(
#   --bkgMethod=window
#   --signalMassMin=$(bc -l <<< "$LAMBDA_MASS - 1.5*$SIGMA")
#   --signalMassMax=$(bc -l <<< "$LAMBDA_MASS + 1.5*$SIGMA")
#   --leftSidebandMin=$(bc -l <<< "$LAMBDA_MASS - 7*$SIGMA")
#   --leftSidebandMax=$(bc -l <<< "$LAMBDA_MASS - 5.5*$SIGMA")
#   --rightSidebandMin=$(bc -l <<< "$LAMBDA_MASS + 5.5*$SIGMA")
#   --rightSidebandMax=$(bc -l <<< "$LAMBDA_MASS + 7*$SIGMA")
# )
# Wider intervals:
# SIGEXTRACT_OPTS=(
#   --bkgMethod=window
#   --signalMassMin=$(bc -l <<< "$LAMBDA_MASS - 2.0*$SIGMA")
#   --signalMassMax=$(bc -l <<< "$LAMBDA_MASS + 2.0*$SIGMA")
#   --leftSidebandMin=$(bc -l <<< "$LAMBDA_MASS - 7.5*$SIGMA")
#   --leftSidebandMax=$(bc -l <<< "$LAMBDA_MASS - 5.5*$SIGMA")
#   --rightSidebandMin=$(bc -l <<< "$LAMBDA_MASS + 5.5*$SIGMA")
#   --rightSidebandMax=$(bc -l <<< "$LAMBDA_MASS + 7.5*$SIGMA")
# )
# Wider, growing towards the center of the interval -- This SIGMA parameter of mine doesn't really fit the "Gaussian" peak: it seems to small!
# (I fit with a single Gaussian, not a double Gaussian yet)
# --> These control ONLY the signal extraction! They do not control the intervals on the derived data consumer's output!
SIGEXTRACT_OPTS=(
  --bkgMethod=window
  --signalMassMin=$(bc -l <<< "$LAMBDA_MASS - 2.3*$SIGMA")
  --signalMassMax=$(bc -l <<< "$LAMBDA_MASS + 2.3*$SIGMA")
  --leftSidebandMin=$(bc -l <<< "$LAMBDA_MASS - 7.5*$SIGMA")
  --leftSidebandMax=$(bc -l <<< "$LAMBDA_MASS - 5.0*$SIGMA")
  --rightSidebandMin=$(bc -l <<< "$LAMBDA_MASS + 5.0*$SIGMA")
  --rightSidebandMax=$(bc -l <<< "$LAMBDA_MASS + 7.5*$SIGMA")
)

# Set executable paths
EXTRACT_DELTA_EXE="${REPO_DIR}/RingPol_RAW_LocalHelpers/extractDeltaErrors.exe"
SIGNAL_EXTRACT_EXE="${REPO_DIR}/RingPol_RAW_LocalHelpers/signalExtractionRing.exe"
CUMUL_DCA_EXE="${REPO_DIR}/RingPol_RAW_LocalHelpers/makeCumulativeDCAdauProfile.exe"
AUX_PERCONFIG_EXE="${REPO_DIR}/RingPol_RAW_LocalHelpers/auxiliaryPerConfigPlots.exe"
AUXILIARY_PLOTS_EXE="${REPO_DIR}/RingPol_RAW_LocalHelpers/auxiliarySummaryPlots.exe"
FORENSICS_EXE="${REPO_DIR}/RingPol_RAW_LocalHelpers/zvtxBitForensics.exe"

# Parallel workers for Step 7. Only a handful of branches are read per file
# (SetBranchStatus("*", 0)), so the per-file cost is basket decompression rather
# than streaming whole AO2Ds. 24 is about enough for a SATA SSD and leaves ample headroom
# on NVMe; raising it further only helps if the step proves CPU-bound.
FORENSICS_JOBS=24

# Set by Step 7 so the EXIT trap can remove the batch folder after an interrupt.
FORENSICS_TMP_DIR=""

# Concurrent slots for Steps 1-5 (overridable with --slots). Each slot runs one (wagon, config) job at a time,
# its O2 workflow bound to one NUMA node, slots alternating between nodes. A busy slot occupies about THREADS + 1
# cores (THREADS is set in the consumer launcher), so keep the slots of one node within its physical cores; going
# further, check that the busy cores on the [1/7] lines and the per-batch wall times hold up (see the README).
NUM_SLOTS=8

# How often, in seconds, the coordinator checks whether a wagon's jobs are all done. It only delays Step 6.
POLL_INTERVAL=10

# Species tokens, in the order the species of one variation enter the queue (see CONFIG ORDER below). The heaviest
# comes first, BothHyperons carrying about as much statistics as the other two together, so that it starts before
# the two lighter jobs of its variation rather than after them. A config belongs to a species when its suffix is the
# token itself or starts with "<token>_", so new configs are picked up with no edit here. Configs matching no token
# still run, queued last.
SPECIES_ORDER=("BothHyperons" "JustLambda" "JustAntiLambda")
UNCLASSIFIED_TAG="Unclassified"

# Replaces the optimisation flags of the macros when set (closure/run_closure.sh explains why it needs others)
OPTIMIZATION_FLAGS_OVERRIDE=""

# A file that sets some of the variables above to other values, e.g. the reference folders of a sandbox
if [ -n "${RINGPOL_SETTINGS:-}" ]; then
  source "$RINGPOL_SETTINGS" || exit 1
fi

# ==============================================================================
# ARGUMENT PARSING
# ==============================================================================
POST_PROCESS_ONLY=0
HY_RESULTS=0
SKIP_SIG_EXTRACT=0
SKIP_FORENSICS=0
DEBUG_BUILD=0
CLEANUP_ONLY=0
COMPILE_ONLY=0
STAT_FRACTION=1.0

print_help() {
    awk '/^# Usage:/{show=1} show && /^##########/{exit} show' "$0" | sed 's/^# \{0,1\}//'
    exit 0
}

POSITIONAL_ARGS=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        --help|-h)
            print_help
            ;;
        --post-process-only|-p)
            POST_PROCESS_ONLY=1
            shift
            ;;
        --hy-results|-r)
            HY_RESULTS=1
            POST_PROCESS_ONLY=1
            SKIP_FORENSICS=1
            DEFAULT_REGISTRY="$HY_RESULTS_REGISTRY"
            shift
            ;;
        --skip-sig-extract|-s)
            SKIP_SIG_EXTRACT=1
            shift
            ;;
        --skip-forensics|-f)
            SKIP_FORENSICS=1
            shift
            ;;
        --slots|-j)
            NUM_SLOTS="$2"
            shift 2
            ;;
        --debug|-d)
            DEBUG_BUILD=1
            shift
            ;;
        --cleanup)
            CLEANUP_ONLY=1
            shift
            ;;
        --compile)
            COMPILE_ONLY=1
            shift
            ;;
        --fraction|-frac)
            STAT_FRACTION="$2"
            shift 2
            ;;
        -*)
            echo "Unknown option: $1. Use --help for usage." >&2
            exit 1
            ;;
        *)
            POSITIONAL_ARGS+=("$1")
            shift
            ;;
    esac
done

# Use the first argument if provided, otherwise fall back to the legacy default
# (this is meant essentially to be able to choose a .conf file for the locally
#  produced derived data instead of the HY produced datasets)
REGISTRY="${POSITIONAL_ARGS[0]:-$DEFAULT_REGISTRY}"
CONSUMER_CONFIGS_DIR="${POSITIONAL_ARGS[1]:-$DEFAULT_CONFIGS_DIR}"

# ==============================================================================
# SHARED RUN STATE
# ==============================================================================
# Failure and skip logs used to be bash arrays. Slots run as background subshells and
# a subshell cannot write back into its parent's arrays, so both logs now live in
# files that every slot appends to. Each entry is a single short line written with
# ">>", which the kernel appends atomically, so concurrent slots cannot interleave
# halfway through a line.
# Format is unchanged: "WAGON_LABEL | CONFIG_SUFFIX | STAGE".
RUN_TMP_DIR=$(mktemp -d "${TMPDIR:-/tmp}/run_all_wagons.XXXXXX")
FAILURES_FILE="${RUN_TMP_DIR}/failures.txt"
SKIPPED_FILE="${RUN_TMP_DIR}/skipped.txt"
: > "$FAILURES_FILE"
: > "$SKIPPED_FILE"

# Job bookkeeping, in files for the same reason:
#   claims/<J>    : a slot takes job J by creating this directory. mkdir either creates it or fails because it
#                   already exists, atomically, so each job runs exactly once however many slots reach it together.
#   done/<W>/<J>  : job J of wagon W has been through Steps 1-5, successfully or not. The coordinator counts these.
#   stop          : no slot takes another job (Ctrl+C).
CLAIMS_DIR="${RUN_TMP_DIR}/claims"
DONE_DIR="${RUN_TMP_DIR}/done"
STOP_FILE="${RUN_TMP_DIR}/stop"
mkdir -p "$CLAIMS_DIR" "$DONE_DIR"

# Global tracking of PIDs to prevent bare 'wait' deadlocks with background logging like 'tee'
SLOT_PIDS=()
FORENSICS_PIDS=()

record_failure() { echo "$1" >> "$FAILURES_FILE"; }
record_skip()    { echo "$1" >> "$SKIPPED_FILE"; }

# Progress lines, timestamped. Each is one printf of one short line, i.e. a single write, so lines from concurrent
# slots never interleave halfway; %(...)T is the builtin's own clock, so no date process is forked per line.
say() { printf '%(%m-%d %H:%M:%S)T  %s\n' -1 "$*"; }

# ==============================================================================
# SIGNAL HANDLING
# ==============================================================================
# Note on trap interaction with child scripts:
#   Ctrl+C sends SIGINT to the entire foreground process group, so both this
#   script and whichever child (.sh or ROOT macro) is currently running will
#   each receive the signal and fire their own traps independently. There is
#   no need to forward signals manually for the normal interactive use case.
#   Killing this script by PID from another terminal would only hit this
#   process; in that case child traps do not fire automatically.
#
#   The slots see the same Ctrl+C, but it does not end their loop by itself: the consumer launcher catches the signal
#   and exits with 130, and bash only abandons a loop when its child is killed by the signal, not when the child exits
#   on its own. A slot would therefore carry on with its next job, which never saw the signal, while the handler
#   below waits for it. The stop file is what ends the slots' loops: both the handler and each slot's own trap create it.

# Prints one "WAGON | CONFIG | STEP" table.
#   $1        : heading for the third column ("FAILED STEP", "SKIPPED STEP", ...)
#   $2 .. $n  : the entries, each a "WAGON | CONFIG | STEP" string
# Factored out because the identical block was previously duplicated between the interrupt
# handler and the end-of-run summary, and there are now two tables to print in each place.
print_report_table() {
  local STEP_HEADER="$1"
  shift
  printf "  %-45s  %-40s  %-20s\n" "WAGON" "CONFIG" "$STEP_HEADER"
  printf "  %-45s  %-40s  %-20s\n" \
    "---------------------------------------------" \
    "----------------------------------------" \
    "--------------------"
  local ENTRY WAGON_COL CONF_COL STEP_COL
  for ENTRY in "$@"; do
    WAGON_COL=$(echo "$ENTRY" | awk -F'|' '{gsub(/^ +| +$/,"",$1); print $1}')
    CONF_COL=$(  echo "$ENTRY" | awk -F'|' '{gsub(/^ +| +$/,"",$2); print $2}')
    STEP_COL=$(  echo "$ENTRY" | awk -F'|' '{gsub(/^ +| +$/,"",$3); print $3}')
    printf "  %-45s  %-40s  %-20s\n" "$WAGON_COL" "$CONF_COL" "$STEP_COL"
  done
}

handle_interrupt() {
  echo ""
  echo "!!! INTERRUPT DETECTED (Ctrl+C) !!!"
  # From here on no slot takes another job (see the note above)
  touch "$STOP_FILE"
  # Ctrl+C reaches the whole foreground process group, so the slots and their O2
  # workflows are already shutting down. Waiting on them here is what lets FairMQ
  # release its shared-memory segments -- without it, /dev/shm fills up fast.
  echo "    Waiting for the slots and the O2 framework to shut down gracefully..."

  if [ ${#SLOT_PIDS[@]} -gt 0 ]; then
    wait "${SLOT_PIDS[@]}" 2>/dev/null
  fi
  if [ ${#FORENSICS_PIDS[@]} -gt 0 ]; then
    wait "${FORENSICS_PIDS[@]}" 2>/dev/null
  fi

  echo "    Stopping. Partial failure report:"
  echo ""
  mapfile -t FAILURES < "$FAILURES_FILE"
  mapfile -t SKIPPED  < "$SKIPPED_FILE"
  if [ ${#FAILURES[@]} -eq 0 ]; then
    echo "  No failures recorded before interrupt."
  else
    print_report_table "FAILED STEP" "${FAILURES[@]}"
  fi
  if [ ${#SKIPPED[@]} -gt 0 ]; then
    echo ""
    echo "  Skipped before interrupt (nothing to process -- not errors):"
    echo ""
    print_report_table "SKIPPED STEP" "${SKIPPED[@]}"
  fi
  echo "========================================================"
  exit 130
}

cleanup() {
  # The compiled binaries are deliberately NOT removed here. They used to be, which
  # meant three concurrent instances would delete each other's executables mid-run.
  # g++ rebuilds them unconditionally on every invocation, so a stale binary can
  # never be picked up; use --cleanup when you actually want them gone.
  # Step 7's batch folder is temporary by design; remove it even on interrupt.
  if [ -n "$FORENSICS_TMP_DIR" ] && [ -d "$FORENSICS_TMP_DIR" ]; then
    rm -rf "$FORENSICS_TMP_DIR"
  fi
  if [ -n "$RUN_TMP_DIR" ] && [ -d "$RUN_TMP_DIR" ]; then
    rm -rf "$RUN_TMP_DIR"
  fi
}

remove_executables() {
  rm -f "$EXTRACT_DELTA_EXE" "$SIGNAL_EXTRACT_EXE" "$CUMUL_DCA_EXE" "$AUX_PERCONFIG_EXE" "$AUXILIARY_PLOTS_EXE" "$FORENSICS_EXE"
}

# Compiles every macro AoT into a native executable. Stops the script if any compilation fails.
# A function because it runs in two places: before the slots start, and alone under --compile.
compile_macros() {
  echo "Compiling ROOT macros into native executables..."

  COMPILE_WARN_FLAGS="-Wall -Wextra -Wpedantic -Wshadow" # For bug catching (TODO: check some unused variables that were revealed! May be buggy code!)
  # COMPILE_WARN_FLAGS="" # For quick compiling without warnings (do NOT use me without care!)
  if [ $DEBUG_BUILD -eq 1 ]; then
    # No optimisation, so every local survives for gdb; NDEBUG left undefined, so assert() is active;
    # _GLIBCXX_ASSERTIONS bounds-checks std::vector::operator[] and friends
    ROOT_AWARE_FLAGS="-D_GLIBCXX_ASSERTIONS $(root-config --cflags)"
    OPTIMIZATION_FLAGS="-O0 -g -fno-omit-frame-pointer"
  else
    ROOT_AWARE_FLAGS="-DNDEBUG $(root-config --cflags)" # Strips out all assert() checks. ROOT headers respect this flag!
    OPTIMIZATION_FLAGS="-O3 -march=native -fno-math-errno -flto=auto -fno-trapping-math" # Using the fno-math-errno to disable the errno verification of passing negative numbers to sqrts and the such.
                                                                                         # My code should be safe, so this will never be used!
                                                                                         # Also introduced -fno-trapping-math as there is no explicit usage of NaNs
                                                                                         # nor any expected unsafe divisions by zero appearing anywhere in the code!
  fi
  [ -n "$OPTIMIZATION_FLAGS_OVERRIDE" ] && OPTIMIZATION_FLAGS="$OPTIMIZATION_FLAGS_OVERRIDE"
  ROOT_LIBS="$(root-config --glibs)"

  # Compile Step (Stops script if compilation fails)
  echo -n "Compiling $(basename "$EXTRACT_DELTA_MACRO")..."
  g++ $COMPILE_WARN_FLAGS $OPTIMIZATION_FLAGS $ROOT_AWARE_FLAGS -o "$EXTRACT_DELTA_EXE" "$EXTRACT_DELTA_MACRO" $ROOT_LIBS || exit 1
  echo " done!"

  echo -n "Compiling $(basename "$SIGNAL_EXTRACT_MACRO")..."
  g++ $COMPILE_WARN_FLAGS $OPTIMIZATION_FLAGS $ROOT_AWARE_FLAGS -o "$SIGNAL_EXTRACT_EXE" "$SIGNAL_EXTRACT_MACRO" $ROOT_LIBS || exit 1
  echo " done!"

  echo -n "Compiling $(basename "$CUMUL_DCA_MACRO")..."
  g++ $COMPILE_WARN_FLAGS $OPTIMIZATION_FLAGS $ROOT_AWARE_FLAGS -o "$CUMUL_DCA_EXE" "$CUMUL_DCA_MACRO" $ROOT_LIBS || exit 1
  echo " done!"

  echo -n "Compiling $(basename "$AUX_PERCONFIG_MACRO")..."
  g++ $COMPILE_WARN_FLAGS $OPTIMIZATION_FLAGS $ROOT_AWARE_FLAGS -o "$AUX_PERCONFIG_EXE" "$AUX_PERCONFIG_MACRO" $ROOT_LIBS || exit 1
  echo " done!"

  echo -n "Compiling $(basename "$AUXILIARY_PLOTS_MACRO")..."
  g++ $COMPILE_WARN_FLAGS $OPTIMIZATION_FLAGS $ROOT_AWARE_FLAGS -o "$AUXILIARY_PLOTS_EXE" "$AUXILIARY_PLOTS_MACRO" $ROOT_LIBS || exit 1
  echo " done!"

  echo -n "Compiling $(basename "$FORENSICS_MACRO")..."
  g++ $COMPILE_WARN_FLAGS $OPTIMIZATION_FLAGS $ROOT_AWARE_FLAGS -o "$FORENSICS_EXE" "$FORENSICS_MACRO" $ROOT_LIBS || exit 1
  echo " done!"

  echo "Compilation successful!"
  echo ""
}

trap cleanup EXIT
trap handle_interrupt INT TERM

if [ $CLEANUP_ONLY -eq 1 ]; then
  echo "Removing compiled macro executables..."
  remove_executables
  echo "Done."
  exit 0
fi

# Like --cleanup, handled before the coordinator log and the pre-flight checks: building needs neither a registry nor configs
if [ $COMPILE_ONLY -eq 1 ]; then
  compile_macros
  exit 0
fi

if [ "$THIS_HOST" != "$PROCESSING_HOST" ]; then
  echo "Error: this script runs on ${PROCESSING_HOST} (PROCESSING_HOST), and this is ${THIS_HOST}."
  echo "If this is ${PROCESSING_HOST} under another name, set RINGPOL_HOST=${PROCESSING_HOST}."
  exit 1
fi

# ==============================================================================
# COORDINATOR LOG
# ==============================================================================
# One log per run, named after its start time, so a new run never overwrites an older run's log. Set up only now, after
# the argument parsing, so that --help, --cleanup and a mistyped option do not leave a log of their own behind.
mkdir -p "$COORD_LOG_DIR"
COORD_LOG="${COORD_LOG_DIR}/logBashCoordinator_$(date '+%Y-%m-%d_%H-%M-%S').log"
# Relative target: the link keeps working if the folder is moved
ln -sfn "$(basename "$COORD_LOG")" "${COORD_LOG_DIR}/logBashCoordinator_latest.log"
exec > >(tee -i "$COORD_LOG") 2>&1
echo "Timestamp: $(date '+%Y-%m-%d %H:%M:%S')"

# ==============================================================================
# PRE-FLIGHT CHECKS
# ==============================================================================
for REQUIRED in "$REGISTRY" "$CONSUMER_SCRIPT" \
                "$EXTRACT_DELTA_MACRO" "$SIGNAL_EXTRACT_MACRO" "$CUMUL_DCA_MACRO" "$AUX_PERCONFIG_MACRO" "$AUXILIARY_PLOTS_MACRO" "$FORENSICS_MACRO"; do
  if [ ! -f "$REQUIRED" ]; then
    echo "Error: required file not found: ${REQUIRED}"
    exit 1
  fi
done

if [ $HY_RESULTS -eq 0 ] && [ ! -d "$CONSUMER_CONFIGS_DIR" ]; then
  echo "Error: CONSUMER_CONFIGS_DIR not found: ${CONSUMER_CONFIGS_DIR}"
  exit 1
fi

if ! [[ "$NUM_SLOTS" =~ ^[1-9][0-9]*$ ]]; then
  echo "Error: the number of slots must be a positive integer, got: '${NUM_SLOTS}'"
  exit 1
fi

if [ $DEBUG_BUILD -eq 1 ] && ! command -v gdb >/dev/null 2>&1; then
  echo "Error: --debug runs Step 6 under gdb, which was not found in PATH"
  exit 1
fi

# GNU parallel is preferred for Step 7: it runs in the foreground, so Ctrl+C
# propagates to the workers normally.
USE_PARALLEL=0
if command -v parallel >/dev/null 2>&1; then
  USE_PARALLEL=1
fi

# Collect the enabled wagons of the registry, in its order
read_registry "$REGISTRY" || exit 1
WAGON_LABELS=()
WAGON_DIRS=()
WAGON_SYSTEMS=()
for ROW in "${!REG_IDS[@]}"; do
  [ "${REG_ENABLED[$ROW]}" -eq 1 ] || continue
  # AO2Ds stored on another machine have to be staged on this one first, which is not implemented yet
  if [ "${REG_HOSTS[$ROW]}" != "$THIS_HOST" ]; then
    say "[main] ${REG_LABELS[$ROW]} SKIPPED: stored on ${REG_HOSTS[$ROW]}, and there is no staging to ${THIS_HOST} yet"
    record_skip "${REG_LABELS[$ROW]} | ALL_CONFIGS | stored on ${REG_HOSTS[$ROW]}"
    continue
  fi
  WAGON_LABELS+=("${REG_LABELS[$ROW]}")
  WAGON_DIRS+=("${REG_DIRS[$ROW]}")
  WAGON_SYSTEMS+=("${REG_SYSTEMS[$ROW]}")
done

if [ ${#WAGON_DIRS[@]} -eq 0 ]; then
  echo "Error: no enabled wagon stored on ${THIS_HOST} in registry: ${REGISTRY}"
  exit 1
fi

# Collect consumer config files
shopt -s nullglob
CONFIG_FILES=("${CONSUMER_CONFIGS_DIR}"/dpl-config-DerivedConsumer-*.json)
if [ $HY_RESULTS -eq 1 ]; then
  # These consumers ran on Hyperloop, so we have no JSON of theirs: the configs are the ConsumerResults files of the
  # wagons. They are listed as the JSON names they would have, since from here on only the names are used
  CONSUMER_CONFIGS_DIR="none (the ConsumerResults files of each wagon)"
  mapfile -t CONFIG_FILES < <(for WORK_DIR in "${WAGON_DIRS[@]}"; do printf '%s\n' "${WORK_DIR}/results_consumer"/ConsumerResults_*.root; done \
    | sed -nE 's#.*/ConsumerResults_(.*)\.root$#dpl-config-DerivedConsumer-\1.json#p' | sort -u)
fi
shopt -u nullglob

if [ $HY_RESULTS -eq 1 ] && [ ${#CONFIG_FILES[@]} -eq 0 ]; then
  echo "Error: no ConsumerResults_*.root in any enabled wagon. Run ConsumerResultsHY/download_consumer_results.sh first."
  exit 1
fi

if [ ${#CONFIG_FILES[@]} -eq 0 ]; then
  echo "Error: no dpl-config-DerivedConsumer-*.json files found in: ${CONSUMER_CONFIGS_DIR}"
  exit 1
fi

# ==============================================================================
# CONFIG ORDER
# ==============================================================================
# Each config's species and variation, the variation being its suffix without the species token ("" for the bare
# config, "_useRingZ", ...). Every wagon queues its configs variation by variation, and within a variation species by
# species in SPECIES_ORDER, so the three species of one variation sit side by side: the first results of every species
# arrive at about the same time, and comparable with each other. Queueing species by species, heaviest first, would
# trim the idle tail at the very end of the run a little, but every JustLambda result would then wait for all of the
# BothHyperons ones. Variations are taken in the order the sorted glob first meets them; a variation that only some
# species have simply has fewer entries. The unclassified configs come last.
declare -A CONFIG_SPECIES
declare -A CONFIG_VARIATION
VARIATIONS=()
for CONFIG_FILE in "${CONFIG_FILES[@]}"; do
  CFG_BASENAME=$(basename "$CONFIG_FILE" .json)
  CFG_SUFFIX="${CFG_BASENAME#dpl-config-DerivedConsumer-}"
  CONFIG_SPECIES["$CONFIG_FILE"]="$UNCLASSIFIED_TAG"
  CONFIG_VARIATION["$CONFIG_FILE"]=""
  for SPECIES in "${SPECIES_ORDER[@]}"; do
    # Exact token, or token followed by "_": "JustLambda" must not swallow
    # "JustAntiLambda", and it does not, but the anchoring is what guarantees it.
    if [ "$CFG_SUFFIX" = "$SPECIES" ] || [ "${CFG_SUFFIX#"${SPECIES}"_}" != "$CFG_SUFFIX" ]; then
      CONFIG_SPECIES["$CONFIG_FILE"]="$SPECIES"
      CONFIG_VARIATION["$CONFIG_FILE"]="${CFG_SUFFIX#"${SPECIES}"}"
      break
    fi
  done
  # A plain scan rather than an associative "seen" set: the bare variation is the empty string, which bash refuses
  # as an associative array key
  [ "${CONFIG_SPECIES[$CONFIG_FILE]}" = "$UNCLASSIFIED_TAG" ] && continue
  VARIATION_KNOWN=0
  for KNOWN_VARIATION in "${VARIATIONS[@]}"; do
    [ "$KNOWN_VARIATION" = "${CONFIG_VARIATION[$CONFIG_FILE]}" ] && VARIATION_KNOWN=1
  done
  [ $VARIATION_KNOWN -eq 1 ] || VARIATIONS+=("${CONFIG_VARIATION[$CONFIG_FILE]}")
done

ORDERED_CONFIGS=()
for VARIATION in "${VARIATIONS[@]}"; do
  for SPECIES in "${SPECIES_ORDER[@]}"; do
    for CONFIG_FILE in "${CONFIG_FILES[@]}"; do
      [ "${CONFIG_SPECIES[$CONFIG_FILE]}" = "$SPECIES" ] && [ "${CONFIG_VARIATION[$CONFIG_FILE]}" = "$VARIATION" ] \
        && ORDERED_CONFIGS+=("$CONFIG_FILE")
    done
  done
done
for CONFIG_FILE in "${CONFIG_FILES[@]}"; do
  [ "${CONFIG_SPECIES[$CONFIG_FILE]}" = "$UNCLASSIFIED_TAG" ] && ORDERED_CONFIGS+=("$CONFIG_FILE")
done

# Per-species counts, for the banner
SPECIES_REPORT=""
for SPECIES in "${SPECIES_ORDER[@]}" "$UNCLASSIFIED_TAG"; do
  SPECIES_COUNT=0
  for CONFIG_FILE in "${CONFIG_FILES[@]}"; do
    [ "${CONFIG_SPECIES[$CONFIG_FILE]}" = "$SPECIES" ] && SPECIES_COUNT=$((SPECIES_COUNT + 1))
  done
  SPECIES_REPORT+="${SPECIES_REPORT:+, }${SPECIES} ${SPECIES_COUNT}"
done

# NUMA nodes available, in order. Slots are assigned round-robin over them, and a
# slot never straddles two: the whole O2 workflow of a config stays on one socket.
NUMA_NODES=()
for NODE_PATH in /sys/devices/system/node/node[0-9]*; do
  [ -d "$NODE_PATH" ] || continue
  NODE_BASENAME=$(basename "$NODE_PATH")
  NUMA_NODES+=("${NODE_BASENAME#node}")
done

SLOT_NODES=()
SLOT_REPORT=""
for (( SLOT_IDX = 0; SLOT_IDX < NUM_SLOTS; SLOT_IDX++ )); do
  SLOT_NODES+=("")
  if [ ${#NUMA_NODES[@]} -gt 0 ]; then
    SLOT_NODES[SLOT_IDX]="${NUMA_NODES[$(( SLOT_IDX % ${#NUMA_NODES[@]} ))]}"
  fi
  SLOT_REPORT+="${SLOT_REPORT:+, }S$((SLOT_IDX + 1)) $( [ -n "${SLOT_NODES[SLOT_IDX]}" ] && echo "node ${SLOT_NODES[SLOT_IDX]}" || echo "unbound" )"
done

# ==============================================================================
# JOB QUEUE
# ==============================================================================
# One job per (wagon, config): wagon by wagon in registry order, each wagon's configs in ORDERED_CONFIGS order.
# Parallel arrays rather than a file: the slots are subshells and inherit them as they are.
JOB_WAGONS=()
JOB_CONFIGS=()
WAGON_NUM_JOBS=()
WAGON_NOT_PROCESSED=()
for (( WAGON_IDX = 0; WAGON_IDX < ${#WAGON_DIRS[@]}; WAGON_IDX++ )); do
  mkdir -p "${DONE_DIR}/${WAGON_IDX}"

  # ------------------------------------------------------------------
  # Has this wagon been processed at all?
  # ------------------------------------------------------------------
  # Under --post-process-only there is nothing to post-process in a wagon whose consumer workflow has never been run.
  # If we reported that once per config (times five macro steps, plus Step 6) we would get a failure
  # table long enough to hide the genuine failures in it. It is now one "skip" entry for the wagon, recorded by the
  # coordinator when it reaches the wagon.
  # In FULL CHAIN mode this is not checked: Step 1 is what creates those files, so they should be present and whatever
  # propagates further down is truly an error!
  shopt -s nullglob # Convenient command for checking for file existence: "if a glob matches nothing, remove it entirely rather than leaving the pattern literally".
  EXISTING_RESULTS=("${WAGON_DIRS[$WAGON_IDX]}/results_consumer"/ConsumerResults_*.root)
  shopt -u nullglob # Return to usual wildcard resolution behavior

  if [ $POST_PROCESS_ONLY -eq 1 ] && [ ${#EXISTING_RESULTS[@]} -eq 0 ]; then
    WAGON_NOT_PROCESSED+=(1)
    WAGON_NUM_JOBS+=(0)
    continue
  fi
  WAGON_NOT_PROCESSED+=(0)
  NUM_JOBS_BEFORE=${#JOB_CONFIGS[@]}
  for CONFIG_FILE in "${ORDERED_CONFIGS[@]}"; do
    # The Hyperloop wagons need not have the same configs: each one queues its own
    if [ $HY_RESULTS -eq 1 ]; then
      CFG_BASENAME=$(basename "$CONFIG_FILE" .json)
      [ -f "${WAGON_DIRS[$WAGON_IDX]}/results_consumer/ConsumerResults_${CFG_BASENAME#dpl-config-DerivedConsumer-}.root" ] || continue
    fi
    JOB_WAGONS+=("$WAGON_IDX")
    JOB_CONFIGS+=("$CONFIG_FILE")
  done
  WAGON_NUM_JOBS+=($(( ${#JOB_CONFIGS[@]} - NUM_JOBS_BEFORE )))
done

# ==============================================================================
# Compile Analysis Executables AoT
# ==============================================================================
compile_macros

# ==============================================================================
# SUMMARY HEADER
# ==============================================================================
echo "========================================================"
echo "  run_all_wagons.sh"
echo "  Wagons       : ${#WAGON_DIRS[@]} (of ${#REG_IDS[@]} in the registry)"
echo "  Configs      : ${#CONFIG_FILES[@]} per wagon (${SPECIES_REPORT})"
echo "  Jobs         : ${#JOB_CONFIGS[@]} (wagon by wagon, species interleaved)"
echo "  NUMA nodes   : ${NUMA_NODES[*]:-none detected (running unbound)}"
echo "  Slots        : ${NUM_SLOTS} (${SLOT_REPORT})"
echo "  Configs Dir  : ${CONSUMER_CONFIGS_DIR}"
echo "  Toy Model    : ${TOY_MODEL_PATH:-None}"
echo "  Aux 1-vs-1   : $( [ "${AUX_DO_INDIVIDUAL_COMPARISONS}" = "1" ] && echo "ON" || echo "OFF (default)" )"
echo "  Mode         : $( [ $POST_PROCESS_ONLY -eq 1 ] && echo 'POST-PROCESS ONLY' || echo 'FULL CHAIN' )$( [ $HY_RESULTS -eq 1 ] && echo ' [HY RESULTS]' )$( [ $SKIP_SIG_EXTRACT -eq 1 ] && echo ' [SKIP SIG EXTRACT]' )$( [ $SKIP_FORENSICS -eq 1 ] && echo ' [SKIP FORENSICS]' )"
echo "  Fraction     : ${STAT_FRACTION} of each wagon's AO2Ds"
echo "  Build        : $( [ $DEBUG_BUILD -eq 1 ] && echo 'DEBUG (-O0 -g, Step 6 under gdb)' || echo 'optimised' )"
echo "  Forensics    : $( [ $SKIP_FORENSICS -eq 1 ] && echo 'skipped' || echo "${FORENSICS_JOBS} workers$( [ $USE_PARALLEL -eq 1 ] && echo ' (GNU parallel)' || echo ' (bash fallback)' )" )"
echo "  Log          : ${COORD_LOG}"
echo "========================================================"
echo ""

# Failure and skip logs are the files set up in SHARED RUN STATE above, appended to
# through record_failure() and record_skip().
#
# Skip log rationale, unchanged from when both were arrays:
# This is deliberately NOT the failure log: it records steps that had nothing to work on -- e.g.,
# a wagon whose consumer has not been run yet, encountered under --post-process-only.
# Those used to be recorded as failures, which buried the real failures under a
# table of entries that had simply not ran the consumer yet.
## In other words, this is a simple convenience to not clutter my CLI every single time I am
## running on a newly downloaded dataset!!!

# ==============================================================================
# PER-CONFIG WORK (Steps 1-5) AND SLOT DRIVER
# ==============================================================================
# The body below used to be inlined in the wagon loop. It is a function now because
# each slot runs it in a background subshell, all slots concurrently.
#
# Two consequences of running concurrently, both handled here:
#   - Progress is printed as one complete line per step, never with "echo -n" plus a
#     later "-> OK". Partial lines from several slots would interleave into nonsense;
#     a single short line is written atomically.
#   - Failures and skips go through record_failure/record_skip (files), because a
#     subshell cannot append to the parent's arrays.
#
# Arguments: $1 WAGON_LABEL  $2 WORK_DIR  $3 CONFIG_FILE
#            $4 NUMA_NODE (may be empty)  $5 SLOT_TAG  $6 STAT_FRACTION
run_config_steps() {
  local WAGON_LABEL="$1"
  local WORK_DIR="$2"
  local CONFIG_FILE="$3"
  local NUMA_NODE="$4"
  local SLOT_TAG="$5"
  local STAT_FRACTION="$6"

  # Derive the output suffix the consumer will use, e.g. "JustLambda"
  local CONFIG_BASENAME CONS_SUFFIX CONSUMER_RESULT
  CONFIG_BASENAME=$(basename "$CONFIG_FILE" .json)
  CONS_SUFFIX="${CONFIG_BASENAME#dpl-config-DerivedConsumer-}"

  CONSUMER_RESULT="${WORK_DIR}/results_consumer/ConsumerResults_${CONS_SUFFIX}.root"

  # Tag every printed line with the slot and the wagon, since the slots share one terminal and work on different wagons.
  local PREFIX="[${SLOT_TAG}] ${WAGON_LABEL}"

  # Defining folders for each post-processing step:
  local SIGNAL_EXTRACT_DIR="${WORK_DIR}/results_SigExtract"
  local DELTA_ERR_DIR="${WORK_DIR}/results_DeltaErr"
  local CUMUL_DIR="${WORK_DIR}/results_CumulativePlots"
  local AUX_PERCONFIG_DIR="${WORK_DIR}/results_AuxPerConfig"

  # Logging Setup
  # Each step's log lives under its own "results_*/logs/" folder
  # Only the consumer's own wrapper/batch logs (and the wagon-level auxiliarySummaryPlots
  # log, see Step 6 below) remain under results_consumer/logs/.
  local LOG_DIR="${WORK_DIR}/results_consumer/logs"
  local DELTA_LOG_DIR="${DELTA_ERR_DIR}/logs"
  local SIG_LOG_DIR="${SIGNAL_EXTRACT_DIR}/logs"
  local CUMUL_LOG_DIR="${CUMUL_DIR}/logs"
  local AUX_PERCONFIG_LOG_DIR="${AUX_PERCONFIG_DIR}/logs"

  mkdir -p "${LOG_DIR}"
    # Creating smaller log folders to keep everything tidy (it was getting really messy!)
  mkdir -p "${LOG_DIR}/wrappers/"
  mkdir -p "${LOG_DIR}/batches/"
  mkdir -p "${DELTA_LOG_DIR}"
  mkdir -p "${SIG_LOG_DIR}"
  mkdir -p "${CUMUL_LOG_DIR}"
  mkdir -p "${AUX_PERCONFIG_LOG_DIR}"
  local WRAPPER_LOG="${LOG_DIR}/wrappers/wrapper_${CONS_SUFFIX}.log"
  local DELTA_LOG="${DELTA_LOG_DIR}/extractDeltaErr_${CONS_SUFFIX}.log"
  local SIG_LOG="${SIG_LOG_DIR}/sigExtract_${CONS_SUFFIX}.log"
  local CUMUL_LOG="${CUMUL_LOG_DIR}/cumulDCA_${CONS_SUFFIX}.log"
  local AUX_PERCONFIG_LOG="${AUX_PERCONFIG_LOG_DIR}/auxPerConfig_${CONS_SUFFIX}.log"

  # ------------------------------------------------------------------
  # Step 1: consumer
  # ------------------------------------------------------------------
  local CONSUMER_EXIT CONSUMER_STAGE CONSUMER_TIMING CONSUMER_BATCHES BATCHES_MERGED BATCHES_TOTAL
  if [ $POST_PROCESS_ONLY -eq 0 ]; then
    # NUMA binding is the launcher's job now: it has to wrap the O2 command itself so
    # that the reader and all THREADS pipeline devices land on the same socket.
    "$CONSUMER_SCRIPT" "$WORK_DIR" "$CONFIG_FILE" "$NUMA_NODE" "$STAT_FRACTION" > "$WRAPPER_LOG" 2>&1 < /dev/null
    CONSUMER_EXIT=$?

    if [ $CONSUMER_EXIT -ne 0 ] || [ ! -f "$CONSUMER_RESULT" ]; then
      # 130 is the launcher's own exit on Ctrl+C: labelled apart, so the interrupt report does not read as a crash
      CONSUMER_STAGE="consumer"
      [ $CONSUMER_EXIT -eq 130 ] && CONSUMER_STAGE="consumer (interrupted)"
      say "${PREFIX} [1/7] consumer        : ${CONS_SUFFIX}  -> FAILED  (log: ${WRAPPER_LOG})"
      record_failure "${WAGON_LABEL} | ${CONS_SUFFIX} | ${CONSUMER_STAGE}"
      return 0
    fi
    # The launcher's own summary of the run (O2 wall time and busy cores), copied as is
    CONSUMER_TIMING=$(sed -n 's/^  Timing  : //p' "$WRAPPER_LOG" | tail -n 1)
    # A failed batch leaves the launcher's exit code at 0 and its output in place, merged from the other batches, so
    # only its "Batches : merged/total" line tells. A partial result is a failure in the table, but Steps 2-5 still
    # run on it: the files that made it in are fine, and the batch logs say what is missing.
    CONSUMER_BATCHES=$(sed -n 's/^  Batches : //p' "$WRAPPER_LOG" | tail -n 1)
    BATCHES_MERGED="${CONSUMER_BATCHES%%/*}"
    BATCHES_TOTAL="${CONSUMER_BATCHES##*/}"
    if [ -n "$CONSUMER_BATCHES" ] && [ "$BATCHES_MERGED" != "$BATCHES_TOTAL" ]; then
      say "${PREFIX} [1/7] consumer        : ${CONS_SUFFIX}  -> PARTIAL ($(( BATCHES_TOTAL - BATCHES_MERGED ))/${BATCHES_TOTAL} batches failed, log: ${WRAPPER_LOG})${CONSUMER_TIMING:+  (${CONSUMER_TIMING})}"
      record_failure "${WAGON_LABEL} | ${CONS_SUFFIX} | consumer (partial: ${BATCHES_MERGED}/${BATCHES_TOTAL} batches)"
    else
      say "${PREFIX} [1/7] consumer        : ${CONS_SUFFIX}  -> OK${CONSUMER_TIMING:+  (${CONSUMER_TIMING})}"
    fi
  else
    # Post-process only mode: verify file exists beforehand:
      # A config the consumer was never run for is not a failure -- we interpret that as just asking
      # to post-process whatever already exists, and this config simply is not part of it.
      # Recorded as a "skip" so it is still visible at the logs without competing with real failures for our attention.
      # Just a convenience workaround, in other words.
    if [ ! -f "$CONSUMER_RESULT" ]; then
      say "${PREFIX} [1/7] consumer        : ${CONS_SUFFIX} (SKIPPED)  -> SKIPPED (no ConsumerResults file for this config)"
      record_skip "${WAGON_LABEL} | ${CONS_SUFFIX} | missing_consumer_result"
      return 0
    fi
    say "${PREFIX} [1/7] consumer        : ${CONS_SUFFIX} (SKIPPED)  -> OK (Found file)"
  fi

  # ------------------------------------------------------------------
  # Step 2: extractDeltaErrors
  # ------------------------------------------------------------------
  if "$EXTRACT_DELTA_EXE" "${CONSUMER_RESULT}" "${DELTA_ERR_DIR}/" > "$DELTA_LOG" 2>&1 < /dev/null; then
    say "${PREFIX} [2/7] extractDeltaErr : ${CONS_SUFFIX}  -> OK"
  else
    say "${PREFIX} [2/7] extractDeltaErr : ${CONS_SUFFIX}  -> FAILED  (log: ${DELTA_LOG})"
    record_failure "${WAGON_LABEL} | ${CONS_SUFFIX} | extractDeltaErrors"
  fi

  # ------------------------------------------------------------------
  # Step 3: signalExtractionRing
  # ------------------------------------------------------------------
  if [ $SKIP_SIG_EXTRACT -eq 0 ]; then
    if "$SIGNAL_EXTRACT_EXE" "${CONSUMER_RESULT}" "${SIGNAL_EXTRACT_DIR}/" "${SIGEXTRACT_OPTS[@]}" > "$SIG_LOG" 2>&1 < /dev/null; then
      say "${PREFIX} [3/7] sigExtract      : ${CONS_SUFFIX}  -> OK"
    else
      say "${PREFIX} [3/7] sigExtract      : ${CONS_SUFFIX}  -> FAILED  (log: ${SIG_LOG})"
      record_failure "${WAGON_LABEL} | ${CONS_SUFFIX} | signalExtractionRing"
    fi
  else
    say "${PREFIX} [3/7] sigExtract      : ${CONS_SUFFIX} (SKIPPED)"
  fi

  # ------------------------------------------------------------------
  # Step 4: makeCumulativeDCAdauProfile
  # ------------------------------------------------------------------
  if "$CUMUL_DCA_EXE" "${CONSUMER_RESULT}" "${CUMUL_DIR}/" > "$CUMUL_LOG" 2>&1 < /dev/null; then
    say "${PREFIX} [4/7] cumulDCA        : ${CONS_SUFFIX}  -> OK"
  else
    say "${PREFIX} [4/7] cumulDCA        : ${CONS_SUFFIX}  -> FAILED  (log: ${CUMUL_LOG})"
    record_failure "${WAGON_LABEL} | ${CONS_SUFFIX} | makeCumulDCA"
  fi

  # ------------------------------------------------------------------
  # Step 5: auxiliaryPerConfigPlots
  # ------------------------------------------------------------------
  if "$AUX_PERCONFIG_EXE" "${CONSUMER_RESULT}" "${AUX_PERCONFIG_DIR}/" > "$AUX_PERCONFIG_LOG" 2>&1 < /dev/null; then
    say "${PREFIX} [5/7] auxPerConfig    : ${CONS_SUFFIX}  -> OK"
  else
    say "${PREFIX} [5/7] auxPerConfig    : ${CONS_SUFFIX}  -> FAILED  (log: ${AUX_PERCONFIG_LOG})"
    record_failure "${WAGON_LABEL} | ${CONS_SUFFIX} | auxPerConfigPlots"
  fi
}

# Runs one slot: takes jobs from the queue, in queue order, until none is left or the stop file appears.
# Arguments: $1 SLOT_TAG  $2 NUMA_NODE (may be empty)
#
# Every slot walks the same job list and takes the first job nobody holds yet. Carrying on from where it stopped,
# rather than from the top, skips nothing: claims are never released, so every job behind the slot is already taken.
#
# The job list is an array inherited from the main shell rather than streamed into a
# "while read ... done < list" loop, and every child below is given its own stdin. Both are deliberate:
# O2/DPL reads stdin for its control interface, and a child inherits whatever the enclosing loop is reading from. A
# streaming loop therefore has its own input file eaten by the first consumer it launches -- "read" then hits EOF
# and the slot exits after a single job, having silently skipped the rest. The </dev/null on each exe closes the
# same hole for every other child, and stops concurrent slots from fighting over the terminal.
run_slot() {
  local SLOT_TAG="$1" NUMA_NODE="$2"
  # This subshell gets the Ctrl+C as well, and bash runs this trap as soon as the step it is waiting on has exited,
  # i.e. before the next claim below. It does not depend on the coordinator's handler, which may be held up by a
  # foreground step of its own.
  trap 'touch "$STOP_FILE"' INT TERM
  local JOB_IDX WAGON_IDX NUM_RAN=0
  for (( JOB_IDX = 0; JOB_IDX < ${#JOB_CONFIGS[@]}; JOB_IDX++ )); do
    [ -e "$STOP_FILE" ] && break
    mkdir "${CLAIMS_DIR}/${JOB_IDX}" 2>/dev/null || continue
    WAGON_IDX="${JOB_WAGONS[$JOB_IDX]}"
    run_config_steps "${WAGON_LABELS[$WAGON_IDX]}" "${WAGON_DIRS[$WAGON_IDX]}" \
                     "${JOB_CONFIGS[$JOB_IDX]}" "$NUMA_NODE" "$SLOT_TAG" "$STAT_FRACTION"
    touch "${DONE_DIR}/${WAGON_IDX}/${JOB_IDX}"
    NUM_RAN=$((NUM_RAN + 1))
  done
  # The counts of all slots add up to the Jobs line of the banner. A shortfall without an interrupt means jobs were
  # skipped, not that they succeeded quickly.
  say "[${SLOT_TAG}] slot $( [ -e "$STOP_FILE" ] && echo stopped || echo finished ) (${NUM_RAN} jobs)."
}

# ==============================================================================
# MAIN: SLOTS AND COORDINATOR
# ==============================================================================
for (( SLOT_IDX = 0; SLOT_IDX < NUM_SLOTS; SLOT_IDX++ )); do
  run_slot "S$((SLOT_IDX + 1))" "${SLOT_NODES[SLOT_IDX]}" &
  SLOT_PIDS+=($!)
done

# Waits until every job of wagon $1 has been through Steps 1-5. Returns 1 if some never will.
# Every job reports in once through Step 5, successful or not. Liveness is checked BEFORE counting: a slot that
# exits right after the check has already left its reports, so the count below sees them. If no slot is alive and
# reports are still missing, a slot was killed from outside before reporting: waiting longer would hang forever.
wait_for_jobs() {
  local PID ANY_SLOT_ALIVE DONE_MARKERS
  while true; do
    ANY_SLOT_ALIVE=0
    for PID in "${SLOT_PIDS[@]}"; do
      kill -0 "$PID" 2>/dev/null && ANY_SLOT_ALIVE=1
    done
    shopt -s nullglob
    DONE_MARKERS=("${DONE_DIR}/$1"/*)
    shopt -u nullglob
    NUM_REPORTED=${#DONE_MARKERS[@]} # Global, for the message of a failure
    [ "$NUM_REPORTED" -ge "${WAGON_NUM_JOBS[$1]}" ] && return 0
    [ $ANY_SLOT_ALIVE -eq 0 ] && return 1
    sleep "$POLL_INTERVAL"
  done
}

# The coordinator walks the wagons in queue order. Step 7 needs nothing from Steps 1-5, so it runs as soon as the
# coordinator reaches a wagon; Step 6 aggregates across every config of the wagon, so it waits for the last of them.
# Meanwhile the slots carry on with the next wagons' jobs, which is what keeps them busy.
for (( WAGON_IDX = 0; WAGON_IDX < ${#WAGON_DIRS[@]}; WAGON_IDX++ )); do

  WAGON_LABEL="${WAGON_LABELS[$WAGON_IDX]}"
  WORK_DIR="${WAGON_DIRS[$WAGON_IDX]}"
  PREFIX="[main] ${WAGON_LABEL}"
  mkdir -p "${WORK_DIR}/results_consumer/logs"

  if [ "${WAGON_NOT_PROCESSED[$WAGON_IDX]}" -eq 1 ]; then
    say "${PREFIX} [1-6/7] SKIPPED: no ConsumerResults_*.root found (wagon not processed yet)"
    record_skip "${WAGON_LABEL} | ALL_CONFIGS | not processed yet"
  fi

  # ------------------------------------------------------------------
  # Step 7: zvtxBitForensics (AO2D bit-level and integrity QA)
  # ------------------------------------------------------------------
  # Runs once per wagon on the raw AO2Ds, independently of the consumer output.
  # Files are distributed round-robin across NBATCHES manifests, processed by
  # FORENSICS_JOBS concurrent workers, each writing its own partial .root; hadd
  # merges them and a --finalize pass turns the additive numerator/denominator
  # counters into ratio histograms. Ratios cannot be produced before the merge
  # because hadd can only sum.
  FORENSICS_DIR="${WORK_DIR}/AO2Ds"
  FORENSICS_OUT="${WORK_DIR}/results_consumer/zvtxBitForensics.root"
  FORENSICS_LOG="${WORK_DIR}/results_consumer/logs/zvtxBitForensics.log"
  FORENSICS_LOG_DIR="${WORK_DIR}/results_consumer/logs/forensics_logs"

  if [ $SKIP_FORENSICS -eq 1 ]; then
    say "${PREFIX} [7/7] zvtxBitForensics       : SKIPPED (--skip-forensics)"
  else
    shopt -s nullglob
    AOD_FILES=("${FORENSICS_DIR}"/AO2D_*.root)
    shopt -u nullglob

    # EDGE CASE 1: 0 Files
    if [ ${#AOD_FILES[@]} -eq 0 ]; then
      say "${PREFIX} [7/7] zvtxBitForensics       : SKIPPED (no AO2Ds in ${FORENSICS_DIR})"
    else
      mkdir -p "$FORENSICS_LOG_DIR"
      # More batches than workers: parallel then has something to schedule,
      # which gives load balancing. Capped so the number
      # of partial .root files stays modest for hadd.
      NBATCHES=$(( FORENSICS_JOBS * 4 ))

      # EDGE CASE 2: Fewer files than max batches (e.g., 1 file -> 1 batch)
      if [ ${#AOD_FILES[@]} -lt $NBATCHES ]; then
        NBATCHES=${#AOD_FILES[@]}
      fi

      say "${PREFIX} [7/7] zvtxBitForensics       : running (${#AOD_FILES[@]} AO2Ds in ${NBATCHES} batches)"

      FORENSICS_TMP_DIR="${WORK_DIR}/results_consumer/.forensics_batches_$$"
      mkdir -p "$FORENSICS_TMP_DIR"

      # The batch count varies between runs, so logs from a previous, larger run
      # would otherwise linger here and be misread as belonging to this one.
      rm -f "${FORENSICS_LOG_DIR}"/batch_*.log

      IDX=0
      for AOD_FILE in "${AOD_FILES[@]}"; do
        echo "$AOD_FILE" >> "${FORENSICS_TMP_DIR}/batch_$((IDX % NBATCHES)).txt"
        IDX=$((IDX + 1))
      done

      : > "$FORENSICS_LOG"
      FORENSICS_EXIT=0

      if [ $USE_PARALLEL -eq 1 ]; then
        # parallel runs in the foreground, so Ctrl+C reaches it and its children
        # through the normal foreground process group. Worker stdout goes to
        # per-batch logs. No --eta: its live progress line would be torn up by the
        # slots' lines on the shared terminal, and flood the coordinator log.
        #
        # The command string is single-quoted and expanded by a FRESH shell, so
        # every variable it names must be exported -- an unexported one silently
        # becomes the empty string.
        #
        # {/.} is the manifest basename without extension (batch_0.txt -> batch_0),
        # keeping manifest, partial .root and log names in agreement. {#} would not:
        # it is the 1-based job sequence number, so batch_0.txt would produce
        # batch_1.log.
        export FORENSICS_EXE FORENSICS_TMP_DIR FORENSICS_LOG_DIR
        parallel --will-cite -j "$FORENSICS_JOBS" \
          '"$FORENSICS_EXE" {} "$FORENSICS_TMP_DIR/zvtxForensics_{/.}.root" > "$FORENSICS_LOG_DIR/{/.}.log" 2>&1' \
          ::: "${FORENSICS_TMP_DIR}"/batch_*.txt < /dev/null
        # Captured immediately: parallel exits with the number of failed jobs.
        PARALLEL_EXIT=$?
        [ $PARALLEL_EXIT -eq 0 ] || FORENSICS_EXIT=1
      else
        # Fallback: the PIDs are recorded so that the interrupt handler can wait for them.
        #
        # The tag comes from the manifest name, not a counter: the glob expands
        # lexically (batch_0, batch_1, batch_10, batch_2, ...), so a counter would
        # pair each log with the wrong manifest.
        FORENSICS_PIDS=()
        for BATCH_MANIFEST in "${FORENSICS_TMP_DIR}"/batch_*.txt; do
          BATCH_TAG=$(basename "$BATCH_MANIFEST" .txt)
          "$FORENSICS_EXE" "$BATCH_MANIFEST" "${FORENSICS_TMP_DIR}/zvtxForensics_${BATCH_TAG}.root" \
            > "${FORENSICS_LOG_DIR}/${BATCH_TAG}.log" 2>&1 < /dev/null &
          FORENSICS_PIDS+=($!)

          # Throttle to FORENSICS_JOBS concurrent workers, counted over this step's own PIDs: "jobs -r" would also
          # count the slots, which are background jobs of this same shell. bash reaps a finished worker on its own,
          # after which kill -0 fails for it.
          while true; do
            NUM_RUNNING=0
            for PID in "${FORENSICS_PIDS[@]}"; do
              kill -0 "$PID" 2>/dev/null && NUM_RUNNING=$((NUM_RUNNING + 1))
            done
            [ $NUM_RUNNING -lt $FORENSICS_JOBS ] && break
            sleep 0.2
          done
        done
        for PID in "${FORENSICS_PIDS[@]}"; do
          wait "$PID" || FORENSICS_EXIT=1
        done
        FORENSICS_PIDS=()
      fi

      # Merge, then finalize. Both must succeed for the step to count as OK.
      if [ $FORENSICS_EXIT -eq 0 ]; then
        shopt -s nullglob
        BATCH_ROOTS=("${FORENSICS_TMP_DIR}"/zvtxForensics_batch_*.root)
        shopt -u nullglob

        if [ ${#BATCH_ROOTS[@]} -eq 0 ]; then
          FORENSICS_EXIT=1
        # EDGE CASE 3: Exactly 1 output file. Skip hadd and just move it.
        elif [ ${#BATCH_ROOTS[@]} -eq 1 ]; then
          mv "${BATCH_ROOTS[0]}" "$FORENSICS_OUT" || FORENSICS_EXIT=1
        else
          hadd -f "$FORENSICS_OUT" "${BATCH_ROOTS[@]}" >> "$FORENSICS_LOG" 2>&1 < /dev/null || FORENSICS_EXIT=1
        fi
      fi

      if [ $FORENSICS_EXIT -eq 0 ]; then
        "$FORENSICS_EXE" --finalize "$FORENSICS_OUT" >> "$FORENSICS_LOG" 2>&1 < /dev/null || FORENSICS_EXIT=1
      fi

      rm -rf "$FORENSICS_TMP_DIR"
      FORENSICS_TMP_DIR=""

      if [ $FORENSICS_EXIT -ne 0 ]; then
        say "${PREFIX} [7/7] zvtxBitForensics       : -> FAILED  (log: ${FORENSICS_LOG})"
        record_failure "${WAGON_LABEL} | ALL_CONFIGS | zvtxBitForensics"
      else
        say "${PREFIX} [7/7] zvtxBitForensics       : -> OK"
      fi
    fi
  fi

  # ------------------------------------------------------------------
  # Wait for this wagon's Steps 1-5
  # ------------------------------------------------------------------
  WAGON_COMPLETE=1
  wait_for_jobs "$WAGON_IDX" || WAGON_COMPLETE=0

  # ------------------------------------------------------------------
  # Step 6: auxiliarySummaryPlots (Cross-configuration aggregation)
  # ------------------------------------------------------------------
  # We run this ONCE per wagon, passing the wagon's base working dir

  # The pp column is PP_REF_DIR in every wagon but the other pp ones, which fill it themselves. Only PP_REF_DIR has a subsample
  REFERENCE_DIRS=("$MC_REF_DIR")
  SUBSAMPLE_ARGS=()
  [ "${WAGON_SYSTEMS[$WAGON_IDX]}" = "pp" ] && REFERENCE_DIRS+=("$OO_REF_DIR") || REFERENCE_DIRS+=("$PP_REF_DIR")
  if [ "${WAGON_SYSTEMS[$WAGON_IDX]}" != "pp" ] || [ "${WORK_DIR}/results_consumer" = "$PP_REF_DIR" ]; then
    REFERENCE_DIRS+=("$PP_SUBSAMPLE_DIR")
    SUBSAMPLE_ARGS=("${PP_SUBSAMPLE_DIR}" "${PP_SUBSAMPLE_LABEL}" "${PP_REF_LABEL}")
  fi

  AUX_LOG="${WORK_DIR}/results_consumer/logs/auxSummaryPlots.log" # Saves a single log, to the root of the logs folder, because there will be only one single log for a given wagon

  # Re-globbed rather than reusing the queue-time check: in FULL CHAIN mode Step 1 is what creates
  # these files, so the earlier check was taken before they existed.
  shopt -s nullglob
  SUMMARY_INPUTS=("${WORK_DIR}/results_consumer"/ConsumerResults_*.root)
  shopt -u nullglob

  # A reference can be a wagon of this same run, whose files are still being replaced: the summary would then read old and
  # new ones together, or even one that is half written (Step 3's). So it waits for that wagon's jobs too
  LOST_REFERENCE=""
  for REFERENCE_DIR in "${REFERENCE_DIRS[@]}"; do
    [ -n "$REFERENCE_DIR" ] && [ $WAGON_COMPLETE -eq 1 ] && [ ${#SUMMARY_INPUTS[@]} -gt 0 ] || continue # No summary, no need to wait
    for REFERENCE_IDX in "${!WAGON_DIRS[@]}"; do
      [ "$REFERENCE_IDX" -ne "$WAGON_IDX" ] && [ "${WAGON_DIRS[$REFERENCE_IDX]}/results_consumer" = "${REFERENCE_DIR%/}" ] || continue
      shopt -s nullglob
      DONE_MARKERS=("${DONE_DIR}/${REFERENCE_IDX}"/*)
      shopt -u nullglob
      [ ${#DONE_MARKERS[@]} -lt "${WAGON_NUM_JOBS[$REFERENCE_IDX]}" ] \
        && say "${PREFIX} [6/7] auxiliarySummaryPlots  : waiting for its reference ${WAGON_LABELS[$REFERENCE_IDX]} (${#DONE_MARKERS[@]} of ${WAGON_NUM_JOBS[$REFERENCE_IDX]} jobs done)"
      wait_for_jobs "$REFERENCE_IDX" || LOST_REFERENCE="${WAGON_LABELS[$REFERENCE_IDX]}"
    done
  done

  if [ $WAGON_COMPLETE -eq 0 ]; then
    # Not run on a partial set: it would mix this run's files with whatever older ones are still on disk
    say "${PREFIX} [6/7] auxiliarySummaryPlots  : -> FAILED (only ${NUM_REPORTED} of ${WAGON_NUM_JOBS[$WAGON_IDX]} jobs reported in: a slot was killed)"
    record_failure "${WAGON_LABEL} | ALL_CONFIGS | lost jobs (slot killed)"
  elif [ ${#SUMMARY_INPUTS[@]} -eq 0 ]; then
    # Nothing to aggregate across. Not a failure: there is simply no input.
    say "${PREFIX} [6/7] auxiliarySummaryPlots  : -> SKIPPED (no ConsumerResults files to aggregate)"
    record_skip "${WAGON_LABEL} | ALL_CONFIGS | auxiliarySummaryPlots"
  elif [ -n "$LOST_REFERENCE" ]; then
    say "${PREFIX} [6/7] auxiliarySummaryPlots  : -> FAILED (a slot was killed, and its reference ${LOST_REFERENCE} lost jobs)"
    record_failure "${WAGON_LABEL} | ALL_CONFIGS | reference lost jobs (slot killed)"
  else
    say "${PREFIX} [6/7] auxiliarySummaryPlots  : running (all ${WAGON_NUM_JOBS[$WAGON_IDX]} jobs through Steps 1-5)"
    # Forwarding the consumer results directory, the MC and pp references, the Toy Model path, the one-vs-one switch,
    # sigExtractDir (spelled out only because SIGMA comes after it: it is the macro's own default,
    # <workDir>/results_SigExtract) and SIGMA, which names the consumer's mass windows in the summary's keys. Then the
    # wagon's system and the OO reference: the macro uses the pp reference or the OO one, depending on the system.
    AUX_ARGS=("${WORK_DIR}/results_consumer" "${MC_REF_DIR}" "${PP_REF_DIR}" "${TOY_MODEL_PATH}" "${AUX_DO_INDIVIDUAL_COMPARISONS}"
              "${WORK_DIR}/results_SigExtract" "${SIGMA}" "${WAGON_SYSTEMS[$WAGON_IDX]}" "${OO_REF_DIR}" "${SUBSAMPLE_ARGS[@]}")
    if [ $DEBUG_BUILD -eq 1 ]; then
      ## Earlier debug tests - Trying to catch a problem with RelabelRingDirectory()//TCollection::GarbageCollect//TList::Clear//TPad::Close (the destructor caller):
      # MALLOC_PERTURB_=204 "$AUXILIARY_PLOTS_EXE" "${WORK_DIR}/results_consumer" "${MC_REF_DIR}" "${PP_REF_DIR}" "${TOY_MODEL_PATH}" "${AUX_DO_INDIVIDUAL_COMPARISONS}" > "$AUX_LOG" 2>&1 < /dev/null
      ## This second test actually reveals the bug consistently -- It deactivates ASLR for this particular command (memory address randomization)
      # setarch $(uname -m) -R "$AUXILIARY_PLOTS_EXE" "${WORK_DIR}/results_consumer" "${MC_REF_DIR}" "${PP_REF_DIR}" "${TOY_MODEL_PATH}" "${AUX_DO_INDIVIDUAL_COMPARISONS}" > "$AUX_LOG" 2>&1 < /dev/null

      # gdb stops at the signal before ROOT's own handler runs, and "bt full" prints every frame with its locals.
      # gdb's own exit status says nothing about the program's: after a clean exit "bt full" finds no stack and
      # fails, so the batch returns 1 either way. The outcome is read from gdb's report in the log instead, and
      # anything but a clean exit (a crash, a nonzero exit code) counts as a failure.
      gdb -q -batch -ex "set pagination off" -ex "run" -ex "bt full" \
        --args "$AUXILIARY_PLOTS_EXE" "${AUX_ARGS[@]}" > "$AUX_LOG" 2>&1 < /dev/null
      AUX_EXIT=1
      grep -qE '^\[Inferior [0-9]+ \(process [0-9]+\) exited normally\]$' "$AUX_LOG" && AUX_EXIT=0
    else
      "$AUXILIARY_PLOTS_EXE" "${AUX_ARGS[@]}" > "$AUX_LOG" 2>&1 < /dev/null
      AUX_EXIT=$?
    fi

    if [ $AUX_EXIT -ne 0 ]; then
      say "${PREFIX} [6/7] auxiliarySummaryPlots  : -> FAILED  (log: ${AUX_LOG})"
      record_failure "${WAGON_LABEL} | ALL_CONFIGS | auxiliarySummaryPlots"
    else
      say "${PREFIX} [6/7] auxiliarySummaryPlots  : -> OK"
    fi
  fi

done  # wagons

# Every wagon's jobs have reported in, so the slots have run out of work and are only printing their last line
wait "${SLOT_PIDS[@]}"

# ==============================================================================
# FAILURE SUMMARY TABLE
# ==============================================================================
echo ""
echo "========================================================"
printf "  Total wall time: %dh%02dm (since the start of this run, compilation included)\n" $((SECONDS / 3600)) $((SECONDS % 3600 / 60))
mapfile -t FAILURES < "$FAILURES_FILE"
mapfile -t SKIPPED  < "$SKIPPED_FILE"
if [ ${#FAILURES[@]} -eq 0 ]; then
  echo "  All steps completed successfully."
else
  echo "  FAILURES (${#FAILURES[@]} total)"
  echo ""
  print_report_table "FAILED STEP" "${FAILURES[@]}"
  echo "  (Each step's log lives under its own results_*/logs/ folder inside the wagon"
  echo "   directory -- e.g. results_DeltaErr/logs/, results_SigExtract/logs/, etc. -- except"
  echo "   the consumer and auxiliarySummaryPlots logs, which stay under results_consumer/logs/)"
fi

# Printed separately and only when non-empty, so it never competes with the failure table above.
# Everything here ran to completion or had nothing to run on: none of it should need investigating.
if [ ${#SKIPPED[@]} -gt 0 ]; then
  echo "--------------------------------------------------------"
  echo "  SKIPPED (${#SKIPPED[@]} total) -- simply nothing to process, not an error per-se."
  echo ""
  print_report_table "SKIPPED STEP" "${SKIPPED[@]}"
  echo "  (Typically a wagon whose consumer has not been run yet, seen under"
  echo "   --post-process-only. Run without -p, or set ENABLED to false in the registry.)"
fi
echo "========================================================"
