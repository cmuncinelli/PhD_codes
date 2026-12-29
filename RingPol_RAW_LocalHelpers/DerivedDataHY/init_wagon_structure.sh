#!/usr/bin/env bash

###############################################################################
# Script name:
#   init_wagon_structure.sh
#
# Purpose:
#   Reads a registry configuration file and creates the full per-wagon directory
#   structure. Safe to re-run at any time: existing directories and files are 
#   never overwritten or deleted.
#
#   Only the wagons stored on this machine (HOST column) are created. Without
#   train IDs, these are the enabled ones. A disabled wagon is created by naming
#   its train.
#
#   For each of them, the following tree is created:
#
#     <STORAGE_BASE>/<DATASET_NAME>/<WAGON_SHORTNAME>/
#       aod_collections/           <- place MonALISA XML files here manually
#       AO2Ds/                     <- AO2D_*.root files land here
#       results_consumer/          <- output of runDerivedDataConsumer_HY.sh
#       results_consumer/logs/
#       results_consumer/used_configs/
#
# Usage:
#   ./init_wagon_structure.sh [REGISTRY_FILE] [TRAIN_RUN_ID ...]
#
#   REGISTRY_FILE is optional. If omitted, the script uses the
#   'train_registry.conf' located in the same directory as this script.
#
# Examples (Hyperloop workflow):
#   ./init_wagon_structure.sh
#   ./init_wagon_structure.sh 830776
#
# Example (Local offline workflow):
#   ./init_wagon_structure.sh /home/users/cicerodm/RingPol/LHC25ae_pass2_local/local_registry_auto.conf
#
###############################################################################

# Stop execution on first error
set -e

###############################################################################
# Configure paths and read arguments
###############################################################################
# Absolute path to this script's directory (the DerivedDataHY repo folder)
FRAMEWORK_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEFAULT_REGISTRY="${FRAMEWORK_DIR}/train_registry.conf"

# Numbers are train IDs, anything else is the registry
REGISTRY="$DEFAULT_REGISTRY"
TRAIN_RUN_IDS=()
for ARG in "$@"; do
  if [[ "$ARG" =~ ^[0-9]+$ ]]; then TRAIN_RUN_IDS+=("$ARG"); else REGISTRY="$ARG"; fi
done

source "${FRAMEWORK_DIR}/../common/train_registry.sh"
read_registry "$REGISTRY" || exit 1

# Rows to create: the trains given as arguments, or every enabled wagon of this machine
ROWS=()
if [ ${#TRAIN_RUN_IDS[@]} -gt 0 ]; then
  for TRAIN_RUN_ID in "${TRAIN_RUN_IDS[@]}"; do
    find_train "$TRAIN_RUN_ID" || exit 1
    if [ "${REG_HOSTS[$REG_ROW]}" != "$THIS_HOST" ]; then
      echo "Error: train ${TRAIN_RUN_ID} is stored on ${REG_HOSTS[$REG_ROW]}, and this is ${THIS_HOST}."
      exit 1
    fi
    ROWS+=("$REG_ROW")
  done
else
  for ROW in "${!REG_IDS[@]}"; do
    if [ "${REG_ENABLED[$ROW]}" -eq 1 ] && [ "${REG_HOSTS[$ROW]}" = "$THIS_HOST" ]; then ROWS+=("$ROW"); fi
  done
fi

echo "========================================================"
echo "  Initializing Wagon Structures (Consumer)"
echo "  Registry: ${REGISTRY}"
echo "  Machine : ${THIS_HOST} (${#ROWS[@]} wagon(s) to check)"
echo "========================================================"
echo ""

CREATED=0
SKIPPED=0

###############################################################################
# Process each selected row of the registry
###############################################################################
for ROW in "${ROWS[@]}"; do

  TRAIN_RUN_ID="${REG_IDS[$ROW]}"
  DATASET_NAME="${REG_DATASETS[$ROW]}"
  WAGON_SHORTNAME="${REG_WAGONS[$ROW]}"
  WORK_DIR="${REG_DIRS[$ROW]}"

  echo "  Train run ${TRAIN_RUN_ID}  ->  ${WORK_DIR}"

  # Create all required subdirectories (mkdir -p is a no-op if they exist)
  # This guarantees the consumer script will have a place to write its logs
  # and results, regardless of whether the AO2Ds were downloaded or produced locally.
  mkdir -p "${WORK_DIR}/aod_collections"
  mkdir -p "${WORK_DIR}/AO2Ds"
  mkdir -p "${WORK_DIR}/results_consumer/logs"
  mkdir -p "${WORK_DIR}/results_consumer/used_configs"

  # Create a blank alien_paths.txt if it does not yet exist.
  # Paste the comma-separated AliEN directory paths from HY into this
  # file before running download_hyperloop.sh.
  if [ ! -f "${WORK_DIR}/alien_paths.txt" ]; then
    touch "${WORK_DIR}/alien_paths.txt"
  fi

  # Count newly created vs already existing using a sentinel file
  SENTINEL="${WORK_DIR}/.initialized_consumer"
  if [ ! -f "$SENTINEL" ]; then
    # Record the registry details and creation timestamp in the sentinel
    echo "train_run_id=${TRAIN_RUN_ID}" >  "$SENTINEL"
    echo "dataset=${DATASET_NAME}"      >> "$SENTINEL"
    echo "wagon=${WAGON_SHORTNAME}"     >> "$SENTINEL"
    echo "created=$(date -Iseconds)"    >> "$SENTINEL"
    echo "    Created consumer structure."
    (( ++CREATED ))
  else
    echo "    Already initialized -- skipped."
    (( ++SKIPPED ))
  fi

done

echo ""
echo "Done.  Created: ${CREATED}  |  Already existed: ${SKIPPED}"
echo "========================================================"
