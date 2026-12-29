#!/usr/bin/env bash

###############################################################################
# Script name:
#   train_registry.sh
#
# Purpose:
#   The one place where the train registries are read. Not meant to be run: the
#   other scripts source it. The columns are documented in
#   DerivedDataHY/train_registry.conf.
#
#   A registry row says which machine stores the wagon (HOST). On that machine the
#   wagon folder is <STORAGE_BASE>/<DATASET_NAME>/<WAGON_SHORTNAME>. Any other
#   machine reaches the same folder over NFS, under /<HOST>:
#
#     hadrex2  : /storage/ALICE/LHC26_pass1_Thin/ITSandTPC-pp25
#     jarvis15 : /hadrex2/storage/ALICE/LHC26_pass1_Thin/ITSandTPC-pp25
#
# Functions:
#   read_registry <REGISTRY>                     -> fills the REG_* arrays below
#   find_train <TRAIN_RUN_ID>                    -> sets REG_ROW to the row of that train
#   check_folder_train <SENTINEL> <TRAIN_RUN_ID> -> refuses a folder that holds another train
#
#   They print what is wrong and return 1 on any error.
#
###############################################################################

# Short name of this machine, as written in the HOST column. Set RINGPOL_HOST if "hostname -s" gives another name.
THIS_HOST="${RINGPOL_HOST:-$(hostname -s)}"

# One entry per registry row, in file order
REG_IDS=()      # TRAIN_RUN_ID
REG_DATASETS=() # DATASET_NAME
REG_WAGONS=()   # WAGON_SHORTNAME ("-" when the dataset folder is the wagon folder)
REG_LABELS=()   # "<DATASET_NAME>/<WAGON_SHORTNAME>", for printing
REG_HOSTS=()    # HOST
REG_SYSTEMS=()  # OO, pp or PbPb
REG_ENABLED=()  # 1 or 0
REG_DIRS=()     # Wagon folder, as seen from this machine

read_registry() {
  local REGISTRY="$1"
  local LINE TRAIN_RUN_ID DATASET_NAME WAGON_SHORTNAME STORAGE_BASE HOST SYSTEM ENABLED WORK_DIR
  local LINE_NUMBER=0 ERRORS=0
  local -A FOLDER_OWNER=() # Folder -> enabled train that uses it

  REG_IDS=(); REG_DATASETS=(); REG_WAGONS=(); REG_LABELS=(); REG_HOSTS=(); REG_SYSTEMS=(); REG_ENABLED=(); REG_DIRS=()

  if [ ! -f "$REGISTRY" ]; then
    echo "Error: registry not found: ${REGISTRY}"
    return 1
  fi

  while IFS= read -r LINE || [ -n "$LINE" ]; do
    (( LINE_NUMBER += 1 ))
    [[ "$LINE" =~ ^[[:space:]]*(#|$) ]] && continue # Comments and blank lines

    # The last "_" takes OBSERVATIONS, which is free text: never parsed
    read -r TRAIN_RUN_ID DATASET_NAME WAGON_SHORTNAME STORAGE_BASE HOST SYSTEM ENABLED _ <<< "$LINE"

    # Registries of 4 columns (e.g. the one of run_local_consumers.sh): everything is on this machine, OO, and enabled
    if [ -z "$HOST" ]; then
      HOST="$THIS_HOST"
      SYSTEM="OO"
      ENABLED="true"
    fi

    # A misaligned or mistyped row must not silently become another folder, or a disabled wagon
    if [[ "$STORAGE_BASE" != /* ]] || ! [[ "$SYSTEM" =~ ^(OO|pp|PbPb)$ ]] || ! [[ "$ENABLED" =~ ^(true|false)$ ]]; then
      echo "Error: ${REGISTRY}, line ${LINE_NUMBER}: expected an absolute STORAGE_BASE, SYSTEM = OO, pp or PbPb, and ENABLED = true or false:"
      echo "  ${LINE}"
      ERRORS=1
      continue
    fi

    WORK_DIR="${STORAGE_BASE%/}/${DATASET_NAME}"
    [ "$WAGON_SHORTNAME" != "-" ] && WORK_DIR+="/${WAGON_SHORTNAME}"
    [ "$HOST" != "$THIS_HOST" ] && WORK_DIR="/${HOST}${WORK_DIR}"

    # Two enabled trains in one folder would overwrite each other's results
    if [ "$ENABLED" = "true" ]; then
      if [ -n "${FOLDER_OWNER[$WORK_DIR]}" ]; then
        echo "Error: ${REGISTRY}, line ${LINE_NUMBER}: trains ${FOLDER_OWNER[$WORK_DIR]} and ${TRAIN_RUN_ID} are both enabled, and use the same folder:"
        echo "  ${WORK_DIR}"
        ERRORS=1
        continue
      fi
      FOLDER_OWNER[$WORK_DIR]="$TRAIN_RUN_ID"
    fi

    REG_IDS+=("$TRAIN_RUN_ID")
    REG_DATASETS+=("$DATASET_NAME")
    REG_WAGONS+=("$WAGON_SHORTNAME")
    REG_HOSTS+=("$HOST")
    REG_SYSTEMS+=("$SYSTEM")
    REG_DIRS+=("$WORK_DIR")
    [ "$WAGON_SHORTNAME" != "-" ] && REG_LABELS+=("${DATASET_NAME}/${WAGON_SHORTNAME}") || REG_LABELS+=("$DATASET_NAME")
    [ "$ENABLED" = "true" ] && REG_ENABLED+=(1) || REG_ENABLED+=(0)
  done < "$REGISTRY"

  return $ERRORS
}

# Looks a train up among all rows, enabled or not: whoever names a train wants that train
find_train() {
  local ROW MATCHES=()
  for ROW in "${!REG_IDS[@]}"; do
    [ "${REG_IDS[$ROW]}" = "$1" ] && MATCHES+=("$ROW")
  done
  if [ ${#MATCHES[@]} -ne 1 ]; then
    echo "Error: train run ID '$1' has ${#MATCHES[@]} rows in the registry, expected 1."
    return 1
  fi
  REG_ROW="${MATCHES[0]}"
}

# The init step writes the train of a wagon folder in a sentinel file. A folder reused by a newer train (as 794736 did
# with the folder of 634083) must not receive the files of the old one, nor the other way around.
check_folder_train() {
  local SENTINEL="$1" TRAIN_RUN_ID="$2" OWNER
  OWNER=$(sed -n 's/^train_run_id=//p' "$SENTINEL" 2>/dev/null)
  if [ -n "$OWNER" ] && [ "$OWNER" != "$TRAIN_RUN_ID" ]; then
    echo "Error: this folder was created for train ${OWNER}, not ${TRAIN_RUN_ID}:"
    echo "  $(dirname "$SENTINEL")"
    echo "If it now belongs to ${TRAIN_RUN_ID}, correct train_run_id in ${SENTINEL}"
    return 1
  fi
}
