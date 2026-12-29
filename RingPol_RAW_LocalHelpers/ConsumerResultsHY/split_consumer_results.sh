#!/usr/bin/env bash

###############################################################################
# Script name:
#   split_consumer_results.sh
#
# Purpose:
#   Compiles and runs splitConsumerResults.cxx on a wagon folder, which turns the
#   merged output of a Hyperloop consumer train into the files that the local
#   consumer would have written:
#
#     Input  : <WORK_DIR>/AllSubwagons_merged.root
#     Output : <WORK_DIR>/results_consumer/ConsumerResults_<SPECIES><CONFIG_TAG>.root
#
#   The names come from hy_wagons.conf, next to this script. Called by
#   download_consumer_results.sh. Run it by hand after editing hy_wagons.conf.
#
# Arguments:
#   $1 : WORK_DIR -- absolute path to the wagon folder
#
# Example:
#   ./split_consumer_results.sh /home/users/cicerodm/RingPol/LF_LHC26_pass1_LambdaJetPol
#
# Dependencies:
#   root-config and g++ -- load the O2 environment first.
#
###############################################################################

# Stop on first error
set -e

FRAMEWORK_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SPLIT_MACRO="${FRAMEWORK_DIR}/splitConsumerResults.cxx"
SPLIT_EXE="${FRAMEWORK_DIR}/splitConsumerResults.exe"

WORK_DIR="${1%/}"
if [ -z "$WORK_DIR" ] || [ ! -f "${WORK_DIR}/AllSubwagons_merged.root" ]; then
  echo "Usage: $0 <WORK_DIR>   (with AllSubwagons_merged.root in it, see download_consumer_results.sh)"
  exit 1
fi

mkdir -p "${WORK_DIR}/results_consumer"
trap 'rm -rf "${WORK_DIR}/results_consumer/.split_stage"' EXIT # Left behind only by a failed split

g++ -O2 -Wall -Wextra $(root-config --cflags) -o "$SPLIT_EXE" "$SPLIT_MACRO" $(root-config --glibs)
"$SPLIT_EXE" "${WORK_DIR}/AllSubwagons_merged.root" "${WORK_DIR}/results_consumer" "${FRAMEWORK_DIR}/hy_wagons.conf"
