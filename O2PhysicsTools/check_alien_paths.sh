#!/usr/bin/env bash
# Usage: ./check_alien_paths.sh <paths.txt | "path1,path2,...">
# Paths can be comma-separated, one per line, or a mix (same format as alien_paths.txt)
# Example: ./check_alien_paths.sh "/alice/cern.ch/user/a/alihyperloop/jobs/0706/hy_7060571,/alice/cern.ch/user/a/alihyperloop/jobs/0706/hy_7060572,/alice/cern.ch/user/a/alihyperloop/jobs/0706/hy_7060573,/alice/cern.ch/user/a/alihyperloop/jobs/0706/hy_7060574,/alice/cern.ch/user/a/alihyperloop/jobs/0706/hy_7060575,/alice/cern.ch/user/a/alihyperloop/jobs/0706/hy_7060576,/alice/cern.ch/user/a/alihyperloop/jobs/0706/hy_7060577"

if [ -z "$1" ]; then
  echo "Usage: $0 <paths.txt | \"path1,path2,...\">"
  exit 1
fi

if [ -f "$1" ]; then INPUT=$(cat "$1"); else INPUT="$1"; fi

mapfile -t PATHS < <(tr ',' '\n' <<< "$INPUT" | sed 's/^[[:space:]]*//; s/[[:space:]]*$//; s/\/*$//' | grep -v '^$')

echo "=== Raw listing of the first path: ${PATHS[0]}"
alien_ls -l "${PATHS[0]}" < /dev/null
echo ""

FOUND=0
NOT_FOUND=0
TOTAL_BYTES=0

for DIR in "${PATHS[@]}"; do
  # The exit code of alien_ls is not reliable in every O2 environment, so only its output is used
  LISTING=$(alien_ls -l "$DIR" < /dev/null 2>&1)
  SIZE=$(awk '$NF == "AnalysisResults.root" { print $4 }' <<< "$LISTING")

  if [[ "$SIZE" =~ ^[0-9]+$ ]]; then
    (( FOUND += 1, TOTAL_BYTES += SIZE ))
    echo "[OK]   ${DIR}  ($(( SIZE / 1000000 )) MB)"
  else
    (( NOT_FOUND += 1 ))
    echo "[NONE] ${DIR}  no AnalysisResults.root at this level. alien_ls said:"
    sed 's/^/         /' <<< "$LISTING"
  fi
done

echo ""
echo "Paths checked                 : ${#PATHS[@]}"
echo "With AnalysisResults.root     : ${FOUND}"
echo "Without it at this level      : ${NOT_FOUND}"
echo "Total size                    : $(( TOTAL_BYTES / 1000000 )) MB"
