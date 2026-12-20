#!/usr/bin/env bash

set -u

DURATION=120
INTERVAL=5

echo "Starting ${DURATION}s monitoring on jarvis15..."
echo "CPU: o2-analysis-lf-* processes"
echo "Disk: nvme0n1"

# Dynamically track O2 analysis processes.
timeout --signal=INT --kill-after=5s "${DURATION}s" \
    pidstat -u -G 'o2-analysis-lf-' "$INTERVAL" \
    > pidstat_readers.txt 2>&1 &
PIDSTAT_PID=$!

# Monitor only the physical NVMe device.
timeout --signal=INT --kill-after=5s "${DURATION}s" \
    iostat -x nvme0n1 "$INTERVAL" \
    > iostat_nvme.txt 2>&1 &
IOSTAT_PID=$!

wait "$PIDSTAT_PID"
S1=$?

wait "$IOSTAT_PID"
S2=$?

echo
echo "Monitoring finished."
echo "pidstat exit status: $S1"
echo "iostat exit status: $S2"
echo "Output files:"
echo "  pidstat_readers.txt"
echo "  iostat_nvme.txt"

# A previous version that was a little simpler and monitored generic devices in iostat:
# #!/usr/bin/env bash
# 
# set -u
# 
# timeout --signal=INT --kill-after=5s 120s \
#     bash -c 'pidstat -u -p "$(pgrep -d, -f internal-dpl-aod-reader)" 5' \
#     > pidstat_readers.txt 2>&1 &
# PIDSTAT_PID=$!
# 
# timeout --signal=INT --kill-after=5s 120s \
#     iostat -x 5 \
#     > iostat_disk.txt 2>&1 &
# IOSTAT_PID=$!
# 
# wait "$PIDSTAT_PID"; S1=$?
# wait "$IOSTAT_PID"; S2=$?
# 
# echo "pidstat: $S1 | iostat: $S2"
# echo "Monitoring finished."