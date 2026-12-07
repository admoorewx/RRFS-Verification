#!/usr/bin/env bash
# Start the UWyo download detached from the terminal. Log: logs/fetch_uwyo.log
cd "$(dirname "$0")/../.." || exit 1
mkdir -p logs
setsid nohup ~/miniconda3/envs/rrfs_verif/bin/python scripts/obs/fetch_uwyo.py "$@" >> logs/fetch_uwyo.stdout 2>&1 < /dev/null &
echo "started PID $!"
