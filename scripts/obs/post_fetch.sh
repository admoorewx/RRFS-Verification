#!/usr/bin/env bash
# Wait for any running fetch_uwyo.py to exit, then parse -> QC -> counts. Log: logs/obs_post_fetch.log
cd "$(dirname "$0")/../.." || exit 1
PY=~/miniconda3/envs/rrfs_verif/bin/python
while pgrep -f "^[^ ]*python[0-9.]* [^ ]*scripts/obs/fetch_uwyo.py" > /dev/null; do sleep 300; done
{
  echo "=== post-fetch processing started $(date -u)"
  tail -2 logs/fetch_uwyo.log
  $PY scripts/obs/parse_uwyo.py --procs 4 | tail -3 &&
  $PY scripts/obs/qc.py --procs 4 | tail -20 &&
  $PY scripts/obs/counts.py | head -4
  echo "=== finished $(date -u)"
} >> logs/obs_post_fetch.log 2>&1
