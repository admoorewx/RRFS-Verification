#!/usr/bin/env bash
# One-time helper for the initial backfill: wait until the UWyo fetch, its post-processing
# (parse/QC/counts), and both GRIB passes (00/12Z, then 06/18Z specials) have all exited, then run
# pairing and analysis. The result stays labelled PRELIMINARY until the user reviews it.
# Log: logs/final_run.log
cd /mnt/g/rrfs_verif || exit 1
PY=~/miniconda3/envs/rrfs_verif/bin/python
busy() { pgrep -f "^[^ ]*python[0-9.]* [^ ]*scripts/(obs/fetch_uwyo|obs/parse_uwyo|obs/qc|grib/extract_profiles|bufkit/decode_aws).py" >/dev/null || pgrep -f "^bash [^ ]*scripts/(obs/post_fetch|grib/run_after_backfill).sh" >/dev/null; }
while busy; do sleep 600; done
{
  echo "=== final run started $(date -u)"
  $PY scripts/pair/build_pairs.py --workers 2 && $PY scripts/pair/sanity.py
  $PY scripts/analysis/run_analysis.py --workers 1
  echo "=== final run finished $(date -u)"
} >> logs/final_run.log 2>&1
