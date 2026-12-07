#!/usr/bin/env bash
# One-time helper for the initial backfill: wait until the UWyo fetch, its post-processing
# (parse/QC/counts), and both GRIB passes (00/12Z, then 06/18Z specials) have all exited, then run
# pairing and analysis. The result stays labelled PRELIMINARY until the user reviews it.
# Log: logs/final_run.log
cd /mnt/g/rrfs_verif || exit 1
PY=~/miniconda3/envs/rrfs_verif/bin/python
busy() { pgrep -f "scripts/obs/fetch_uwyo.py|scripts/obs/post_fetch.sh|scripts/grib/extract_profiles.py|scripts/grib/run_after_backfill.sh|scripts/bufkit/decode_aws.py" >/dev/null; }
while busy; do sleep 600; done
{
  echo "=== final run started $(date -u)"
  $PY scripts/pair/build_pairs.py --workers 2 && $PY scripts/pair/sanity.py
  $PY scripts/analysis/run_analysis.py --workers 1
  echo "=== final run finished $(date -u)"
} >> logs/final_run.log 2>&1
