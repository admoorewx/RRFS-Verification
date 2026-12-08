#!/usr/bin/env bash
# Wait for the running GRIB backfill (00/12Z) to exit, then re-run extraction so that
# config/special_valid_times.csv (06/18Z, decision D-010) is processed. Idempotent.
cd /mnt/g/rrfs_verif
PY=~/miniconda3/envs/rrfs_verif/bin/python
while pgrep -f "^[^ ]*python[0-9.]* [^ ]*scripts/grib/extract_profiles.py --run" >/dev/null; do sleep 120; done
$PY scripts/grib/extract_profiles.py --run --retry-missing >> data/processed/grib/logs/backfill_specials.log 2>&1
