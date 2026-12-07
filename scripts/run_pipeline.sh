#!/usr/bin/env bash
# RRFS sounding verification: run every stage in order (obs -> bufkit -> grib -> pair -> analysis).
# Every stage is incremental and idempotent, so this script is the "update everything" command.
#
# Usage:  bash scripts/run_pipeline.sh [options]
#   --refresh-stations   also rebuild the station list and the per-source station lookups first
#                        (obs build_stations -> bufkit build_station_map -> grib build_grid_lookup)
#   --skip-obs | --skip-bufkit | --skip-grib | --skip-pair | --skip-analysis     skip a stage
#   --final              label the analysis report final (drop PRELIMINARY)
#   --workers N          workers for the pairing stage (default: config pairs.workers)
#
# Do NOT run this while a stage's own long background job is still running (for example the
# initial GRIB backfill or the UWyo fetch): two writers on the same manifest would collide.
# Logs: logs/pipeline_<UTC>.log (plus each stage's own logs).
set -euo pipefail

ROOT=/mnt/g/rrfs_verif
PY=${PY:-$HOME/miniconda3/envs/rrfs_verif/bin/python}
cd "$ROOT"
mkdir -p logs
LOG=logs/pipeline_$(date -u +%Y%m%dT%H%MZ).log

REFRESH=0; SKIP_OBS=0; SKIP_BUFKIT=0; SKIP_GRIB=0; SKIP_PAIR=0; SKIP_ANALYSIS=0; PAIR_WORKERS=(); FINAL=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --refresh-stations) REFRESH=1 ;;
    --skip-obs) SKIP_OBS=1 ;;
    --skip-bufkit) SKIP_BUFKIT=1 ;;
    --skip-grib) SKIP_GRIB=1 ;;
    --skip-pair) SKIP_PAIR=1 ;;
    --skip-analysis) SKIP_ANALYSIS=1 ;;
    --final) FINAL=(--final) ;;
    --workers) PAIR_WORKERS=(--workers "$2"); shift ;;
    -h|--help) sed -n '2,17p' "$0"; exit 0 ;;
    *) echo "unknown option $1"; exit 2 ;;
  esac
  shift
done

run() {  # run a step, tee to the pipeline log, stop on failure
  echo "=== $(date -u +%FT%TZ) $*" | tee -a "$LOG"
  "$@" 2>&1 | tee -a "$LOG"
}

if [[ $REFRESH == 1 ]]; then
  run $PY scripts/obs/build_stations.py            # rewrites config/stations.csv in place
  run $PY scripts/bufkit/build_station_map.py      # RAOB -> nearest BUFR point (config/bufkit_station_map.csv)
  run $PY scripts/grib/build_grid_lookup.py        # RAOB -> 4 grid corners + interp (station_gridpoints.csv)
fi

if [[ $SKIP_OBS == 0 ]]; then
  run $PY scripts/obs/fetch_uwyo.py                # new launches only (UWyo inventory driven)
  run $PY scripts/obs/parse_uwyo.py                # re-parses only changed (month, station) groups
  run $PY scripts/obs/qc.py                        # re-flags changed groups (or all, if config.yaml changed)
  run $PY scripts/obs/counts.py
fi

if [[ $SKIP_BUFKIT == 0 ]]; then
  run $PY scripts/bufkit/archive_aws.py            # new 00/06/12/18Z cycles only (AWS may be a rolling window)
  run $PY scripts/bufkit/decode_aws.py             # decodes new cycles, rebuilds affected valid dates
fi

if [[ $SKIP_GRIB == 0 ]]; then
  run $PY scripts/grib/extract_profiles.py --run   # new (cycle, lead) pairs only; manifest-driven
fi

if [[ $SKIP_PAIR == 0 ]]; then
  run $PY scripts/pair/build_pairs.py "${PAIR_WORKERS[@]}"   # only dates whose inputs changed
  run $PY scripts/pair/sanity.py
fi
if [[ $SKIP_ANALYSIS == 0 ]]; then
  # statistics, figures, tables and reports/RRFS_verification_report.md (scripts/analysis/README.md)
  run $PY scripts/analysis/run_analysis.py "${FINAL[@]}"
fi
echo "=== $(date -u +%FT%TZ) pipeline finished" | tee -a "$LOG"
