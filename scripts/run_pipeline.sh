#!/usr/bin/env bash
# Model sounding verification: run every stage in order (obs -> bufkit -> grib -> pair -> analysis).
# Every stage is incremental and idempotent, so this script is the "update everything" command.
#
# Usage:  bash scripts/run_pipeline.sh [options]
#   --model ID           model profile config/models/ID.yaml (default: env VERIF_MODEL, else config.yaml
#                        model_profile). Each model has its own data/output folders; obs are shared.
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

ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
PY=${PY:-$HOME/miniconda3/envs/rrfs_verif/bin/python}
cd "$ROOT"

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
    --model) export VERIF_MODEL="$2"; shift ;;
    -h|--help) sed -n '2,19p' "$0"; exit 0 ;;
    *) echo "unknown option $1"; exit 2 ;;
  esac
  shift
done

# the active model (validates the profile before anything runs)
read -r MODEL_ID BUFKIT_ON < <(cd scripts && $PY -c "from common.config import load_config; c = load_config(); \
print(c['model']['id'], int(bool(c['model'].get('bufkit', {}).get('enabled', False))))")
mkdir -p logs
LOG=logs/pipeline_${MODEL_ID}_$(date -u +%Y%m%dT%H%MZ).log
echo "=== model profile: $MODEL_ID (BUFKIT $([[ $BUFKIT_ON == 1 ]] && echo on || echo off))" | tee -a "$LOG"
[[ $BUFKIT_ON == 1 ]] || SKIP_BUFKIT=1

run() {  # run a step, tee to the pipeline log, stop on failure
  echo "=== $(date -u +%FT%TZ) $*" | tee -a "$LOG"
  "$@" 2>&1 | tee -a "$LOG"
}

if [[ $REFRESH == 1 ]]; then
  run $PY scripts/obs/build_stations.py            # rewrites config/stations.csv in place
  [[ $BUFKIT_ON == 1 ]] && run $PY scripts/bufkit/build_station_map.py   # RAOB -> nearest BUFR point (profile paths.station_map)
  run $PY scripts/grib/build_grid_lookup.py        # RAOB -> 4 grid corners + interp (station_gridpoints.csv)
fi

if [[ $SKIP_OBS == 0 ]]; then
  run $PY scripts/obs/fetch_uwyo.py                # new launches only (UWyo inventory driven)
  run $PY scripts/obs/parse_uwyo.py                # re-parses only changed (month, station) groups
  run $PY scripts/obs/qc.py                        # re-flags changed groups (or all, if config.yaml changed)
  run $PY scripts/obs/counts.py
fi

if [[ $SKIP_BUFKIT == 0 ]]; then
  run $PY scripts/bufkit/archive_aws.py            # new cycles only (profile bufkit.cycle_hours; archives may be a rolling window)
  run $PY scripts/bufkit/decode_aws.py             # decodes new cycles, rebuilds affected valid dates
fi

if [[ $SKIP_GRIB == 0 ]]; then
  run $PY scripts/grib/update_special_times.py   # add new 06/18Z launch times (D-010, D-510)
  run $PY scripts/grib/extract_profiles.py --run   # new (cycle, lead) pairs only; manifest-driven
fi

if [[ $SKIP_PAIR == 0 ]]; then
  run $PY scripts/pair/build_pairs.py "${PAIR_WORKERS[@]}"   # only dates whose inputs changed
  run $PY scripts/pair/sanity.py
fi
if [[ $SKIP_ANALYSIS == 0 ]]; then
  # statistics, figures, tables and the report (profile paths.report_file; scripts/analysis/README.md)
  run $PY scripts/analysis/run_analysis.py "${FINAL[@]}"
fi
echo "=== $(date -u +%FT%TZ) pipeline finished" | tee -a "$LOG"
