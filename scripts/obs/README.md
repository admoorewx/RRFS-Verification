# Observations stage (UWyo RAOBs)

Python: `~/miniconda3/envs/rrfs_verif/bin/python`. Run every command from the project root (`/mnt/g/rrfs_verif`).
All settings live in `config/config.yaml` under `period`, `stations_file` and `obs` (including `obs.fetch` and `obs.qc`).

| Step | Script | Output |
|---|---|---|
| 1. Station list | `scripts/obs/build_stations.py` | `config/stations.csv`, `config/stations.READY`, `data/processed/obs/station_inventory.csv` |
| 2. Download | `scripts/obs/fetch_uwyo.py` | `data/raw/obs/{WMO}/{YYYYmmddHH}.csv`, `data/raw/obs/manifest.csv`, `data/raw/obs/_inventory/`, `logs/fetch_uwyo.log` |
| 3. Parse | `scripts/obs/parse_uwyo.py` | `data/processed/obs/soundings.parquet/` (directory dataset), `soundings_meta.parquet` |
| 4. QC flags | `scripts/obs/qc.py` | adds `qc_*` columns to `soundings_meta.parquet`, writes `qc_summary.csv` |
| 5. Counts | `scripts/obs/counts.py` | `data/processed/obs/counts_*.csv`, `logbook/obs_counts.md`, `outputs/obs/station_counts_map.png` |

## Full run / later update
```bash
PY=~/miniconda3/envs/rrfs_verif/bin/python
$PY scripts/obs/build_stations.py                 # optional: refresh the station list (about 100 requests)
nohup $PY scripts/obs/fetch_uwyo.py > logs/fetch_uwyo.stdout 2>&1 &   # long; see logs/fetch_uwyo.log
$PY scripts/obs/parse_uwyo.py
$PY scripts/obs/qc.py
$PY scripts/obs/counts.py
```
Every step is incremental, so re-running later extends the archive:
- `period.end: null` means "through yesterday". The fetcher re-reads each station's UWyo inventory for the
  current year if the cached copy is older than `obs.fetch.inventory_max_age_h`, then downloads only launches it
  has no CSV for.
- `manifest.csv` is append-only, with the latest row per (wmo, nominal_time) winning. Statuses are `ok`, `empty`
  (UWyo answered without data), `error` (network or 5xx after retries) and `not_in_inventory` (00/12Z slot with
  no launch listed, so not requested). Re-runs retry `error` rows, and `empty` rows checked less than
  `settle_days` after the nominal time. Use `--retry-empty` to force retries.
- The parser re-parses only (month, station) groups with new raw files. Use `--force` to rebuild everything.
- QC reprocesses a group when its level file or config.yaml is newer than the cached QC part, so changing a
  threshold re-flags everything automatically. Use `--force` to rebuild anyway.

Useful fetcher options: `--start/--end` (ISO UTC), `--stations 72357,72249`, `--workers N` (capped at 4), `--dry-run`,
`--refresh-inventory`.

## How non-routine launches are found
UWyo has no request-per-hour discovery API, but the `type=INVENTORY` page
(`/wsgi/sounding?datetime=YYYY-01-01 00:00:00&id=WMO&type=INVENTORY`) lists every archived launch time for a
station and year, including 02, 06, 18 and 21Z specials. One request per station per year replaces brute-forcing
24 hours a day. `/cgi-bin/sounding_json?datetime=...` (the map behind the UWyo page) lists every station with data
at a time. `build_stations.py` uses it to discover sites missing from the seed list (`station_seed.csv`).

## Reading the data
```python
import pandas as pd
meta = pd.read_parquet("data/processed/obs/soundings_meta.parquet")
good = meta[meta.qc_pass]
lv = pd.read_parquet("data/processed/obs/soundings.parquet", filters=[("wmo", "==", "72357")])
```
- `nominal_time` is the UWyo nominal hour (the time to verify against). `launch_time` and `obs_time` are real
  sensor times: the first row is usually 30 to 60 min before the nominal hour.
- `hght_agl_m` is measured from the first data row (the launch surface). `ascent_rate_ms` is a centred
  height difference over ±15 s.
- QC flags: `qc_data_ok` (instrument and data problems), `qc_env_ok` (deep saturation or ascent-rate anomaly,
  which are proxies for convective or precipitation contamination), and `qc_pass` = both. Nothing is deleted
  (D-007). The rationale for each threshold is in logbook D-110 to D-118.

## Notes
- The UWyo server is slow (5 to 30 s per CSV) and returns 503 under load. Throttling is one request start per
  `request_pause_s` across all workers, with exponential backoff on 429 and 5xx.
- `station_seed.csv` is the hand list. `build_stations.py` also keeps every station already in `stations.csv`.

## Background helpers
- `scripts/obs/run_fetch_bg.sh [fetch args]` starts the download detached (nohup/setsid). Progress and ETA are in
  `logs/fetch_uwyo.log`, with a line every 25 requests.
- `scripts/obs/post_fetch.sh` waits until no fetch is running, then runs parse, QC and counts
  (log: `logs/obs_post_fetch.log`). It was started on 2026-12-07 alongside the first full download.
- To stop the download: `pkill -f "python scripts/obs/fetch_uwyo.py"`. Stopping is safe: files are written
  atomically, and a re-run continues where it left off.
