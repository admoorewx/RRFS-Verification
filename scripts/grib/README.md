# GRIB 4-point + interpolated extraction (Phase 2b)

These scripts stream RRFS 3-km CONUS GRIB2 messages from AWS (`noaa-rrfs-ops-pds`) using HTTP
byte ranges taken from the `.idx` sidecars. For every RAOB site they pull out the 4 grid points
around the site, plus a bilinear "interp" point at the site itself. They also save a 41x41
halo patch (±20 grid points, about ±60 km) for every station. Full GRIB files are never written
to disk: messages are decoded in memory with ecCodes.

Decisions are logged as D-300 to D-310 in `logbook/DECISION_LOG.md`.

## Environment

Use `~/miniconda3/envs/rrfs_verif/bin/python`. It needs eccodes, numpy, pandas, pyarrow,
xarray, netCDF4, pyproj, requests and matplotlib, all listed in `environment.yml`.
Settings are in the `grib:` block of `config/config.yaml` and the `grib:` block of the model profile
(`config/models/<id>.yaml`: archive URL, file-name template, variables, cycles with 3-D output, leads); the
period comes from `period`.

## Steps

```bash
PY=~/miniconda3/envs/rrfs_verif/bin/python
cd /mnt/g/rrfs_verif

# 1. Grid geometry and station lookup. Re-run whenever config/stations.csv changes.
$PY scripts/grib/build_grid_lookup.py
#    -> data/processed/grib/station_gridpoints.csv  (5 rows per station: c00,c10,c01,c11,interp)
#    -> data/processed/grib/grid/{grid_meta.json,terrain.npy,lat.npy,lon.npy,station_sets.json}

# 2. See what is planned or done (no downloads).
$PY scripts/grib/extract_profiles.py --plan

# 3. Backfill. Resumable and idempotent; processes the oldest cycle first.
nohup setsid $PY scripts/grib/extract_profiles.py --run \
    > data/processed/grib/logs/backfill_stdout.log 2>&1 < /dev/null &
#    Options: --limit N, --workers N, --retry-missing (re-check cycles absent on AWS),
#    --force (redo everything). To test one pair: --one 2026120100 12

# 4. Validate one case: full-field decode, UPP DPT, and BUFKIT comparison, plus a plot.
$PY scripts/grib/validate_case.py --icao OUN --init 2026081300 --lead 12
#    -> outputs/grib/validate_OUN_2026081300_f012.{png,csv}
```

### Re-running later (adding new data)
- `period.end: null` means "up to yesterday", so running step 3 again adds every new valid time.
  Pairs already marked `done` in `manifest.csv` are skipped.
- Special valid times: put a CSV at `config/special_valid_times.csv` with a `valid_time` column
  (ISO UTC, e.g. `2026-09-03T18:00Z`), then run step 3 again. Leads over 18 h are planned only
  when the cycle is 00/06/12/18Z.
- New stations: run step 1, then step 3. A finished pair is redone only if the current station
  list contains stations that the pair's station set did not have (see `grid/station_sets.json`).
  Removing stations never causes re-downloads.
- The AWS bucket may be a rolling archive, so older cycles may disappear. Back up
  `data/processed/grib/`.

## Outputs (`data/processed/grib/`)

| path | content |
|---|---|
| `profiles/valid_month=YYYY-MM/prof_<init>_f<lead>.parquet` | one row per station × point × pressure level (37 levels, 1000–100 hPa every 25 hPa). Columns: wmo, icao, init_time, valid_time, lead_h, source='grib3km', point (c00,c10,c01,c11,interp), is_nearest, grid_i, grid_j, model_lat, model_lon, model_elev_m, sfc_pres_hpa, pres_hpa, hght_msl_m, hght_agl_m, temp_c, dwpt_c, spfh_gkg, u_ms, v_ms (earth-relative), below_ground |
| `surface/valid_month=YYYY-MM/sfc_<init>_f<lead>.parquet` | one row per station × point: sfc pressure and height, 2 m T/Td/q, 10 m u/v, REFC, MAXREF(1 km, 1 h max), PRATE (mm/h), APCP(1 h), SB/ML/MU CAPE and CIN, PWAT, HPBL. Also halo stats measured from the station: `{refc,maxref1km,prate,apcp1h}_max_{10,20,30,50}km`, `refc_frac_ge35_{r}km`. The halo stats are repeated on the station's 5 rows |
| `halo/valid_month=YYYY-MM/halo_<init>_f<lead>.nc` | per station: a 41×41 patch centred on the grid point nearest the station. 3D: hght_msl_m, temp_k, spfh_kgkg, u_ms, v_ms (station, pres, y, x). 2D: `sfc_*` for every surface field. Patch lat/lon/distance/terrain are in `grid/halo_latlon.nc` |
| `station_gridpoints.csv` | lookup table: corner indices, lat/lon, terrain, distance to the station, bilinear weight, nearest flag, wind-rotation angle |
| `manifest.csv` | one line per attempt (last line wins): status done/missing/error, bytes, seconds |
| `idx_cache/` | inventories built by scanning headers, for files that have no `.idx` |
| `logs/backfill.log` | progress, throughput and ETA |

Reading example:
```python
import pandas as pd
df = pd.read_parquet("data/processed/grib/profiles", filters=[("icao", "==", "OUN")])
```

## Conventions
- Corner `cXY`: X is the i offset (east along the grid), Y is the j offset (north). `c00` = (floor(i), floor(j)).
  Bilinear weights use the fractional (i, j) from the Lambert-conformal projection, which is built
  from the GRIB section-3 keys.
- interp: winds are rotated to earth-relative at each corner, then interpolated. Moisture: SPFH is
  interpolated and Td is derived afterwards. Surface pressure and terrain are interpolated the same way.
- below_ground is `pres_hpa > sfc_pres_hpa` at the same point. The UPP's extrapolated values are
  kept (rows are not deleted), in line with D-007.
- dwpt_c is derived from SPFH (Bolton 1980), not taken from the UPP DPT field (D-302). 2 m Td is the UPP DPT field.
