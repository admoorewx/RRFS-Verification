# Pairing and errors stage (Phase 3)

This stage pairs every observed RAOB (QC'd or not; the flags are carried, D-007) with every RRFS profile valid at
its **nominal time**: all GRIB leads × 5 points (c00, c10, c01, c11, interp) and all BUFKIT leads (nearest native
column). Obs and model profiles go onto the same vertical grids, the stage computes model − obs errors, and it
derives MetPy sounding parameters for every profile. Decisions are D-400 to D-415 in `logbook/DECISION_LOG.md`.

Derived parameters can come from MetPy, SHARPlib or both (`config.yaml` `derived_engines.use`, D-018; SHARPlib
is NOAA/SPC's `nwsspc.sharp.calc`, `pip install sharplib`). The first engine fills the plain columns of
`derived.parquet`; with both, every parameter also gets `metpy_<p>`, `sharplib_<p>` and `d_<engine>_<p>`. Adding an
engine later does not re-pair: dates whose pairs are current are revisited only to compute the new engine (~20 s a
date).

Python: `~/miniconda3/envs/rrfs_verif/bin/python`. Run from the project root. Settings are in the `pairs:` block of
`config/config.yaml` (plus `vertical:` and `errors:`); model phases come from the model profile.

## Run / update

```bash
PY=~/miniconda3/envs/rrfs_verif/bin/python
$PY scripts/pair/build_pairs.py              # incremental: only new or changed soundings / model files
$PY scripts/pair/sanity.py                   # sign check, distributions, outliers, spot plots -> outputs/pair/
```
The whole pipeline (obs → bufkit → grib → pair) runs with `bash scripts/run_pipeline.sh` (see its header).

How "only new data" works:
1. **obs cache**: one npz per obs `(month, station)` part (`cache/obs/`). It is rebuilt only when that part's
   size or mtime, or the pairing config, changes. Derived parameters are reused per sounding (content hash).
2. **date units**: one unit per valid date that has RAOBs. Its fingerprint (`_state/<date>.json`) hashes the
   gridded obs content, the QC flags, the size and mtime of every GRIB profile/surface file valid that day and of
   every BUFKIT cycle file that can reach it, the station maps, the config and `CODE_VERSION`. Only changed dates
   are redone. Inside a redone date, derived parameters are reused for every model profile whose gridded content
   is unchanged (`cache/derived/<date>.parquet`), so a new GRIB lead costs only the new profiles.
3. **consolidate**: rebuilds the small global tables every run (seconds). Regimes depend on station-relative PW
   percentiles, which change as data accumulate.

Options: `--workers N`, `--dates 2026-08-13,2026-08-14`, `--force` (ignore fingerprints; derived caches are still
reused), `--limit N`, `--dry-run`, `--no-consolidate`, `--obs-dir`, `--out-dir` (for tests).
Bump `CODE_VERSION` in build_pairs.py (or `DERIVED_VERSION` in derived.py) after changing the computation.

Cost: derived parameters take about 0.07 s per profile (MetPy). A full date (about 190 RAOBs × 56 profiles) takes
about 12 CPU-min. The first full run of the whole period takes a few hours with 4 workers; later runs take minutes.

## Outputs (`data/processed/pairs/`)

| path | content |
|---|---|
| `errors_agl/valid_date=YYYY-MM-DD/part-0.parquet` | long errors on the 0–16 km AGL grid (100 m). `level` = m AGL. Since D-022 there are no model values below the lowest native model level, so level 0 (screen level) has no rows |
| `errors_plev/valid_date=YYYY-MM-DD/part-0.parquet` | long errors on the 24 standard pressure levels. `level` = hPa |
| `derived.parquet` | one row per profile: RAOB rows (`source='raob'`) and model rows with the parameters, plus `d_<param>` = model − obs, `regime` and the obs QC flags |
| `regimes.parquet` | regime of each observed sounding plus its ingredients (D-411); `obs_psfc_suspect` (D-414) |
| `pairs_index.parquet` | one row per model profile paired: lat/lon/elevation, `dz_elev_m`, point distance, BUFKIT map quality, convective flags and their inputs, valid-level counts, `dpsfc_obs_minus_model_hpa`, QC flags, `regime`; screen level (D-022): `sfc_model_{p,t,td,w,u,v}` (model psfc, 2 m T/Td/w, 10 m u/v) and `sfc_obs_*` (RAOB surface row), `z_bot_model_m` (lowest native thermo level AGL) |
| `pair_counts.csv`, `pair_counts_by_hour_class.csv` | counts by source × point × lead (all, and qc_pass), and by hour class |
| `cache/`, `_state/` | caches and fingerprints (safe to delete; a full rebuild follows) |

Error columns: `wmo, icao, nominal_time, init_time, lead_h, source, point, is_nearest, estimate_type, level,
variable, model, obs, error, qc_pass, qc_data_ok, qc_env_ok, model_conv, phase, dz_elev_m, map_quality,
hour_class` (+ `valid_date` from the partition).
- `variable`: `temp_c, dwpt_c, mixr_gkg, u_ms, v_ms, wspd_ms, wdir_deg` (+ `hght_m` on pressure levels).
- `error` = **model − obs** (sign checked by sanity.py). `wdir_deg` is a circular difference in (−180, 180], set
  only where the obs speed is ≥ `errors.wind_dir_min_speed_kt` (5 kt).
- `source`: `grib`, `bufkit`, `bufkit_tm` (BUFKIT blended in time to the balloon's time at each level,
  D-405; a sensitivity test, not a separate model). Dates paired before D-016 hold the legacy IDs `grib3km`,
  `bufkit_aws`, `bufkit_aws_tm`; map them with `scripts.common.model.canon_source` when reading.
- `point` / `estimate_type`:
  - `c00..c11`, `interp` and BUFKIT `nearest` are `model`.
  - `best4` is `oracle`: per level, the corner with the smallest |error|. **This is an optimistic oracle that uses the
    observation; it is not a forecast.**
  - `spread4` is `spread`: the `error` column holds the 4-corner range (max − min, circular for direction) and
    `model` is NaN. **Exclude `estimate_type != 'model'` when computing biases.**
- Only rows with a finite error are stored (D-407): no rows below the model surface, above the obs top, in obs
  gaps, or for wind direction in light winds.
- `lead_h == 0` is an analysis-fit check, not forecast skill (D-008).
- Join regimes: `errors.merge(pd.read_parquet('.../regimes.parquet')[['wmo','nominal_time','regime']])`.

Reading example:
```python
import pyarrow.dataset as ds
d = ds.dataset("data/processed/pairs/errors_agl", partitioning="hive")
t = d.to_table(filter=(ds.field("lead_h") == 12) & (ds.field("variable") == "temp_c")
               & (ds.field("estimate_type") == "model") & ds.field("qc_pass")).to_pandas()
```

## Method summary
- **AGL grid**: every profile is relative to its own surface (obs: launch surface; model: its own terrain).
  T, Td, mixing ratio and u/v are interpolated linearly in height; p is interpolated in ln p.
  - No extrapolation: model levels below the surface and obs levels above the top are NaN.
  - Obs gaps wider than 500 m (thermodynamics) or 1000 m (wind) are not bridged. For coarse soundings
    (`low_res`: mandatory/significant levels only) the limit is 1500 m for both, as in the obs QC (D-512).
  - Terrain mismatch is kept as `dz_elev_m` = model terrain − RAOB launch elevation (D-401).
- **Surface level (D-402, D-022)**: for the derived parameters, GRIB and BUFKIT profiles get the 2 m T/q (Td from
  q, Bolton) at z = 2 m and the 10 m wind at z = 10 m prepended, and AGL level 0 is the screen level (for the obs, the
  surface row). The **error tables** do not use it: model T/Td/w are NaN below the lowest native thermo level and
  u/v below the lowest native wind level (BUFKIT ≈ 13 m; GRIB the lowest above-ground isobaric level), on the AGL grid
  and on pressure levels. The screen-level pair goes to `pairs_index` (`sfc_*`) for the separate surface analysis.
- **Pressure levels**: interpolated linearly in ln p. GRIB values are taken exactly from its isobaric levels,
  with below-ground levels removed. BUFKIT is interpolated from its native levels plus the surface.
- **Moisture**: obs mixing ratio comes from Td and p (Bolton), model mixing ratio from q; this is consistent with
  D-207 and D-302.
- **Derived (D-408/409)**: MetPy 1.7 on the common grid.
  - SB/ML(100 hPa)/MU(300 hPa) CAPE and CIN; SB LCL. The MU parcel is searched from 100 m AGL (model: from
    max(100 m, lowest native level)) to 300 hPa above the surface (D-022). SB CAPE/CIN are still computed but are no
    longer verified.
  - Engine versions are tracked per date (`_state/*.json` `engine_tags`): a change in derived.py or
    derived_sharplib.py recomputes only the derived parameters, not the pairs.
  - Lapse rates 0–3 km and 700–500 hPa; PW from the surface to 300 hPa.
  - Shear 0–1/0–6 km; Bunkers right-mover; SRH 0–1/0–3 km.
  - Lowest freezing level; surface-based inversion strength; 0–1 km mean wind.
- **Convective flags (D-410)**:
  - GRIB: `model_conv` = halo `refc_max_20km` ≥ 35 dBZ or `prate_max_10km` ≥ 5 mm/h, plus 10/20 km variants and
    the point REFC.
  - BUFKIT: 1 h precip ≥ 5 mm or column min ω ≤ −10 Pa/s. RRFS `c01m` is always 0 (no convective scheme).

## Files
- `build_pairs.py`: driver (obs cache, date units, consolidation, regimes).
- `derived.py`: MetPy parameters.
- `sanity.py`: checks and plots.
- `../common/vertical.py`: no-extrapolation and gap-limited interpolation.
- `../common/thermo.py`: Bolton moisture, wind and circular helpers.
