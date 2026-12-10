# BUFKIT stage: RRFS nearest-point model soundings

This stage produces RRFS forecast profiles at the model column the NCEP BUFR sounding post-processor assigns to each RAOB site. It uses the NCEP BUFR station files in the AWS `noaa-rrfs-ops-pds` bucket (`rrfs.YYYYMMDD/HH/rrfs.tHHz.bufrsnd.tar.gz`). The IEM BUFKIT text archive is used only to cross-check the decoder. Decisions D-200 to D-208 are in logbook/DECISION_LOG.md.

Key facts:
- BUFR soundings exist only for the 00/06/12/18Z cycles (84-h runs), starting 2026-08-13 00Z (D-201).
- Each profile is a single native-grid column (no interpolation). Its winds are earth-relative (D-208).
- The BUFR has no heights: heights are computed hypsometrically (D-206), and Td is computed from specific humidity (D-207).

Run everything with the project env: `PY=~/miniconda3/envs/rrfs_verif/bin/python`, from the project root.

## Steps

| # | Command | What it does | Output |
|---|---------|--------------|--------|
| 1 | `$PY scripts/bufkit/build_station_map.py [--cycle 2026120100]` | Streams one tarball and decodes the header of all ~1,874 station files into a catalog. Maps each RAOB in config/stations.csv to its nearest BUFR point, plus up to 2 spares within 30 km. | `data/raw/bufkit/aws/catalog/catalog_CYCLE.csv`, `config/bufkit_station_map.csv` |
| 2 | `$PY scripts/bufkit/archive_aws.py [--workers 4]` | For every 00/06/12/18Z cycle from `period.start` to now−6 h, streams the tarball (never saved) and keeps the wanted members. | `data/raw/bufkit/aws/YYYYMMDDHH/bufrsnd_sel.tar.gz` + `_done.json`; `data/raw/bufkit/aws/manifest.csv` |
| 3 | `$PY scripts/bufkit/decode_aws.py [--workers 6]` | Decodes the primary points of every archived cycle (cached per cycle), then consolidates the results by valid date. | `data/processed/bufkit/cycles/bufkit_aws/*.parquet`; `data/processed/bufkit/{profiles,surface}/valid_date=YYYY-MM-DD/bufkit_aws.parquet`; `data/processed/bufkit/decode_manifest_bufkit_aws.csv` |
| 4 | `$PY scripts/bufkit/validate_iem.py --cycles 2026082000 2026120100 --sids oun klbf mpx kslc` | Compares the AWS decode with IEM `.buf` for the same cycle and station, and plots one example. | `outputs/bufkit/validation_iem_vs_aws.csv`, `outputs/bufkit/example_profile_*.png` |

Wanted ids (the keep set) = the model's station map (RRFS: `config/bufkit_station_map.csv`; primaries + spares) ∪ its extra ids (RRFS: `config/bufkit_extra_ids.csv`). The extra ids are the nearest BUFR points to 60 other active IGRA2 RAOBs in the domain (D-204).

## Re-running later to extend the record

Every step is idempotent:

```bash
$PY scripts/bufkit/archive_aws.py       # fetches only new cycles (and any cycle missing a newly wanted id)
$PY scripts/bufkit/decode_aws.py        # decodes only new/changed cycles; rebuilds only affected valid dates
```

Run these at least monthly. The AWS bucket may keep only a rolling window: it held 118 days on 2026-12-07. A cycle that has dropped off AWS cannot be re-fetched; it could then be rebuilt from IEM, using iem_buf.py as the template.

If `config/stations.csv` changes (for example, the OBS agent's final list), run step 1 again, then steps 2 and 3:
- Step 2 re-fetches the old cycles that lack a new station, provided AWS still has them.
- Step 3 re-decodes every cycle, because the hash of the station map changes.

Use `--force` on step 3 to rebuild everything (~25 min with 6 workers, plus ~7 min of consolidation; peak RAM ~1.8 GB for consolidation and ~0.5 GB per decode worker, so lower `--workers` if RAM is short).

## Output schema

**profiles** (one row per station × init × lead × native level; level 1 = lowest model level, ~12–15 m AGL):
- Identification and time: `wmo, icao, bufr_id, role, init_time, valid_time, lead_h, source='bufkit' (legacy 'bufkit_aws' in cycles decoded before D-016), point='nearest'`.
- Model point: `model_lat, model_lon, model_elev_m`. These are the grid-point coordinates and the model terrain height.
- State: `level, pres_hpa, hght_msl_m, hght_agl_m (above model terrain), temp_c, dwpt_c, u_ms, v_ms (earth-relative)`.
- Moisture, cloud and motion: `spfh_gkg, omega_pas, cwtr_gkg (cloud water), imxr_gkg (ice), cfrl_pct (layer cloud fraction; missing in RRFS), tke_m2s2`.
- Heating: `dtcp_ks, dtgp_ks` (convective / grid-scale latent heating; usually missing in RRFS).

**surface** (one row per station × init × lead):
- Surface state: `psfc_hpa, pmsl_hpa, tskin_c, t2m_c, q2m_gkg, td2m_c, u10_ms, v10_ms, th10_k, q10_gkg`.
- Precipitation, per hour: `tp01_mm, c01m_mm, snfl01_mm`. Accumulated since init: `apcp_mm, acpcp_mm`.
- Column totals: `pw_mm, cwp_kgm2, iwp_kgm2`.
- Convective-contamination indicators: `min_omega_pas` (strongest ascent at p ≥ 200 hPa), `max_cfrl_pct, max_dtcp_ks, max_dtgp_ks`.
- Other: `ustm_ms, vstm_ms, srh_m2s2, cloud_base_hpa, vis_m, wxt_*` (precipitation type), `lcld/mcld/hcld_pct, lhflx_wm2, shflx_wm2, swdn_wm2, lwdn_wm2, lml_hght_agl_m, land_sea`.

Missing values are NaN. Many fields are always missing in RRFS v1 BUFR: PMSL, the cloud fractions, CDBP, HOVI, DTCP/DTGP. Check before you rely on one.

Reading example:

```python
import pandas as pd
df = pd.read_parquet("data/processed/bufkit/profiles", filters=[("wmo", "==", 72357), ("lead_h", "in", [12, 24])])
```

## Files

- `bufr_station.py`: catalog, RAOB→BUFR mapping, keep set.
- `archive_aws.py`: streaming downloader (manifest, resume).
- `decode_aws.py`: BUFR → Parquet, plus consolidation.
- `profiles.py`: shared thermodynamics (hypsometric heights, Td, PW).
- `iem_buf.py`: IEM `.buf` fetch and parse into the same schema (`source='bufkit_iem'`).
- `validate_iem.py`: cross-validation and example plot.
- `../common/ncepbufr_dx.py`: pure-Python NCEP DX-table BUFR decoder (D-202).
