# Model profiles

Each `<id>.yaml` here describes one forecast model to verify. Everything model-specific lives in the
profile: archive locations, file names, cycle schedule, grid, model versions, report text and data
locations. `config/config.yaml` holds only model-independent settings (study period, obs QC, vertical
grids, pairing and analysis choices) and names the default profile in `model_profile`.

Run the pipeline for another model by setting `VERIF_MODEL`:

```bash
VERIF_MODEL=hrrr bash scripts/run_pipeline.sh
VERIF_MODEL=hrrr ~/miniconda3/envs/rrfs_verif/bin/python scripts/analysis/run_analysis.py
```

Each model writes to its own folders (`data/raw/<id>/`, `data/processed/<id>/`, `outputs/<id>/`,
`reports/<id>_verification_report.md`), so runs never overwrite each other. Observed soundings
(`data/raw/obs`, `data/processed/obs`) are shared by all models. The `rrfs` profile pins the folder layout
it was built with (`paths:` block), so its existing data stays in place.

## Adding a model

1. Copy `rrfs.yaml` to `<id>.yaml`, set `id` (must match the file name), `name` and `long_name`, and
   delete the `paths:` block so the per-model defaults apply.
2. `phases` / `breakpoints_to_test`: the model versions in the study period (by init time). Use a single
   phase if there was no change.
3. `grid`: the output grid. Only Lambert conformal is implemented (`common/model.py:in_domain`,
   `common/rrfs_grid.py`); a different projection needs code there.
4. `grib`: `base_url`, `key_template`, `products` (pressure-level and 2-D file names), `plev_vars`,
   `sfc_fields` (wgrib2 names and levels differ between models: check one file's `.idx`), the `cycles`
   that have 3-D output and their maximum lead, and the verification `leads`.
5. `bufkit`: the BUFR sounding tarball template and cycles, or `enabled: false` if the model has none.
   The decoder expects NCEP BUFR soundings with DX tables (as RRFS, HRRR, NAM and GFS write them);
   check `convective_precip_populated` and the convective-flag thresholds in `config.yaml pairs.conv_flags`.
6. `report`: the background paragraph and the data-table rows for this model.
7. Build the model-specific station files once: `scripts/grib/build_grid_lookup.py` and
   `scripts/bufkit/build_station_map.py`, then run the pipeline.

Check before trusting the results: run `scripts/grib/validate_case.py` and `scripts/bufkit/validate_iem.py`
on a few cases, and read the logbook entries D-2xx/D-3xx for what was verified for RRFS.
