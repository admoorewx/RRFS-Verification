# Analysis and report stage (Phase 4)

This stage turns the pairing output (`data/processed/pairs/`) into every statistic, table, figure and the report
draft, with one command. Decisions are D-500 to D-599 in `logbook/DECISION_LOG.md`.

```bash
PY=~/miniconda3/envs/rrfs_verif/bin/python
$PY scripts/analysis/run_analysis.py            # everything; report labelled PRELIMINARY
$PY scripts/analysis/run_analysis.py --final    # once all downloads and pairs are complete
bash scripts/run_pipeline.sh                    # whole pipeline; analysis is the last stage (--skip-analysis, --final)
```
Useful options: `--workers N` (parallel valid dates in the reduce step; each needs about 1–1.5 GB RAM, and the
machine has 7.7 GB), `--skip-reduce` (reuse the sums and only redo statistics, figures and report),
`--from-step fig_maps` (restart at a step), and the directory overrides `--pairs-dir --out-dir --work-dir
--report-dir --obs-dir` (used for tests against scratch data).

Run time: the reduce step reads each valid date once (≈ 15–40 s per date on this machine), so the full
period takes roughly 1 h. The statistics and figures take about 10 more minutes. Every run redoes the full pass.
No state needs to be kept, and adding data or changing a threshold is just a re-run.

## Steps

| step | script | output |
|---|---|---|
| 1 | `reduce_pairs.py` | `data/processed/analysis/`: dense sums `tot_*.npy`, Wilcoxon histograms `hist_*.npy`, per-day sums `daily/`, per-sounding layer table `layers/`, `spread.npy`, `bestrank.npy`, `reduce_meta.json` |
| 2 | `summarize.py` | `stats_{base,strata,conv5,pairdiff,bkgrib}.parquet`, `layer_stats.parquet`, `station_layer_stats.parquet`; CSV: `tables/layer_stats.csv`, `station_layer_stats.csv`, `breakpoint_tests.csv` |
| 3 | `tables_counts.py` | `tables/obs_counts_*.csv`, `obs_qc_flags.csv`, `obs_drift.csv`, `pair_counts_by_lead_source.csv`, `regime_counts.csv`, inventory copies |
| 4 | `fig_profiles.py` | `figures/profiles/` (bias / MAE / RMSE / n by lead; overview; f000 analysis fit), `figures/strata/`, `figures/lead_dependence_*.png` |
| 5 | `fig_maps.py` | `figures/maps/map_bias_<source>-<point>_<var>.png` (layers × leads 12/24/48/72), `map_stations_sample_size.png` |
| 5b | `fig_maps_derived.py` | `figures/maps/map_derived_<group>_<source>-<point>_<subset>.png` (CAPE, CIN, shear/SRH, lapse rates/PW/LCL/freezing level × leads 12/24/48/72; one colour scale per parameter; CAPE and CIN also for convective environments, RAOB or forecast MUCAPE ≥ 500; D-017), `tables/station_derived_stats.csv` |
| 5c | `fig_launch_hour.py` | `figures/hour/hour_<bias\|mae>_<all\|augoct>_grib-interp.png` (00Z vs 12Z vs 18Z by lead, layer and variable; Aug–Oct = when 18Z was routine, D-010), `tables/launch_hour_stats.csv`, `launch_hour_timing_check.csv` (BUFKIT nearest vs time-matched, 0.1–1 km; D-019) |
| 5d | `fig_surface.py` | Screen-level verification, separate from the soundings (D-022): `figures/surface/surface_bias_vs_lead.png`, `surface_by_hour.png`, `surface_vs_aloft_<grib\|bufkit>.png` (screen level vs 100–1000 m on the same soundings), `surface_map_<source>-<point>.png`; `tables/surface_stats.csv`, `surface_vs_aloft.csv`, `surface_station_stats.csv`. Truth = RAOB surface ob |
| 6 | `fig_five.py` | `figures/five/` (MAE by point, paired nearest-vs-X differences by convective flag, spread vs error, best corner, BUFKIT vs GRIB); `tables/five_*.csv`, `bufkit_vs_grib_summary.csv` |
| 7 | `fig_derived.py` | `figures/derived/` (Laflin-style scatter, bias vs lead), `tables/derived_stats.csv` |
| 7b | `fig_engines.py` | MetPy vs SHARPlib (D-018): `figures/derived/engine_scatter.png`, `engine_blandaltman.png`, `engine_bias_<all\|conv>.png`; `tables/engine_comparison.csv`, `engine_bias.csv`. Skipped unless pairing ran with `derived_engines.use: both` |
| 8 | `fig_regime_bins.py` | `figures/regime/regime_<analysis>_<source>-<point>.png` (bias binned on the observed and on the forecast value of surface T, 0.1-1 km w, 5-10 km wind, MLCAPE, 0.1-2 km mean RH; D-015, D-024), `tables/regime_bin_stats.csv`, `work/regime_soundings.parquet` |
| 8b | `fig_worst_soundings.py` | `figures/worst/<var>/rankNN_<ICAO>_<time>.png` (skew-T, hodograph and error profile with every GRIB lead; D-020), `tables/worst_soundings.csv`, `work/worst_rank.parquet` (re-ranked when the pairs change; `--rerank`, `--top`) |
| 9 | `build_report.py` | `reports/RRFS_verification_report.md`, rendered from `templates/report.md.j2` |

`an_common.py` holds the shared universe (variables, levels, layers, leads), the chart style and the two statistical
engines.

## Statistical method (summary; details in D-500 to D-508)
* **Sign:** model − obs everywhere (D-412).
* **Per-level significance:** two-sided Wilcoxon signed-rank at 95 % (MacDonald & Nowotarski 2023). Errors are
  binned into 81 signed |e| classes at or below instrument resolution, so the test can be accumulated in one
  streaming pass over ~10^9 rows (D-502). The layer, station and derived tables use exact per-sounding values instead.
* **Effective sample size:** day-block bootstrap. Whole valid dates are resampled with replacement (1000
  replicates, one draw shared by all cells), which gives the 95 % CI of the bias, its SE, and n_eff = SD²/SE²
  (D-501). "Significant" in the tables means significant by **both** tests.
* **Default sample:** QC-pass RAOBs (`qc_pass`); strata include QC all / fail. GRIB corners are ranked by distance
  (near1 = nearest). `best4` is an optimistic oracle; `spread4` is the 4-corner range.
* **Strata (one at a time, D-505):** hour class, month, phase and breakpoint segment by **init** time, observed
  regime, QC, model convective flag. No regions (D-005): spatial results are per station (D-503).
* Lead 0 (BUFKIT) appears only as an analysis-fit check (D-008).

## Reading the statistics
```python
import pandas as pd
st = pd.read_parquet("data/processed/analysis/stats_base.parquet")      # one row per source/point/lead/level/var
ls = pd.read_parquet("data/processed/analysis/layer_stats.parquet")     # per-sounding layer means by stratum
st.query("source=='grib' and point=='interp' and lead_h==72 and vtype=='agl' and variable=='dwpt_c'")
```
Columns: `n, bias, mae, rmse, sd, p_wilcoxon, ci_lo, ci_hi, se_boot, n_days, n_eff, sig_wilcoxon, sig_boot`
(+ `sig_both` in the dense families).

## Testing on partial data
While the downloads run, test against a scratch pair set built from a scratch-parsed obs directory (never write to
`data/processed/obs` or `data/processed/pairs` from a test):
```bash
S=/path/to/scratch
$PY scripts/pair/build_pairs.py --obs-dir $S/obs --out-dir $S/pairs --workers 2
$PY scripts/analysis/run_analysis.py --pairs-dir $S/pairs --work-dir $S/work --out-dir $S/out --report-dir $S/rep --obs-dir $S/obs
```
`fig_maps.py --min-n-map 2` shows station colours when the test sample is small. The default of 20 is the documented threshold.
