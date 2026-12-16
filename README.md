# RRFS-Verification

Sounding-based verification of the operational **Rapid Refresh Forecast System (RRFS)**. The study
compares RRFS forecast profiles of temperature, dewpoint/moisture and wind with observed
radiosondes (RAOBs) across the CONUS, at a range of lead times, to find systematic biases in the
model's forecast environments.

## Motivation

RRFS is NOAA's hourly-updated, 3-km convection-allowing model. It runs out to 84 h at 00/06/12/18Z
and to 18 h at other hours. RRFS has been criticised for over-producing convection: too many
thunderstorms, and storms that are too intense. That does not necessarily mean its forecasts of the
pre-storm *environment* are flawed, and no study has yet looked systematically for biases in those
environmental forecasts. Known biases in earlier guidance helped forecasters interpret it. The NAM's
low-level moist bias is one example. This project aims to give forecasters the same kind of
knowledge about RRFS.

## Goals and deliverables

Quantify RRFS forecast bias (and MAE/RMSE) in:

- temperature, dewpoint and mixing ratio, wind speed, wind direction, and u/v
- height (AGL and pressure levels)
- geographic location: per-station spatial maps rather than subjectively defined regions
- time of day: 00Z, 12Z, 18Z and other launch hours
- time of year: by month (the record is short, see Limitations)
- environmental regime, classified from the observed sounding: preconvective, dry post-frontal,
  stable/inversion, and other
- lead time: 1, 3, 6, 12, 24, 36, 48 and 72 h. 72 h is emphasised as operationally important.
- derived sounding parameters: ML/MU CAPE and CIN, LCL, lapse rates, precipitable water,
  bulk shear, SRH and freezing level
- the screen level (model 2 m T/Td and 10 m wind), verified separately from the soundings against the RAOB
  surface ob, so near-surface model problems and errors aloft can be told apart (D-022)

## Methodology

The approach follows Laflin (2013): forecast soundings are compared directly with observed RAOBs.
It extends that work to the full CONUS, to multiple lead times, and to several estimates of the
model environment at each site.

1. **Analysis period.** The period starts with the earliest RRFS data archived on AWS (August
   2026, the pre-implementation parallel run). It is open-ended, so the analysis can be re-run as
   data accumulate. Each case is tagged by model phase (parallel or production), and candidate
   implementation dates are tested for changes in the bias.
2. **Observations.** High-resolution (1-s) RAOBs from the University of Wyoming archive, for every
   CONUS site inside the RRFS 3-km grid. Every archived launch is used: routine 00/12Z and
   non-routine (e.g. 18Z) launches. The balloon position and ascent rate are retained.
3. **Quality control.** QC is applied as flags, not deletions, so thresholds can be revised and
   the analysis re-run. The flags cover:
   - partial or gappy profiles
   - deep saturation
   - ascent-rate anomalies, which suggest the balloon was in a convective updraft or downdraft
   - superadiabatic layers aloft
   - temperature and dewpoint spikes
   - errant winds
   - surface-data problems
   - duplicates
4. **Model profiles.** Each RAOB gets several model estimates of the environment:
   - **BUFKIT/BUFR point soundings**: native vertical levels, one model column near each site
     (typically 1–5 km away), every hourly forecast output.
   - **3-km GRIB pressure-level profiles** at the **four grid points surrounding the site**, plus a
     **bilinearly interpolated point** at the site itself. The data are pulled from AWS with HTTP
     byte-range requests, so full GRIB files are never stored. A ±60 km patch is also kept around
     each site.

   The working hypothesis is that the nearest grid point is not necessarily the most
   representative, because of convective contamination in the model. Model composite reflectivity
   and precipitation rate near each site provide an objective "model convection nearby" flag.
5. **Pairing and vertical alignment.** Observed and model profiles are interpolated to a common
   0–16 km AGL grid (100 m spacing) and to standard pressure levels, without extrapolation.
   - AGL is measured from each profile's own surface.
   - The model–station terrain difference is recorded.
   - Model 2-m/10-m values form the surface level.
   - Errors are **model − observed**.
   - For wind direction, a circular difference is used, and only where the observed speed is at
     least 5 kt.
   - Analysis-time (0 h) errors are treated only as an analysis-fit check, because RAOBs are
     assimilated.
6. **Statistics.**
   - Bias, MAE and RMSE profiles, with a Wilcoxon signed-rank test at each level (following
     MacDonald and Nowotarski 2023).
   - Confidence intervals from a day-block bootstrap, to account for errors being correlated
     across stations on the same day.
   - Results stratified by lead, launch hour, month, model phase, regime, QC status and the model
     convective flag.
   - "Five estimates" comparison: nearest corner vs other corners vs interpolated point vs a
     best-of-4 oracle, and the spread among the four corners against the error magnitude.
   - Laflin-style forecast-vs-observed comparisons of derived parameters, including the
     preconvective (MLCAPE ≥ 500 J/kg) subset.

## Data sources

| Data | Source |
|---|---|
| Observed soundings (1-s) | University of Wyoming upper-air archive: https://weather.uwyo.edu/upperair/sounding.shtml |
| RRFS operational/parallel output (GRIB2 + BUFR soundings) | NOAA RRFS on AWS: https://registry.opendata.aws/noaa-rrfs-ops/ (bucket `noaa-rrfs-ops-pds`) |
| RRFS experimental/retrospective archive | https://registry.opendata.aws/noaa-rrfs/ (bucket `noaa-rrfs-pds`) |
| RRFS BUFKIT files (cross-validation) | Iowa Environmental Mesonet archive: https://mtarchive.geol.iastate.edu/ (via https://bufkitwarehouse.org/data/) |
| RAOB station metadata | IEM: https://mesonet.agron.iastate.edu/ and the UWyo station inventories |
| Supplementary | SPC sounding pages: https://www.spc.noaa.gov/exper/soundings/ ; PSU BUFKIT: https://www.meteo.psu.edu/bufkit/ |

Raw and processed data are kept locally (about 0.1 TB) and are **not** stored in this repository.

## Repository layout

```
config/
  config.yaml            model-independent settings (period, QC thresholds, vertical grids, regimes)
  models/<id>.yaml       one profile per model: archive, file names, cycles, leads, grid, phases, paths,
                         report text (models/README.md: how to add a model)
  stations.csv           RAOB sites (WMO/ICAO, location, elevation), shared by every model
  bufkit_station_map.csv RAOB -> RRFS BUFR point mapping (other models: models/<id>/)
  special_valid_times.csv extra (06/18Z) valid times for GRIB extraction
environment.yml          conda environment (rrfs_verif)
scripts/
  common/    shared helpers: config + model profile, UWyo client, GRIB byte-range access, grid, BUFR decoder,
             thermo, vertical interpolation
  obs/       station list, UWyo fetch, parse, QC flags, counts
  bufkit/    AWS BUFR sounding archive + decode, IEM validation
  grib/      grid lookup, 4-point + interpolated + halo extraction, validation
  pair/      vertical alignment, errors, derived parameters, convective flags, regimes
  analysis/  aggregation, significance, figures, maps, report builder
  run_pipeline.sh  runs every stage in order (incremental)
```

Each stage directory has its own README with details.

## Running

```bash
conda env create -f environment.yml
conda activate rrfs_verif
bash scripts/run_pipeline.sh                 # fetch new data and update everything
bash scripts/run_pipeline.sh --refresh-stations   # also rebuild the station lists
bash scripts/run_pipeline.sh --final         # drop the PRELIMINARY label on the report
bash scripts/run_pipeline.sh --model hrrr    # another model: needs config/models/hrrr.yaml
```

The pipeline is model-agnostic. Everything specific to the model under test is in its profile,
`config/models/<id>.yaml` (`config.yaml` `model_profile` is the default; `--model` or the environment
variable `VERIF_MODEL` overrides it). Each model gets its own data, output and report folders, while
the observed soundings are shared. See `config/models/README.md`.

Every stage is idempotent and incremental. Manifests record completed work, so re-running later
only adds new soundings and model cycles. Model archives (e.g. the AWS RRFS bucket) may keep only a rolling window of
data, so the processed model data should be backed up locally.

## Known limitations

- **Short record.** Data run from August 2026 onward, which is not enough to fully characterise
  seasonal biases.
- **Changed launch schedules.** Routine 12Z launches were suspended at many sites in summer and
  early fall 2026, and 18Z launches were made instead. This reduces the 12Z samples and increases
  the 18Z samples.
- **Model output limitations.**
  - BUFR soundings exist only for 00/06/12/18Z cycles, so their lead times are multiples of 6 h.
  - BUFR points are not co-located with the RAOB sites.
  - GRIB profiles are on 25-hPa pressure levels, which is coarse in the boundary layer.
- **Balloon drift and timing.** The balloon drifts and takes about 90 minutes to ascend, so a
  vertical model column at the nominal time is an approximation.

## References

- Laflin, J. M., 2013: Verification of RAP model soundings in preconvective environments.
  *J. Operational Meteor.*, **1** (6), 66–70, doi:10.15191/nwajom.2013.0106.
- MacDonald, L., and C. Nowotarski, 2023: Verification of Rapid Refresh and High-Resolution Rapid
  Refresh model variables in tornadic tropical cyclones. *Wea. Forecasting*, **38** (5), 655–675.
- Wigley, L., and R. Mosier: Verification of sounding parameters from the RAP and the RAP-based and
  RUC-based SFCOA products. OU/SPC Career Experience Program.
- NWS Service Change Notice 26-48 (and amendments AAA–AAD): Implementation of the Rapid Refresh
  Forecast System (RRFS) and RRFS Ensemble Forecast System (REFS), 2026.
  https://www.weather.gov/media/notification/pdf_2026/scn26-48_RRFS_and_REFS_Implementation.pdf
- NWS Service Change Notice 26-89: Model changes related to RRFS implementation and
  NAM/SREF/HiresW/HREF decommissioning, 2026.
  https://www.weather.gov/media/notification/pdf_2026/scn26-89_RRFS_Downstream.pdf
- Bolton, D., 1980: The computation of equivalent potential temperature. *Mon. Wea. Rev.*, **108**,
  1046–1053.
- Bunkers, M. J., B. A. Klimowski, J. W. Zeitler, R. L. Thompson, and M. L. Weisman, 2000:
  Predicting supercell motion using a new hodograph technique. *Wea. Forecasting*, **15**, 61–79.
- May, R. M., et al.: MetPy: A Python package for meteorological data. Unidata,
  https://github.com/Unidata/MetPy
- Hazardous Weather Testbed (2025, 2026) and Potvin et al. (2025): full citations to be added.
