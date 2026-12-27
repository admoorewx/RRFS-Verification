# A Quick Analysis of RRFS Sounding Biases

**Andrew Moore**

12/26/26

*Draft for review*

## 1. Background

The Rapid Refresh Forecast System (RRFS) is NOAA's 3 km convection-allowing model for 0–84 h forecasts. It has
been criticised for producing too many and too intense thunderstorms (Potvin et al. 2026; HWT 2025, 2026). 
Over-active convection does not by itself mean that the RRFS *environment* forecasts (the temperature, moisture and wind profiles forecasters read from model soundings)
are biased. Known biases in earlier guidance have helped forecasters: the NAM's low-level moist bias, for
example, and the low-level dry and low-CAPE bias of the RAP in preconvective Plains environments (Laflin 2013;
Wigley and Mosier, n.d.). Prior work has already uncovered some environmental biases of the RRFS. Participants in the 2025 HWT noted 
the tendency for a moist bias within dry, post-dryline air masses (HWT 2025), and Potvin et al. (2026) outlined a cool/dry bias 
at the surface that had a deleterious influence on SBCAPE forecasts. However, these biases have not necessarily been tracked across model versions
through the implementation of the current production version, and it is not known what other biases may exist aside from the 
surface-level biases outlined by Potvin et al. (2026). 
This study compares RRFS forecast soundings with observed radiosondes (RAOBs) across the CONUS, at
lead times 3, 6, 12, 24, 36, 48, 72 h. It follows Laflin (2013) for the sounding-to-sounding comparison and MacDonald and Nowotarski
(2023) for the vertical-profile statistics.


## 1a. Quick Summary of Findings
The primary finding from this study is a notable dry bias in the low to middle troposphere that is evident at all lead times and was found to be
on the order of -1.5 to -2 C in the 2-6 km layer. In the upper troposphere (8-10 km) the dry bias is actually more pronounced at shorter lead times compared 
to longer lead times. A slight cool bias is also noted in the 0-2 km layer, and a slight warm bias is noted in the upper troposphere, though the 
severity of the bias decreases with shorter lead times. In general, the dry bias becomes more notable as both temperature and moisture 
content increase. 

These biases have detrimental effects on derived thermodynamic parameters such as MLCAPE and MUCAPE, where forecast values were found to be approximately 45-60% too low. 
A low bias of any magnitude was found in over 85% of instances where MLCAPE was observed greater than or equal to 500 J/kg. While present across the CONUS, this bias was 
most discernable in central and southeast US locations. This low-CAPE bias aligns with subjective feedback from the 2025 HWT and the results of Potvin et al. (2026). 
While not shown, it is reasonable to assume that this bias will leak into additional derived parameters such as the supercell and significant tornado parameters. 

Kinematically, RRFS forecast soundings generally depicted good skill with only a slight (1 m/s) low bias through much of the 1-16 km layer. 
The practical takeaway for forecasters is to interpret modeled CAPE fields with caution and be aware of the potential for a systematic low bias in CAPE forecasts. That said, 
it is noted that this is only a four-month sample, and it is unclear if this is a seasonal bias or a true systematic bias in the RRFS. Given the supporting evidence 
from HWT participants, there is reason to believe this bias is systematic.

One additional note: during the analysis process the question was raised whether significant differences would arise if the analysis of the derived 
parameters was completed using the MetPy or SHARPlib packages. A comparison was made between the two, and it was found that despite different most-unstable parcel 
selection methodologies between the two libraries (highest theta-e value for MetPy vs. highest CAPE parcel for SHARPlib), the resulting MUCAPE values are nearly 
identical on average (433 J/kg for MetPy and 431 J/kg for SHARPlib across the observed soundings) and MUCIN values differ by only about 3 J/kg on average. The low-CAPE bias is therefore 
not a product of the package used. 

### Summary figures

![Bias profiles by lead time](figures/summary/overview_agl_bufkit-nearest.png)

*Mean bias (model − obs) by height at 12, 24, 48 and 72 h, BUFKIT point: a dry bias through most of the profile, a cool bias in the lowest 2 km, and a small low wind speed bias above about 1 km.*

![Derived-parameter bias by lead time](figures/summary/bias_vs_lead_any_mlcape_ge500.png)

*Derived-parameter bias by lead time, GRIB interp: all soundings (blue) and those with observed or forecast MLCAPE ≥ 500 J/kg (orange). The low MLCAPE and MUCAPE biases grow with lead time.*

![CAPE bias by station](figures/summary/map_derived_instability_bufkit-nearest_all.png)

*MLCAPE (top) and MUCAPE (bottom) bias by station at 12, 24, 48 and 72 h, BUFKIT point, all QC-pass soundings. Blue = forecast too low.*

![CAPE bias by MLCAPE](figures/summary/regime_mlcape_bufkit-nearest.png)

*CAPE bias binned by MLCAPE, BUFKIT point, on the observed value (left) and the forecast value (right). Selection alone tilts the two sides in opposite directions, so only a bias present in both can be attributed to the model.*

![Typical low-CAPE case, LIX](figures/summary/typical1_LIX_2026092300_f24.png)

*Typical low-CAPE case (error near the median): Slidell, LA (LIX), 00Z 23 Sep 2026, RAOB (left) and RRFS 24 h forecast (right, RAOB in grey), with mixed-layer and most-unstable parcel traces. MLCAPE 2033 observed vs 964 forecast; MUCAPE 2300 observed vs 1179 forecast J/kg.*

![Typical low-CAPE case, ILN](figures/summary/typical3_ILN_2026090400_f24.png)

*Typical low-CAPE case (error near the median): Wilmington, OH (ILN), 00Z 4 Sep 2026, as above. MLCAPE 2007 observed vs 940 forecast; MUCAPE 2790 observed vs 1411 forecast J/kg.*

![Large-error low-CAPE case, SGF](figures/summary/large-error2_SGF_2026091212_f24.png)

*Large-error low-CAPE case (error near the 10th percentile): Springfield, MO (SGF), 12Z 12 Sep 2026, as above. MLCAPE 2130 observed vs 140 forecast; MUCAPE 3279 observed vs 449 forecast J/kg. In all three cases the forecast mixed layer is drier and slightly cooler than observed.*

![SHARPlib vs MetPy](figures/summary/engine_scatter.png)

*SHARPlib vs MetPy derived parameters for the same observed soundings. MLCAPE and MUCAPE agree closely; CIN shows more scatter.*


## 2. Data

| Item | Source | Notes |
|---|---|---|
| Observed soundings | University of Wyoming upper-air archive, 1-s BUFR CSV via the wsgi service (https://weather.uwyo.edu/wsgi/sounding); launches found from the per-station yearly inventory | 73 CONUS stations with data; QC flags; nine sites report coarse-resolution soundings instead of 1-s data (see §3) |
| RRFS GRIB2 (3 km CONUS, pressure levels) | AWS Open Data `noaa-rrfs-ops-pds` (https://registry.opendata.aws/noaa-rrfs-ops/); byte-range extraction of the 4 surrounding grid points plus the bilinearly-interpolated point | 37 levels 1000–100 hPa every 25 hPa; at lead times 3, 6, 12, 24, 36, 48, 72 h |
| RRFS BUFKIT / BUFR soundings | AWS `rrfs.tHHz.bufrsnd.tar.gz` 00/06/12/18Z cycles only, decoded in-house; validated against the IEM BUFKIT archive (https://mtarchive.geol.iastate.edu) | single native-grid column per site, 65 hybrid levels, leads 0–84 h |
| Model change history | NWS Service Change Notices SCN 26-48, SCN 26-89 | Analysis starts 2026-08-13; Analysis ends 2026-12-21 |

Analysis period (this draft): valid dates **2026-08-13 to 2026-12-21**.

| month   | 00Z all / QC   | 12Z all / QC   | 18Z all / QC   | otherZ all / QC   |
|:--------|:---------------|:---------------|:---------------|:------------------|
| 2026-08 | 1233 / 1154    | 850 / 809      | 552 / 516      | 157 / 150         |
| 2026-09 | 1836 / 1682    | 1269 / 1199    | 772 / 690      | 196 / 186         |
| 2026-10 | 1972 / 1815    | 1358 / 1235    | 788 / 721      | 210 / 191         |
| 2026-11 | 1973 / 1779    | 1983 / 1802    | 110 / 93       | 148 / 104         |
| 2026-12 | 1368 / 1247    | 1369 / 1255    | 31 / 23        | 46 / 31           |
| total   | 8382 / 7677    | 6829 / 6300    | 2253 / 2043    | 757 / 662         |

*Table 1. Observed soundings by month and launch-hour class (all launches / QC-pass). Station-level counts are shown in the map below.*

![Station sample size](figures/maps/map_stations_sample_size.png)

|   lead (h) |   BUFKIT |   GRIB (per point) |
|-----------:|---------:|-------------------:|
|          0 |    16221 |                  0 |
|          3 |        0 |              16221 |
|          6 |    16162 |              16162 |
|         12 |    16159 |              16135 |
|         24 |    16095 |              16095 |
|         36 |    16033 |              16033 |
|         48 |    15969 |              15969 |
|         72 |    15849 |              15849 |
|         84 |    15793 |                  0 |

*Table 2. Paired RAOB–model profiles by source and lead (QC-pass, all hours).*

## 3. Methods

* **Matching.** Every RAOB is paired with every RRFS profile valid at its UWyo nominal time. Errors are **model − observation** throughout.
* **Vertical grids.** All profiles are interpolated, without extrapolation, onto 0–16 km AGL every 100 m (following
  MacDonald and Nowotarski 2023) and onto 24 standard pressure levels. Variables: T, Td, mixing ratio,
  wind speed and direction (direction only where the obs speed is ≥ 5 kt), u, v, and geopotential height on pressure
  levels.
* **Coarse soundings.** To avoid inventing structure, values are not interpolated across a gap between reported levels of more than
  500 m (temperature and moisture) or 1000 m (wind). About 8% of the QC-pass RAOBs (1,261 of 16,682, from nine sites: AMF3, XMR, VBG, LMN,
  LGF, PSR, YPG, VPS and EDW) are not 1-s soundings; they contain only the mandatory and significant levels, where larger gaps are normal
  because the profile is close to linear between levels. A check of soundings that could not be assigned to an environmental regime showed
  that the original limits were removing valid parts of these profiles. Gaps near the ground left MLCAPE undefined, and gaps higher up cut
  the profile short, so the observed CAPE was too low. The limit for these soundings was therefore raised to 1500 m, the same limit used in
  their quality control, and the analysis was repeated. No 1-s sounding was affected. The overall biases changed little, but the
  apparent high MLCAPE bias at AMF3 and XMR in an initial version of the results was caused by the truncated profiles and is no longer present.
* **Sounding vs surface analysis.** The sounding analysis starts at **100 m AGL**: model values below the
  lowest native model level (BUFKIT ≈ 13 m; GRIB the lowest above-ground isobaric level, median ≈ 120 m) are not
  verified, so no sounding error is a model 2 m / 10 m value or an interpolation toward one. The first layer is
  therefore 0.1–1 km. The screen level (model 2 m T/Td/mixing ratio and 10 m wind against the RAOB surface ob) is
  verified separately in §4.9.
* **Model profiles.** The primary GRIB profile is interpolated bilinearly to the RAOB site from the 4 surrounding grid points
  ("GRIB interp"); the surface figures also show the nearest of those grid points. The BUFKIT point is a separate native-grid
  column, usually within a few km of the site, and is always treated as its own estimate. A time-matched version of the BUFKIT
  profile, blended to the time the balloon passed each level, is used to check launch-timing effects (see §4.3). BUFKIT exists
  only for the 00/06/12/18Z cycles, so its leads at synoptic valid times are multiples of 6 h. BUFKIT pairs at the three 'poor'
  sites (VPS, YPG, APG; > 30 km) are excluded.
* **Statistics.** Bias, MAE and RMSE at every level. Significance at each level uses the two-sided Wilcoxon
  signed-rank test at 95 % (MacDonald and Nowotarski 2023), computed from 81-bin signed |error| histograms in a single
  streaming pass. Errors are correlated between stations on the same day and between levels, so the
  Wilcoxon p-values (which assume independent samples) are complemented by a **day-block bootstrap**: whole valid
  days are resampled with replacement (1000 replicates), which gives a 95 % CI for every bias and an
  effective sample size n_eff = SD² / SE²_boot. A bias is called significant here only when **both** tests agree.
* **Stratification** (one factor at a time): lead time, launch hour (00/12/18 UTC), month and
  observed-sounding regime. Only RAOBs that passed QC are used.
* **Spatial.** No regions are defined. Errors are mapped per station (layer mean per sounding).
* **Derived parameters.** ML/MU CAPE and CIN, LCL, lapse rates, PW, shear, SRH and freezing level,
  computed with SHARPlib on the common grid for obs and model alike. The derived-parameter profiles keep the screen level
  as their lowest point, but the most-unstable parcel is searched only from 100 m AGL up (and, for a model
  profile, from its lowest native level if higher), and SBCAPE/SBCIN are not verified since we're purposefully omitting the surface level.
  RAOBs flagged `obs_psfc_suspect` are excluded.
* **f000** (BUFKIT only) is reported as an analysis-fit check, never as forecast skill.

## 4. Results

### 4.1 Vertical error profiles

GRIB bilinear point, bias by lead (AGL and pressure levels):

![overview agl](figures/profiles/overview_agl_grib-interp.png)
![overview plev](figures/profiles/overview_plev_grib-interp.png)

Layer summary for the featured leads:

| variable         | 12 h                                             | 24 h                                             | 48 h                                             | 72 h                                            |
|:-----------------|:-------------------------------------------------|:-------------------------------------------------|:-------------------------------------------------|:------------------------------------------------|
| T 0.1-1km (°C)   | -0.21 [-0.24, -0.18]*; MAE 0.71; n=16135 (3981)  | -0.27 [-0.32, -0.24]*; MAE 0.84; n=16095 (3061)  | -0.38 [-0.44, -0.32]*; MAE 1.06; n=15969 (1621)  | -0.44 [-0.53, -0.36]*; MAE 1.30; n=15849 (1464) |
| Td 0.1-1km (°C)  | -0.68 [-0.72, -0.64]*; MAE 1.55; n=16135 (9085)  | -0.68 [-0.73, -0.64]*; MAE 1.68; n=16095 (9488)  | -0.77 [-0.83, -0.72]*; MAE 1.99; n=15969 (10032) | -0.88 [-0.96, -0.80]*; MAE 2.35; n=15849 (5794) |
| w 0.1-1km (g/kg) | -0.34 [-0.38, -0.31]*; MAE 0.71; n=16135 (3501)  | -0.35 [-0.38, -0.31]*; MAE 0.76; n=16095 (3344)  | -0.39 [-0.42, -0.35]*; MAE 0.89; n=15969 (4125)  | -0.43 [-0.48, -0.39]*; MAE 1.03; n=15849 (3914) |
| T 850hPa (°C)    | -0.11 [-0.14, -0.09]*; MAE 0.79; n=15030 (5825)  | -0.17 [-0.21, -0.13]*; MAE 0.89; n=14991 (4123)  | -0.25 [-0.30, -0.19]*; MAE 1.07; n=14872 (2359)  | -0.29 [-0.36, -0.22]*; MAE 1.30; n=14759 (2243) |
| Td 850hPa (°C)   | -0.90 [-1.00, -0.82]*; MAE 2.85; n=15030 (9559)  | -0.96 [-1.06, -0.86]*; MAE 3.08; n=14991 (8587)  | -1.13 [-1.27, -1.00]*; MAE 3.64; n=14872 (7078)  | -1.33 [-1.50, -1.17]*; MAE 4.30; n=14759 (6223) |
| T 500hPa (°C)    | -0.11 [-0.13, -0.09]*; MAE 0.52; n=16135 (3286)  | -0.09 [-0.12, -0.06]*; MAE 0.60; n=16095 (2401)  | -0.05 [-0.09, -0.01]*; MAE 0.79; n=15969 (2340)  | +0.04 [-0.02, +0.09]; MAE 1.03; n=15849 (2411)  |
| Td 700hPa (°C)   | -1.32 [-1.43, -1.21]*; MAE 3.79; n=16135 (9695)  | -1.41 [-1.54, -1.29]*; MAE 4.14; n=16095 (9238)  | -1.49 [-1.64, -1.35]*; MAE 4.95; n=15969 (9890)  | -1.58 [-1.77, -1.41]*; MAE 5.90; n=15849 (9093) |
| WS 850hPa (m/s)  | -0.28 [-0.32, -0.24]*; MAE 1.65; n=15028 (11665) | -0.23 [-0.28, -0.18]*; MAE 1.80; n=14988 (9405)  | -0.20 [-0.25, -0.15]*; MAE 2.11; n=14870 (9825)  | -0.28 [-0.36, -0.21]*; MAE 2.47; n=14756 (7253) |
| WS 250hPa (m/s)  | -0.52 [-0.57, -0.46]*; MAE 2.32; n=16127 (13464) | -0.62 [-0.70, -0.55]*; MAE 2.82; n=16087 (10336) | -0.71 [-0.83, -0.60]*; MAE 3.86; n=15963 (7875)  | -0.83 [-0.99, -0.67]*; MAE 4.92; n=15843 (6500) |

*Table 3. Layer-mean error per sounding, GRIB bilinear point, QC-pass RAOBs. Cell: bias [95 % day-block CI];
MAE; n (n_eff). `*` = significant by both Wilcoxon (p < 0.05) and bootstrap.*

### 4.2 Lead dependence (72 h featured)

![lead](figures/lead_dependence_interp.png)

*Table 4. Bias (`*` significant) / MAE by lead, GRIB interp.*

| variable   | 3 h           | 6 h           | 12 h          | 24 h          | 36 h          | 48 h          | 72 h          |
|:-----------|:--------------|:--------------|:--------------|:--------------|:--------------|:--------------|:--------------|
| T 0.1-1km  | -0.15* / 0.61 | -0.18* / 0.66 | -0.21* / 0.71 | -0.27* / 0.84 | -0.34* / 0.95 | -0.38* / 1.06 | -0.44* / 1.30 |
| Td 0.1-1km | -0.64* / 1.51 | -0.66* / 1.53 | -0.68* / 1.55 | -0.68* / 1.68 | -0.76* / 1.83 | -0.77* / 1.99 | -0.88* / 2.35 |
| T 500hPa   | -0.11* / 0.51 | -0.11* / 0.51 | -0.11* / 0.52 | -0.09* / 0.60 | -0.09* / 0.68 | -0.05* / 0.79 | +0.04 / 1.03  |
| WS 250hPa  | -0.38* / 1.95 | -0.51* / 2.11 | -0.52* / 2.32 | -0.62* / 2.82 | -0.68* / 3.33 | -0.71* / 3.86 | -0.83* / 4.92 |

### 4.3 Stratifications

Although bulk statistics are beneficial, the observed RAOBs were broken down by a variety of regimes and characteristics to 
help identify more subtle biases. The following sections outline the primary stratifications that were investigated. The tables 
give the bias of selected layers at 24 h and 72 h (`*` = significant by both tests).


#### Month (short record; see Limitations)

With a record of only a few months, a month-to-month difference cannot be separated from the RRFS's transition from parallel to production or from sampling noise.
This particular research question will have to be answered in future months.

*24 h:*

| stratum      | T 0.1-1km        | Td 0.1-1km       | w 0.1-1km        | T 500hPa         | Td 700hPa        | WS 250hPa        |
|:-------------|:-----------------|:-----------------|:-----------------|:-----------------|:-----------------|:-----------------|
| QC-pass, all | -0.27* (n=16095) | -0.68* (n=16095) | -0.35* (n=16095) | -0.09* (n=16095) | -1.41* (n=16095) | -0.62* (n=16087) |
| 2026-08      | -0.11* (n=2288)  | -0.68* (n=2288)  | -0.51* (n=2288)  | +0.17* (n=2288)  | -1.03* (n=2288)  | -0.60* (n=2285)  |
| 2026-09      | -0.15* (n=3661)  | -0.75* (n=3661)  | -0.49* (n=3661)  | +0.02 (n=3661)   | -0.95* (n=3661)  | -0.36* (n=3659)  |
| 2026-10      | -0.29* (n=3901)  | -0.78* (n=3901)  | -0.40* (n=3901)  | -0.11* (n=3901)  | -1.46* (n=3901)  | -0.63* (n=3899)  |
| 2026-11      | -0.38* (n=3716)  | -0.61* (n=3716)  | -0.20* (n=3716)  | -0.21* (n=3716)  | -1.65* (n=3716)  | -0.68* (n=3716)  |
| 2026-12      | -0.42* (n=2529)  | -0.53* (n=2529)  | -0.14* (n=2529)  | -0.28* (n=2529)  | -1.98* (n=2529)  | -0.92* (n=2528)  |

*72 h:*

| stratum      | T 0.1-1km        | Td 0.1-1km       | w 0.1-1km        | T 500hPa        | Td 700hPa        | WS 250hPa        |
|:-------------|:-----------------|:-----------------|:-----------------|:----------------|:-----------------|:-----------------|
| QC-pass, all | -0.44* (n=15849) | -0.88* (n=15849) | -0.43* (n=15849) | +0.04 (n=15849) | -1.58* (n=15849) | -0.83* (n=15843) |
| 2026-08      | +0.02 (n=2042)   | -0.94* (n=2042)  | -0.68* (n=2042)  | +0.42* (n=2042) | -1.47* (n=2042)  | -0.22 (n=2041)   |
| 2026-09      | -0.21* (n=3661)  | -0.88* (n=3661)  | -0.56* (n=3661)  | +0.12* (n=3661) | -1.43* (n=3661)  | -0.48* (n=3659)  |
| 2026-10      | -0.58* (n=3901)  | -1.02* (n=3901)  | -0.47* (n=3901)  | +0.02 (n=3901)  | -1.44* (n=3901)  | -0.83* (n=3899)  |
| 2026-11      | -0.64* (n=3716)  | -0.86* (n=3716)  | -0.31* (n=3716)  | -0.13* (n=3716) | -1.79* (n=3716)  | -1.04* (n=3716)  |
| 2026-12      | -0.66* (n=2529)  | -0.66* (n=2529)  | -0.18* (n=2529)  | -0.13* (n=2529) | -1.78* (n=2529)  | -1.51* (n=2528)  |

![month](figures/strata/strata_month_agl_grib-interp_L24.png)


#### Observed regime

HWT participants noted that the RRFS exhibited a moist bias in post-dryline regimes, which suggests the presence of regime-dependent 
biases. To investigate this further, soundings were classified based on the following criteria: 

1. **Preconvective** (`preconv`): MLCAPE of at least 500 J/kg, the threshold used by Laflin (2013).
2. **Weakly preconvective** (`weak_preconv`): MLCAPE of at least 100 but less than 500 J/kg.
3. **Dry post-frontal** (`dry_postfrontal`): MLCAPE below 100 J/kg, precipitable water at or below the 25th percentile for that station, 
   and a mean 0–1 km wind with a northerly component. The percentile is taken from the station's own soundings within 30 days of the 
   same time of year, so "dry" means dry for that site and season.
4. **Stable** (`stable_sbi`): a surface-based inversion, with the warmest temperature in the lowest 1 km at least 3 °C above the surface temperature.
5. **Other** (`other`): none of the above.

The criteria were applied in the order listed, and each sounding was assigned to the first class it met. For example, a sounding with 600 J/kg of MLCAPE and 
a surface inversion is counted as preconvective. Only the observed sounding was used, so a forecast error cannot change the class. Note that no 
class isolates post-dryline environments specifically; the dry post-frontal class is the closest available, but it targets dry air behind cold fronts.


*24 h:*

| stratum         | T 0.1-1km        | Td 0.1-1km       | w 0.1-1km        | T 500hPa         | Td 700hPa        | WS 250hPa        |
|:----------------|:-----------------|:-----------------|:-----------------|:-----------------|:-----------------|:-----------------|
| QC-pass, all    | -0.27* (n=16095) | -0.68* (n=16095) | -0.35* (n=16095) | -0.09* (n=16095) | -1.41* (n=16095) | -0.62* (n=16087) |
| dry_postfrontal | -0.31* (n=2342)  | -0.39* (n=2342)  | -0.11* (n=2342)  | -0.21* (n=2342)  | -2.26* (n=2342)  | -0.87* (n=2342)  |
| other           | -0.11* (n=7278)  | -0.46* (n=7278)  | -0.18* (n=7278)  | -0.10* (n=7278)  | -1.24* (n=7278)  | -0.60* (n=7275)  |
| preconv         | -0.46* (n=2624)  | -1.16* (n=2624)  | -0.98* (n=2624)  | +0.08* (n=2624)  | -1.11* (n=2624)  | -0.66* (n=2621)  |
| stable_sbi      | -0.53* (n=2492)  | -1.05* (n=2492)  | -0.34* (n=2492)  | -0.22* (n=2492)  | -1.69* (n=2492)  | -0.48* (n=2491)  |
| weak_preconv    | -0.25* (n=1359)  | -0.77* (n=1359)  | -0.46* (n=1359)  | +0.08* (n=1359)  | -0.91* (n=1359)  | -0.54* (n=1358)  |

*72 h:*

| stratum         | T 0.1-1km        | Td 0.1-1km       | w 0.1-1km        | T 500hPa        | Td 700hPa        | WS 250hPa        |
|:----------------|:-----------------|:-----------------|:-----------------|:----------------|:-----------------|:-----------------|
| QC-pass, all    | -0.44* (n=15849) | -0.88* (n=15849) | -0.43* (n=15849) | +0.04 (n=15849) | -1.58* (n=15849) | -0.83* (n=15843) |
| dry_postfrontal | -0.43* (n=2336)  | -0.01 (n=2336)   | +0.04 (n=2336)   | +0.05 (n=2336)  | -0.53 (n=2336)   | -1.09* (n=2336)  |
| other           | -0.30* (n=7212)  | -0.71* (n=7212)  | -0.26* (n=7212)  | +0.01 (n=7212)  | -1.74* (n=7212)  | -0.82* (n=7209)  |
| preconv         | -0.45* (n=2515)  | -1.49* (n=2515)  | -1.22* (n=2515)  | +0.21* (n=2515) | -1.51* (n=2515)  | -0.72* (n=2514)  |
| stable_sbi      | -0.92* (n=2485)  | -1.50* (n=2485)  | -0.47* (n=2485)  | -0.17* (n=2485) | -2.35* (n=2485)  | -0.82* (n=2484)  |
| weak_preconv    | -0.38* (n=1301)  | -1.09* (n=1301)  | -0.63* (n=1301)  | +0.20* (n=1301) | -1.24* (n=1301)  | -0.61* (n=1300)  |

![regime](figures/strata/strata_regime_agl_grib-interp_L24.png)




#### Launch hour: 00Z vs 12Z vs 18Z

Are any biases dependent on the balloon launch hour? The primary hours investigated were 00 and 12 UTC, but a collection of just 
under 2000 18 UTC soundings allows for some insight into the potential for diurnal biases. In short, low-level cool and dry biases
were slightly more pronounced at 12 UTC than at either 00 or 18 UTC. 

Bias and MAE by nominal launch hour (GRIB interp, QC-pass, layer means per sounding). In this record 18Z is mostly a routine hour: from August to October many sites launched at 00Z and about 17–18Z instead of 00Z and 12Z, and returned to 12Z in November. The 18Z sample is therefore those sites in August–October; the Aug–Oct rows remove the season difference but 12Z and 18Z still come from different stations. Soundings (stations) at 24 h: 00Z 7560 (72), 12Z 6217 (70), 18Z 1994 (61).

*Table: bias / MAE at 24 h by launch hour.*

| cell       | sample   | 00Z bias / MAE   | 12Z bias / MAE   | 18Z bias / MAE   |
|:-----------|:---------|:-----------------|:-----------------|:-----------------|
| T 0.1-1km  | all      | -0.27 / 0.86     | -0.45 / 0.78     | +0.28 / 0.92     |
| T 0.1-1km  | Aug–Oct  | -0.23 / 0.90     | -0.44 / 0.75     | +0.31 / 0.94     |
| Td 0.1-1km | all      | -0.63 / 1.68     | -0.82 / 1.68     | -0.44 / 1.62     |
| Td 0.1-1km | Aug–Oct  | -0.78 / 1.76     | -0.85 / 1.63     | -0.48 / 1.62     |
| T 850hPa   | all      | -0.13 / 0.86     | -0.25 / 0.88     | -0.03 / 1.04     |
| T 850hPa   | Aug–Oct  | -0.06 / 0.83     | -0.20 / 0.79     | -0.02 / 1.07     |
| T 500hPa   | all      | -0.05 / 0.61     | -0.18 / 0.60     | +0.06 / 0.60     |
| T 500hPa   | Aug–Oct  | +0.07 / 0.61     | -0.13 / 0.56     | +0.09 / 0.59     |
| Td 500hPa  | all      | -1.61 / 4.85     | -1.64 / 4.73     | -1.26 / 4.81     |
| Td 500hPa  | Aug–Oct  | -1.02 / 4.84     | -0.77 / 4.65     | -1.29 / 4.82     |
| WS 250hPa  | all      | -0.59 / 2.79     | -0.69 / 2.88     | -0.57 / 2.78     |
| WS 250hPa  | Aug–Oct  | -0.53 / 2.71     | -0.52 / 2.79     | -0.53 / 2.76     |

Balloons are released a median 54 minutes before the nominal hour (similar at every hour), but the forecast verifies at the nominal hour. The time-matched BUFKIT series blends the N−1 h and N h forecasts to the time the balloon passed each level; on the same soundings, the difference between the two series is a timing effect, not a model error. At 24 h the timing effect on the 0.1–1 km temperature bias is +0.50 °C at 18Z, against -0.09 at 00Z and -0.09 at 12Z: late-morning warming is fast, so a forecast valid at 18Z is compared with air sampled an hour earlier. Time-matched, the 18Z bias is -0.21 °C, in line with the other hours, so the 18Z warm bias in the GRIB figures is mostly a timing artefact. Dewpoint is barely affected.

*Table: 0.1–1 km bias at 24 h, BUFKIT nearest vs time-matched, same soundings.*

| variable   |   hour |    n |   bias_nearest |   bias_time_matched |   timing_effect |
|:-----------|-------:|-----:|---------------:|--------------------:|----------------:|
| dwpt_c     |     00 | 7560 |         -0.614 |              -0.532 |          -0.082 |
| dwpt_c     |     12 | 6217 |         -0.795 |              -0.761 |          -0.034 |
| dwpt_c     |     18 | 1994 |         -0.431 |              -0.462 |           0.031 |
| temp_c     |     00 | 7560 |         -0.278 |              -0.183 |          -0.095 |
| temp_c     |     12 | 6217 |         -0.38  |              -0.292 |          -0.089 |
| temp_c     |     18 | 1994 |          0.292 |              -0.209 |           0.501 |

![hour bias](figures/hour/hour_bias_all_grib-interp.png)
![hour bias Aug-Oct](figures/hour/hour_bias_augoct_grib-interp.png)

### 4.4 Spatial patterns

Per-station bias maps (layers 0.1–1 km AGL, 850, 700, 500 and 250 hPa; leads 12/24/48/72 h) are shown below for temperature and dewpoint. Stations with fewer than 20 QC-pass soundings in a cell are drawn as grey × markers (bias not shown).

![map T](figures/maps/map_bias_grib-interp_temp_c.png)
![map Td](figures/maps/map_bias_grib-interp_dwpt_c.png)




### 4.5 Derived parameters

Laflin (2013) found RAP 6–12 h forecasts under-predicting SBCAPE in about 82% of preconvective cases, with a boundary-layer dry bias. The table repeats that comparison for the RRFS (GRIB interp; QC-pass RAOBs without a suspect surface pressure) with MLCAPE and MUCAPE. SBCAPE is not verified here: its parcel is the model 2 m value, which is verified on its own in §4.9, so a screen-level error would otherwise be counted twice. The MU parcel is searched from 100 m AGL upward (for a model profile, from its lowest native level if that is higher), for the RAOB and the model alike. `pct_under` is the share of cases the model under-forecasts.

|   lead_h | subset           | param          |     n |   mean_obs |   mean_fcst | bias [CI]                       |      mae |     r |   pct_under |   p_wilcoxon |
|---------:|:-----------------|:---------------|------:|-----------:|------------:|:--------------------------------|---------:|------:|------------:|-------------:|
|       24 | all              | mlcape         | 16086 |    256.1   |     147.1   | -109 [-131, -88.4]              |  146.4   | 0.809 |          32 |     0        |
|       24 | all              | mucape         | 16086 |    406     |     221     | -185 [-219, -154]               |  220.6   | 0.835 |          46 |     0        |
|       24 | all              | mlcin          | 16086 |    -30.7   |     -27.51  | +3.19 [+1.59, +4.84]            |   25.05  | 0.574 |          21 |     0.42     |
|       24 | all              | mucin          | 16086 |    -26.87  |     -24.14  | +2.73 [+1.19, +4.26]            |   25.45  | 0.48  |          27 |     0.21     |
|       24 | all              | sb_lcl_agl_m   | 16086 |    910     |     811.2   | -98.8 [-112, -86.6]             |  302.1   | 0.873 |          58 |     4.9e-183 |
|       24 | all              | lr_700_500_ckm | 16086 |      6.052 |       6.077 | +0.0249 [+0.0154, +0.034]       |    0.341 | 0.89  |          47 |     1.2e-15  |
|       24 | all              | pw_mm          | 16086 |     23.28  |      21.88  | -1.4 [-1.5, -1.32]              |    2.401 | 0.977 |          71 |     0        |
|       24 | all              | shear_0_6km_ms | 16086 |     15.92  |      15.38  | -0.536 [-0.588, -0.485]         |    2.471 | 0.94  |          57 |     3.1e-105 |
|       24 | all              | srh_0_1km_m2s2 | 16086 |     38.46  |      30.56  | -7.89 [-8.75, -7.09]            |   30.76  | 0.816 |          57 |     5.7e-108 |
|       24 | obs_mlcape_ge500 | mlcape         |  2624 |   1410     |     762.1   | -648 [-676, -619]               |  741.3   | 0.571 |          88 |     0        |
|       24 | obs_mlcape_ge500 | mucape         |  2624 |   2003     |    1074     | -929 [-965, -889]               | 1003     | 0.559 |          90 |     0        |
|       24 | obs_mlcape_ge500 | mlcin          |  2624 |    -51.8   |     -81.88  | -30.1 [-32.7, -27.1]            |   47.56  | 0.67  |          72 |     4.1e-138 |
|       24 | obs_mlcape_ge500 | mucin          |  2624 |    -34.1   |     -56.92  | -22.8 [-25.2, -20.6]            |   37.3   | 0.618 |          72 |     1e-121   |
|       24 | obs_mlcape_ge500 | sb_lcl_agl_m   |  2624 |    970.5   |     873.6   | -96.9 [-115, -79.7]             |  299.3   | 0.875 |          58 |     3.2e-32  |
|       24 | obs_mlcape_ge500 | lr_700_500_ckm |  2624 |      6.065 |       6.085 | +0.0206 [-0.00497, +0.0451]     |    0.339 | 0.862 |          48 |     0.0061   |
|       24 | obs_mlcape_ge500 | pw_mm          |  2624 |     44.53  |      41.6   | -2.93 [-3.09, -2.77]            |    4.095 | 0.913 |          78 |     2.5e-207 |
|       24 | obs_mlcape_ge500 | shear_0_6km_ms |  2624 |      9.419 |       8.824 | -0.595 [-0.732, -0.463]         |    2.338 | 0.875 |          59 |     5.5e-26  |
|       24 | obs_mlcape_ge500 | srh_0_1km_m2s2 |  2624 |     22.12  |      16.26  | -5.86 [-7.59, -4.22]            |   27.1   | 0.675 |          55 |     1.2e-12  |
|       72 | all              | mlcape         | 15840 |    247.7   |     127.1   | -120 [-145, -98.6]              |  164.2   | 0.727 |          32 |     0        |
|       72 | all              | mucape         | 15840 |    394.2   |     194.8   | -199 [-237, -166]               |  244.4   | 0.775 |          45 |     0        |
|       72 | all              | mlcin          | 15840 |    -30.1   |     -23.52  | +6.58 [+4.56, +8.78]            |   28.05  | 0.441 |          20 |     7.6e-11  |
|       72 | all              | mucin          | 15840 |    -26.52  |     -20.43  | +6.09 [+4.21, +7.99]            |   26.75  | 0.397 |          26 |     1.4e-16  |
|       72 | all              | sb_lcl_agl_m   | 15840 |    908.8   |     806     | -103 [-120, -85.5]              |  346.3   | 0.834 |          58 |     3.7e-154 |
|       72 | all              | lr_700_500_ckm | 15840 |      6.052 |       6.024 | -0.0278 [-0.0487, -0.00737]     |    0.512 | 0.744 |          52 |     1.3e-07  |
|       72 | all              | pw_mm          | 15840 |     23.06  |      21.55  | -1.52 [-1.64, -1.39]            |    3.517 | 0.944 |          66 |     0        |
|       72 | all              | shear_0_6km_ms | 15840 |     16     |      15.24  | -0.76 [-0.873, -0.653]          |    3.811 | 0.849 |          56 |     2.8e-77  |
|       72 | all              | srh_0_1km_m2s2 | 15840 |     38.78  |      31.02  | -7.76 [-8.94, -6.74]            |   38.61  | 0.696 |          55 |     3.6e-59  |
|       72 | obs_mlcape_ge500 | mlcape         |  2515 |   1400     |     643.9   | -756 [-792, -723]               |  842.7   | 0.476 |          89 |     0        |
|       72 | obs_mlcape_ge500 | mucape         |  2515 |   1992     |     937.2   | -1.05e+03 [-1.1e+03, -1.02e+03] | 1127     | 0.492 |          91 |     0        |
|       72 | obs_mlcape_ge500 | mlcin          |  2515 |    -51.49  |     -76.49  | -25 [-28.4, -21.2]              |   53.33  | 0.5   |          67 |     5.2e-83  |
|       72 | obs_mlcape_ge500 | mucin          |  2515 |    -33.75  |     -53.78  | -20 [-23.1, -17.1]              |   40.44  | 0.502 |          69 |     1.5e-85  |
|       72 | obs_mlcape_ge500 | sb_lcl_agl_m   |  2515 |    965.3   |     908.3   | -57.1 [-80, -34.5]              |  326.1   | 0.854 |          56 |     2.8e-15  |
|       72 | obs_mlcape_ge500 | lr_700_500_ckm |  2515 |      6.059 |       6.051 | -0.00876 [-0.0504, +0.0334]     |    0.455 | 0.75  |          49 |     0.72     |
|       72 | obs_mlcape_ge500 | pw_mm          |  2515 |     44.52  |      41.3   | -3.23 [-3.5, -2.96]             |    5.25  | 0.843 |          73 |     4.2e-139 |
|       72 | obs_mlcape_ge500 | shear_0_6km_ms |  2515 |      9.527 |       8.944 | -0.583 [-0.749, -0.398]         |    2.808 | 0.817 |          56 |     5.1e-14  |
|       72 | obs_mlcape_ge500 | srh_0_1km_m2s2 |  2515 |     22.49  |      15.83  | -6.66 [-8.83, -4.59]            |   30.59  | 0.59  |          56 |     1.7e-12  |

![scatter24](figures/derived/scatter_grib-interp_L24.png)
![scatter72](figures/derived/scatter_grib-interp_L72.png)


#### Derived parameters by station

The same maps for derived parameters, one colour scale per parameter: CAPE and CIN in convective environments
(RAOB or forecast MUCAPE ≥ 500 J/kg; over all soundings the median CAPE is zero, which dilutes the bias), shear,
SRH, lapse rates, PW, LCL and freezing level over all soundings. At 24 h (GRIB interp, stations with n ≥ 20): MLCAPE in convective environments: 47 of 47 stations negative, median station bias -417 J/kg; 0–6 km shear: 68 of 70 stations negative, median station bias -0.51 m/s; 0–1 km SRH: 63 of 70 stations negative, median station bias -7.49 m²/s².


![derived map](figures/maps/map_derived_instability_grib-interp_any_mucape_ge500.png)

![derived map](figures/maps/map_derived_inhibition_grib-interp_any_mucape_ge500.png)

![derived map](figures/maps/map_derived_kinematics_grib-interp_all.png)

![derived map](figures/maps/map_derived_thermo_grib-interp_all.png)



### 4.6 Bias by environment

Errors binned by the value of a physical parameter: 0.1–1 km biases by surface temperature, 0.1–1 km mixing-ratio
bias by 0.1–1 km mixing ratio, 5–10 km wind-speed bias by 5–10 km wind speed, and CAPE bias by MLCAPE (GRIB interp shown). Each is binned twice,
on the observed and on the forecast value. Selecting on one side alone tilts the error with the bin value
(regression to the mean): down when binned on the observation, up when binned on the forecast. A dependence that
appears in both panels belongs to the model.


![regime](figures/regime/regime_sfc_temp_grib-interp.png)

![regime](figures/regime/regime_mixr_01_grib-interp.png)

![regime](figures/regime/regime_wspd_5_10_grib-interp.png)

![regime](figures/regime/regime_mlcape_grib-interp.png)


### 4.7 The largest-error soundings

For each base variable, every QC-pass sounding is scored by the RMS model − obs error over 0–12 km AGL (GRIB interp), averaged over the GRIB leads (at least four). A high score means every forecast valid at that time was wrong, not one run. The 20 highest per variable are plotted as a skew-T and hodograph with all leads coloured from light (3 h) to dark (72 h), plus the error profile. The worst case per variable is shown below to help illustrate biases. Some may be observation problems that passed QC, such as a humidity sensor that reads near saturation through the whole upper troposphere (QC checks saturation over water only).


![worst](figures/worst/temp_c/rank01_SLC_2026121600.png)

![worst](figures/worst/dwpt_c/rank01_RNK_2026101712.png)

![worst](figures/worst/mixr_gkg/rank01_KEY_2026082400.png)

![worst](figures/worst/wspd_ms/rank01_ABR_2026101518.png)


### 4.8 Analysis fit (f000; not forecast skill)

BUFKIT f000 minus RAOB on pressure levels (all levels averaged). This checks how closely the analysis fits the observations; it is not forecast skill.

| variable   |   mean abs(bias) over levels |   mean MAE |   max n |
|:-----------|-----------------------------:|-----------:|--------:|
| dwpt_c     |                        1.268 |      2.674 |   16204 |
| hght_m     |                        1.283 |      4.627 |   16204 |
| mixr_gkg   |                        0.107 |      0.354 |   16204 |
| temp_c     |                        0.084 |      0.511 |   16204 |
| u_ms       |                        0.139 |      1.275 |   16204 |
| v_ms       |                        0.031 |      1.292 |   16204 |
| wdir_deg   |                        0.213 |      8.529 |   16049 |
| wspd_ms    |                        0.318 |      1.282 |   16204 |

![f000](figures/profiles/analysis_fit_bufkit_f000_plev.png)

### 4.9 Surface (screen-level) verification

The screen level (model 2 m T, Td, mixing ratio and 10 m wind) is verified here against the RAOB surface observation, separately from the sounding analysis, which starts at 100 m AGL and never uses these values. For GRIB interp, the 2 m/10 m dewpoint bias is -0.07 °C [-0.13, -0.00] at 24 h and -0.19 °C at 72 h; the 2 m/10 m temperature bias is -0.87 °C [-0.93, -0.82] at 24 h and -1.02 °C at 72 h; the 2 m/10 m wind speed bias is +0.32 m/s [+0.28, +0.35] at 24 h and +0.31 m/s at 72 h. The 24 h dewpoint bias by launch hour is 00Z +0.08, 12Z -0.10, 18Z -0.56 °C. Limiting the sample to model–station elevation differences of 50 m or less gives -0.05 °C (n=15342), so terrain mismatch is not a large part of it. The figures below compare the screen-level bias with the sounding bias in the lowest kilometre on the same soundings, which shows how much of a near-surface error is confined to the screen level. Truth is the launch-site surface ob at the RAOB time. 


![surface](figures/surface/surface_bias_vs_lead.png)

![surface](figures/surface/surface_by_hour.png)

![surface](figures/surface/surface_vs_aloft_grib.png)

![surface](figures/surface/surface_vs_aloft_bufkit.png)

![surface](figures/surface/surface_map_grib-interp.png)


## 5. Limitations

* **Short record.** The record runs from 2026-08-13 to 2026-12-21 (5 calendar months). One autumn cannot resolve a seasonal cycle, so month-to-month differences
  confound season with the RRFS's transition from parallel to production. The month results are descriptive.
* **12Z suspension and 18Z substitution.** The ratio of 12Z to 00Z soundings by month is 2026-08: 0.69, 2026-09: 0.69, 2026-10: 0.69, 2026-11: 1.01, 2026-12: 1.0. 18Z launches are mostly routine replacements for the
  suspended 12Z launches, not convective specials. Hour-class results therefore mix the time of day
  with station selection.
* **BUFKIT point offsets.** The BUFKIT column is the native-grid point nearest the site list location, not the
  RAOB. Median offset 1.8 km; 15 sites are more than 5 km away and 3 are 'poor' (>30 km). It is therefore a different estimate from the GRIB profile.
* **GRIB vertical resolution.** GRIB profiles come from isobaric levels every 25 hPa (≈ 250 m near the surface,
  ≈ 500 m+ aloft); the GRIB sounding begins at the lowest above-ground isobaric level, so the lowest one or two
  100 m levels are often missing for GRIB. The 100 m AGL grid interpolates between them, so thin inversions
  and moist or dry layers are smoothed in the GRIB estimate but not in the 1-s RAOB. This adds representativeness
  error, especially in the boundary layer.
* **Screen-level truth.** The surface analysis uses the RAOB launch-site surface ob, at two times a day and at the
  RAOB sites only. Station siting, the 2 m vs launch-site instrument heights and terrain mismatch (no lapse-rate
  correction) all enter it.
* **f000 is not independent.** RAOBs are assimilated.
* **Launch time and drift.** Model profiles are valid at the nominal hour, while balloons launch 30–60 min earlier
  and drift downstream. The median drift at 500 hPa is 7 km (90th percentile 16 km). The model column is fixed at the launch site.
* **Convective contamination.** RAOBs are screened for convection using in-sounding proxies only; there is no radar check.
* **Multiple testing.** Hundreds of levels are tested per profile. Isolated significant levels should not be
  interpreted; coherent layers that are significant by both tests carry the weight.

## 6. Conclusions

By analyzing thousands of observed/forecast sounding pairs, several notable biases in RRFS environmental forecasts have been identified, including a cool/dry bias
near the surface and a slight warm bias aloft. The direct consequence of these biases is reduced CAPE values, which were under-forecast in 85% of pre-convective 
forecast soundings. It was found that kinematic forecasts were generally good and only exhibited a slight low bias above 1 km. These results suggest that 
forecasters can have reasonably good confidence in the kinematic forecasts, but should use caution when analyzing the RRFS's pre-convective environments. 


## 7. References

* Hazardous Weather Testbed (HWT), 2025: Spring Forecasting Experiment 2025: Preliminary findings and results. A. Clark, I. Jirak, T. Galarneau, and Coauthors, NOAA Hazardous Weather Testbed, 72 pp., https://doi.org/10.25923/fye2-yk53.
* Hazardous Weather Testbed (HWT), 2026: The 2026 NOAA Hazardous Weather Testbed Spring Forecasting Experiment: Preliminary findings and results. A. Clark, I. Jirak, T. Galarneau, and Coauthors, NOAA Hazardous Weather Testbed, 73 pp., https://doi.org/10.25923/gy19-2j41.
* Laflin, J. M., 2013: Verification of RAP model soundings in preconvective environments. *J. Operational Meteor.*, **1** (6), 66–70, doi:10.15191/nwajom.2013.0106.
* MacDonald, L., and C. Nowotarski, 2023: Verification of Rapid Refresh and High-Resolution Rapid Refresh model variables in tornadic tropical cyclones. *Wea. Forecasting*, **38**, 655–675.
* NWS, 2026: Service Change Notices 26-48 (and amendments AAA–AAD) and 26-89.
* Potvin, C. K., and Coauthors, 2026: Storm-based verification and intercomparison of forecasts during May and June 2023 from the HRRR, RRFS, NSSL MPAS, and C-SHiELD models. *Wea. Forecasting*, **41** (1), 53–69, doi:10.1175/WAF-D-25-0019.1.
* Wigley, L., and R. Mosier, n.d.: Verification of sounding parameters from the RAP and RAP-based and RUC-based SFCOA products. OU/SPC Career Experience Program report.
* Data: University of Wyoming upper-air archive; NOAA RRFS on AWS Open Data (noaa-rrfs-ops-pds); Iowa Environmental Mesonet BUFKIT archive.
