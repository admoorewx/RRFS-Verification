"""Surface (screen-level) verification, kept apart from the sounding analysis (D-022).

Model 2 m temperature, dew point and mixing ratio and 10 m wind against the RAOB surface observation (the first row
of the sounding: the launch-site surface ob), at the RAOB nominal time. The sounding error analysis starts at 100 m
AGL and never uses these values, so a screen-level problem (e.g. an RRFS 2 m dew-point bias) and an error aloft can
be told apart. The values come from the pairs index (sfc_model_* / sfc_obs_*, written by build_pairs since D-022).

Sample (as the derived-parameter analysis, D-507): QC-pass RAOBs (qc_pass includes qc_sfc_bad, the surface-ob
check), no suspect obs surface pressure (D-414), BUFKIT 'poor' map-quality sites dropped (D-011).
Estimates: GRIB bilinear interp and nearest corner, BUFKIT nearest point, BUFKIT time-matched (the surface value
is blended to the launch time, about 1 h before nominal, so it isolates the timing effect at the surface).
Wind direction errors only where the observed speed >= errors.wind_dir_min_speed_kt.
Subsets: all; by launch hour (00/12/18Z); |model - station elevation| <= 50 m (screen-level T and Td are sensitive
to terrain mismatch, and no lapse-rate correction is applied, D-401).

Outputs
  surface/surface_bias_vs_lead.png        bias (95% day-block CI) and MAE vs lead, T / Td / w / wind speed
  surface/surface_by_hour.png             bias vs lead by launch hour, GRIB interp and BUFKIT nearest
  surface/surface_vs_aloft_<src>.png      matched bias profile: screen level, then 100-1000 m AGL
  surface/surface_map_<src>-<pt>.png      per-station bias (T, Td, wind speed) at the featured leads
  tables/surface_stats.csv, surface_vs_aloft.csv, surface_station_stats.csv
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
import pyarrow.compute as pc
import pyarrow.dataset as pds
from scipy import stats

import fig_maps as FM
from an_common import (CAT, FEATURED_LEADS, GRIB_LEADS, LEAD_COLOR, POINT_LABEL, SOURCE_LABEL, TEXT2, VAR_LABEL,
                       diverging_cmap, load_json, parse_args_common, paths, project_path, stamp, titles)
from fig_derived import boot_ci
from scripts.common import thermo
from scripts.common.model import canon_source, source_names_on_disk

plt = FM.plt
VARS = ["temp_c", "dwpt_c", "mixr_gkg", "wspd_ms", "wdir_deg"]
SHOW = ["temp_c", "dwpt_c", "mixr_gkg", "wspd_ms"]
ESTIMATES = [("grib", "interp"), ("grib", "near1"), ("bufkit", "nearest"), ("bufkit_tm", "nearest")]
LINE = {("grib", "interp"): (CAT[1], "-"), ("grib", "near1"): (CAT[0], ":"), ("bufkit", "nearest"): (CAT[6], "-"),
        ("bufkit_tm", "nearest"): (CAT[6], "--")}
HOURS = ["00", "12", "18"]
DZ_OK_M = 50.0
ALOFT_TOP_M = 1000
MIN_N_MAP = 20


SHORT_LABEL = {("grib", "interp"): "GRIB bilinear interp", ("grib", "near1"): "GRIB nearest corner",
               ("bufkit", "nearest"): "BUFKIT point", ("bufkit_tm", "nearest"): "BUFKIT point, time-matched"}


def label(src, pt):
    return SHORT_LABEL.get((src, pt), f"{SOURCE_LABEL.get(src, src)} {POINT_LABEL.get(pt, pt)}")


# --------------------------------------------------------------------------- data
def load(P, cfg) -> pd.DataFrame:
    """One row per surface pair (sounding x estimate x lead) with model/obs/error of every VARS."""
    pi = pd.read_parquet(P["pairs"] / "pairs_index.parquet")
    if "sfc_model_t" not in pi.columns:
        raise SystemExit("pairs_index has no screen-level columns: re-run build_pairs (D-022)")
    for c in ("source", "point", "map_quality", "hour_class"):
        pi[c] = pi[c].astype(str)
    pi["source"] = canon_source(pi["source"])
    pi["point2"] = pi.point
    pi.loc[(pi.source == "grib") & pi.is_nearest.astype(bool) & pi.point.str.startswith("c"), "point2"] = "near1"
    pi = pi[[(s, p) in ESTIMATES for s, p in zip(pi.source, pi.point2)]]
    sel = pi.qc_pass.astype(bool) & ~pi.obs_psfc_suspect.fillna(False).astype(bool)
    sel &= ~(pi.source.str.startswith("bufkit") & (pi.map_quality == "poor"))          # D-011
    d = pi[sel].copy()
    d["nominal_time"] = pd.to_datetime(d.nominal_time, utc=True)
    d["day"] = (d.nominal_time - pd.Timestamp("1970-01-01", tz="UTC")).dt.days.astype("int64")
    d["dz_ok"] = d.dz_elev_m.abs() <= DZ_OK_M
    min_spd = cfg["errors"]["wind_dir_min_speed_kt"] * thermo.MS_PER_KT
    for who in ("model", "obs"):
        u, v = d[f"sfc_{who}_u"].to_numpy(float), d[f"sfc_{who}_v"].to_numpy(float)
        d[f"{who}_temp_c"] = d[f"sfc_{who}_t"]
        d[f"{who}_dwpt_c"] = d[f"sfc_{who}_td"]
        d[f"{who}_mixr_gkg"] = d[f"sfc_{who}_w"]
        d[f"{who}_wspd_ms"] = np.hypot(u, v)
        with np.errstate(invalid="ignore"):
            d[f"{who}_wdir_deg"] = np.where(np.hypot(u, v) > 0, (270.0 - np.degrees(np.arctan2(v, u))) % 360.0,
                                            np.nan)
    for v in VARS:
        if v == "wdir_deg":
            e = thermo.circ_diff(d.model_wdir_deg.to_numpy(float), d.obs_wdir_deg.to_numpy(float))
            d[f"err_{v}"] = np.where(d.obs_wspd_ms >= min_spd, e, np.nan)
        else:
            d[f"err_{v}"] = d[f"model_{v}"] - d[f"obs_{v}"]
    return d


def summarize(d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    subsets = [("all", None)] + [(f"hour_{h}", d.hour_class == h) for h in HOURS] + [("dz_le50m", d.dz_ok)]
    for sub, m in subsets:
        dd = d if m is None else d[m]
        for (src, pt, L), g in dd.groupby(["source", "point2", "lead_h"]):
            for v in VARS:
                e = g[f"err_{v}"].to_numpy(float)
                ok = np.isfinite(e)
                if ok.sum() == 0:
                    continue
                e, day = e[ok], g.day.to_numpy()[ok]
                lo, hi = boot_ci(e, day)
                rows.append(dict(subset=sub, source=src, point=pt, lead_h=int(L), variable=v, n=int(ok.sum()),
                                 n_days=len(np.unique(day)), bias=e.mean(), ci_lo=lo, ci_hi=hi,
                                 mae=np.abs(e).mean(), rmse=np.sqrt((e ** 2).mean()),
                                 obs_mean=g[f"obs_{v}"].to_numpy(float)[ok].mean(),
                                 model_mean=g[f"model_{v}"].to_numpy(float)[ok].mean()))
    return pd.DataFrame(rows)


def aloft_profiles(P, d: pd.DataFrame) -> pd.DataFrame:
    """Mean error per AGL level (100..ALOFT_TOP_M) on exactly the soundings/leads of the surface sample, plus the
    screen level as height 0. GRIB interp and BUFKIT nearest at the featured leads."""
    keys = ["wmo", "nominal_time", "lead_h", "source", "point"]
    want = d[d.point2.isin(["interp", "nearest"]) & d.source.isin(["grib", "bufkit"]) & d.lead_h.isin(FEATURED_LEADS)]
    want = want[keys].drop_duplicates()
    parts = []
    srcs = source_names_on_disk(["grib", "bufkit"])
    for f in sorted((P["pairs"] / "errors_agl").glob("valid_date=*/part-0.parquet")):
        t = pds.dataset(f).to_table(
            columns=keys + ["level", "variable", "error"],
            filter=pc.field("variable").isin(SHOW) & (pc.field("level") >= 100)
            & (pc.field("level") <= ALOFT_TOP_M) & pc.field("lead_h").isin(FEATURED_LEADS)
            & pc.field("point").isin(["interp", "nearest"]) & pc.field("source").isin(srcs)
            & (pc.field("estimate_type") == "model")).to_pandas()
        if t.empty:
            continue
        for c in ("source", "point", "variable"):
            t[c] = t[c].astype(str)
        t["source"] = canon_source(t["source"])
        t["nominal_time"] = pd.to_datetime(t.nominal_time, utc=True)
        t = t.merge(want, on=keys)
        parts.append(t.groupby(["source", "lead_h", "variable", "level"]).error.agg(["sum", "count"]))
    a = pd.concat(parts).groupby(level=[0, 1, 2, 3]).sum().reset_index()
    a["bias"] = a["sum"] / a["count"]
    a = a.rename(columns={"count": "n"}).drop(columns="sum")
    s = d.merge(want, on=keys)
    rows = []
    for (src, L), g in s.groupby(["source", "lead_h"]):
        for v in SHOW:
            e = g[f"err_{v}"].to_numpy(float)
            e = e[np.isfinite(e)]
            rows.append(dict(source=src, lead_h=L, variable=v, level=0, n=len(e), bias=e.mean() if len(e) else np.nan))
    return pd.concat([pd.DataFrame(rows), a], ignore_index=True).sort_values(["source", "variable", "lead_h", "level"])


def station_stats(d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    dd = d[d.lead_h.isin(FEATURED_LEADS) & d.point2.isin(["interp", "nearest"]) & d.source.isin(["grib", "bufkit"])]
    for (src, pt, L, wmo), g in dd.groupby(["source", "point2", "lead_h", "wmo"]):
        for v in ("temp_c", "dwpt_c", "mixr_gkg", "wspd_ms"):
            e = g[f"err_{v}"].to_numpy(float)
            e = e[np.isfinite(e)]
            if len(e) == 0:
                continue
            pw = stats.wilcoxon(e).pvalue if len(e) >= 10 and np.any(e != 0) else np.nan
            rows.append(dict(source=src, point=pt, lead_h=int(L), wmo=int(wmo), icao=g.icao.iloc[0], variable=v,
                             n=len(e), bias=e.mean(), mae=np.abs(e).mean(), p_wilcoxon=pw,
                             mean_dz_elev_m=g.dz_elev_m.mean()))
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- figures
def fig_bias_vs_lead(st, meta, od):
    s = st[st.subset == "all"]
    fig, axs = plt.subplots(2, len(SHOW), figsize=(3.3 * len(SHOW), 6.2), sharex=True)
    for j, v in enumerate(SHOW):
        name, unit = VAR_LABEL[v]
        for i, (src, pt) in enumerate(ESTIMATES):
            r = s[(s.source == src) & (s.point == pt) & (s.variable == v)].sort_values("lead_h")
            r = r[r.lead_h.isin(GRIB_LEADS)]       # same x positions for every source; no f000 (D-008)
            if r.empty:
                continue
            col, ls = LINE[(src, pt)]
            x = r.lead_h + (i - 1.5) * 0.5
            axs[0, j].errorbar(x, r.bias, yerr=[r.bias - r.ci_lo, r.ci_hi - r.bias], color=col, ls=ls, marker="o",
                               ms=3.5, capsize=2, lw=1.5, label=label(src, pt))
            axs[1, j].plot(r.lead_h, r.mae, color=col, ls=ls, marker="o", ms=3.5, lw=1.5)
        axs[0, j].axhline(0, color="#888888", lw=0.8)
        axs[0, j].set_title(f"{name} ({unit})")
        axs[1, j].set_xlabel("Lead (h)")
        axs[1, j].set_xticks(GRIB_LEADS)
        axs[1, j].tick_params(axis="x", labelsize=7)
    axs[0, 0].set_ylabel("Bias, model − obs")
    axs[1, 0].set_ylabel("MAE")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.04), fontsize=8)
    titles(fig, "Screen-level verification: model 2 m T/Td/w and 10 m wind vs the RAOB surface ob",
           "QC-pass RAOBs; bars = 95% day-block bootstrap CI. Time-matched BUFKIT is blended to the launch time.")
    stamp(fig, meta, y=-0.08)
    out = od / "surface_bias_vs_lead.png"
    fig.savefig(out); plt.close(fig)
    return out


def fig_by_hour(st, meta, od):
    srcs = [("grib", "interp"), ("bufkit", "nearest")]
    fig, axs = plt.subplots(len(srcs), len(SHOW), figsize=(3.3 * len(SHOW), 6.0), sharex=True, squeeze=False)
    for i, (src, pt) in enumerate(srcs):
        for j, v in enumerate(SHOW):
            ax = axs[i, j]
            for k, h in enumerate(HOURS):
                r = st[(st.subset == f"hour_{h}") & (st.source == src) & (st.point == pt) & (st.variable == v)]
                r = r[r.lead_h.isin(GRIB_LEADS)].sort_values("lead_h")
                if r.empty:
                    continue
                ax.errorbar(r.lead_h + (k - 1) * 0.6, r.bias, yerr=[r.bias - r.ci_lo, r.ci_hi - r.bias],
                            color=CAT[k], marker="o", ms=3.5, capsize=2, lw=1.5, label=f"{h}Z")
            ax.axhline(0, color="#888888", lw=0.8)
            if i == 0:
                ax.set_title(f"{VAR_LABEL[v][0]} bias ({VAR_LABEL[v][1]})")
            if j == 0:
                ax.set_ylabel(label(src, pt))
            ax.set_xticks(GRIB_LEADS); ax.tick_params(axis="x", labelsize=7)
        axs[-1, 0].set_xlabel("Lead (h)")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, bbox_to_anchor=(0.5, -0.03))
    titles(fig, "Screen-level bias by launch hour",
           "00Z ≈ early evening, 12Z ≈ early morning, 18Z ≈ midday over CONUS. QC-pass RAOBs; 95% day-block CI.")
    stamp(fig, meta, y=-0.07)
    out = od / "surface_by_hour.png"
    fig.savefig(out); plt.close(fig)
    return out


def fig_vs_aloft(prof, meta, od, src):
    p = prof[prof.source == src]
    if p.empty:
        return None
    fig, axs = plt.subplots(1, len(SHOW), figsize=(3.2 * len(SHOW), 4.4), sharey=True)
    for j, v in enumerate(SHOW):
        ax = axs[j]
        for L in FEATURED_LEADS:
            r = p[(p.variable == v) & (p.lead_h == L)].sort_values("level")
            if r.empty:
                continue
            a = r[r.level > 0]
            ax.plot(a.bias, a.level / 1000, color=LEAD_COLOR.get(L, "#888888"), lw=1.6, label=f"{L} h")
            s = r[r.level == 0]
            ax.plot(s.bias, s.level, marker="s", ms=7, color=LEAD_COLOR.get(L, "#888888"), ls="none")
        ax.axvline(0, color="#888888", lw=0.8)
        ax.axhline(0.05, color="#bbbbbb", lw=0.6, ls=":")
        ax.set_title(f"{VAR_LABEL[v][0]} ({VAR_LABEL[v][1]})")
        ax.set_xlabel("Bias, model − obs")
    axs[0].set_ylabel("Height AGL (km); square = screen level")
    axs[0].set_ylim(-0.03, ALOFT_TOP_M / 1000 + 0.02)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=len(FEATURED_LEADS), bbox_to_anchor=(0.5, -0.06))
    pt = "interp" if src == "grib" else "nearest"
    titles(fig, f"Screen level vs the lowest kilometre: {label(src, pt)}",
           "Same soundings and leads in both: squares = 2 m / 10 m vs the RAOB surface ob (surface analysis); "
           "lines = sounding analysis, 100-1000 m AGL.")
    stamp(fig, meta, y=-0.12)
    out = od / f"surface_vs_aloft_{src}.png"
    fig.savefig(out); plt.close(fig)
    return out


def fig_map(sst, stations, src, pt, meta, od):
    d0 = sst[(sst.source == src) & (sst.point == pt)].merge(stations[["wmo", "lat", "lon"]], on="wmo")
    vars_ = ["temp_c", "dwpt_c", "wspd_ms"]
    leads = [L for L in FEATURED_LEADS if (d0.lead_h == L).any()]
    if d0.empty or not leads:
        return None
    Pj, PC = FM.proj()
    cmap = diverging_cmap()
    fig, axs = plt.subplots(len(vars_), len(leads), figsize=(3.2 * len(leads) + 0.8, 2.3 * len(vars_)),
                            subplot_kw={"projection": Pj}, squeeze=False)
    nref = d0.n.max()
    for i, v in enumerate(vars_):
        dv = d0[d0.variable == v]
        big = dv[dv.n >= MIN_N_MAP]
        vmax = float(np.nanpercentile(np.abs(big.bias), 95)) if len(big) else 1.0
        vmax = max(round(vmax, 1), 0.1)
        sc = None
        for j, L in enumerate(leads):
            ax = axs[i, j]
            FM.basemap(ax)
            d = dv[dv.lead_h == L]
            small, ok = d[d.n < MIN_N_MAP], d[d.n >= MIN_N_MAP]
            ax.scatter(small.lon, small.lat, marker="x", s=22, c="#888888", lw=1.0, transform=PC, zorder=4)
            sig = (ok.p_wilcoxon < 0.05).to_numpy()
            sc = ax.scatter(ok.lon, ok.lat, c=ok.bias, s=FM.size_of(ok.n, nref), cmap=cmap, vmin=-vmax, vmax=vmax,
                            edgecolors=np.where(sig, "#191919", "#ffffff"), linewidths=np.where(sig, 0.9, 0.4),
                            transform=PC, zorder=3)
            if i == 0:
                ax.set_title(f"{L} h", fontsize=10)
            if j == 0:
                ax.text(-0.04, 0.5, f"{VAR_LABEL[v][0]}", transform=ax.transAxes, rotation=90, va="center",
                        ha="right", fontsize=9)
        if sc is not None:
            cb = fig.colorbar(sc, ax=list(axs[i, :]), orientation="vertical", fraction=0.015, pad=0.01,
                              extend="both")
            cb.set_label(f"bias ({VAR_LABEL[v][1]})", fontsize=8)
    fig.text(0.01, 0.975, f"Screen-level bias by station: {label(src, pt)}", fontsize=12, fontweight="bold",
             va="bottom")
    fig.text(0.01, 0.955, f"Model 2 m T/Td and 10 m wind minus the RAOB surface ob. Symbol area ~ n (max {int(nref)}); "
             f"black ring: Wilcoxon p<0.05; grey ×: n<{MIN_N_MAP}.", fontsize=8, color=TEXT2, va="bottom")
    stamp(fig, meta, y=0.0)
    out = od / f"surface_map_{src}-{pt}.png"
    fig.savefig(out); plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    parse_args_common(ap)
    a = ap.parse_args()
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    meta = load_json(P["work"] / "reduce_meta.json")
    od = P["fig"] / "surface"
    od.mkdir(exist_ok=True)
    d = load(P, cfg)
    st = summarize(d)
    st.to_csv(P["tab"] / "surface_stats.csv", index=False)
    prof = aloft_profiles(P, d)
    prof.to_csv(P["tab"] / "surface_vs_aloft.csv", index=False)
    sst = station_stats(d)
    sst.to_csv(P["tab"] / "surface_station_stats.csv", index=False)
    stations = pd.read_csv(project_path(cfg["stations_file"]))
    made = [fig_bias_vs_lead(st, meta, od), fig_by_hour(st, meta, od)]
    made += [fig_vs_aloft(prof, meta, od, s) for s in ("grib", "bufkit")]
    made += [fig_map(sst, stations, s, p, meta, od) for s, p in (("grib", "interp"), ("bufkit", "nearest"))]
    print(f"[fig_surface] {len(d)} surface pairs; {len(st)} stat rows; {len([m for m in made if m])} figures")


if __name__ == "__main__":
    main()
