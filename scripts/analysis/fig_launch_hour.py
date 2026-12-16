"""Bias and MAE by launch hour: 00Z vs 12Z vs 18Z (D-019).

Sounding-level layer-mean errors (work/layers/, written by reduce_pairs.py), QC-pass RAOBs, GRIB interp.

In this record 18Z is mostly a ROUTINE hour, not a special one: from August to October many sites (AMA, MAF, EPZ,
BOI, SHV, OTX, ...) launched at 00Z and ~17-18Z instead of 00Z and 12Z, and returned to 12Z in November (D-010).
So the 18Z sample = those sites, Aug-Oct; the 12Z sample = the other sites (Aug-Oct) plus every site (Nov-Dec).

Two samples:
  all      every QC-pass sounding at each hour (the 'hour' stratum of layer_stats, re-derived here).
  augoct   August-October only, when 18Z was routine: removes the season mismatch (18Z has no Nov-Dec soundings).
           12Z and 18Z still come from different stations (sites that kept 12Z vs sites that switched).

  figures/hour/hour_<bias|mae>_<all|augoct>_grib-interp.png  rows = layers, cols = variables, x = lead,
                                                              one line per launch hour (bias: 95% day-block CI)
  tables/launch_hour_stats.csv                                every hour x sample x lead x variable x layer
  tables/launch_hour_timing_check.csv  0.1-1 km T/Td bias by hour, BUFKIT nearest vs BUFKIT time-matched (D-405) on
                                       the same soundings. Balloons go up ~54 min before the nominal hour; the
                                       time-matched series blends the N-1 h and N h forecasts to the time the
                                       balloon passed each level. A bias that changes between the two series is a
                                       timing effect, not a model error (largest at 18Z: fast morning warming).
"""
from __future__ import annotations

import argparse
import glob
import numpy as np
import pandas as pd

from an_common import (CAT, GRIB_LEADS, LAYER_NAMES, MIN_DAYS_CI, TEXT2, VAR_LABEL, load_json, parse_args_common,
                       paths, setup_mpl, stamp)
from fig_derived import boot_ci

plt = setup_mpl()
SOURCE, POINT = "grib", "interp"
HOURS = ["00", "12", "18"]
HOUR_COLOR = {"00": CAT[0], "12": CAT[1], "18": CAT[2]}
SHOW_LAYERS = ["0.1-1km", "1-3km", "3-6km", "850hPa", "500hPa", "250hPa"]
SHOW_VARS = ["temp_c", "dwpt_c", "mixr_gkg", "wspd_ms"]
MIN_N = 30


def load_layers(work, meta):
    """Sounding-level layer means for SOURCE/POINT, decoded."""
    pl = [tuple(x) for x in meta["layer_pl"]]
    keep = {i: L for i, (s, p, L) in enumerate(pl) if s == SOURCE and p == POINT}
    var_all, hours = meta["var_all"], meta["hours"]
    vk = {var_all.index(v): v for v in SHOW_VARS}
    lk = {LAYER_NAMES.index(n): n for n in SHOW_LAYERS}
    parts = []
    for f in sorted((work / "layers").glob("*.parquet")):
        d = pd.read_parquet(f, columns=["wmo", "nt_min", "pl", "var", "layer", "err", "qc_pass", "hour"])
        d = d[d.qc_pass & d.pl.isin(list(keep)) & d["var"].isin(list(vk)) & d.layer.isin(list(lk))]
        parts.append(d)
    d = pd.concat(parts, ignore_index=True)
    d["lead_h"] = d.pl.map(keep).astype(int)
    d["variable"] = d["var"].map(vk)
    d["layer_name"] = d.layer.map(lk)
    d["hour"] = d.hour.map(dict(enumerate(hours)))
    d["time"] = pd.to_datetime(d.nt_min.astype("int64") * 60, unit="s", utc=True)
    d["day"] = d.time.dt.floor("D")
    return d[d.hour.isin(HOURS)].drop(columns=["pl", "var", "layer", "qc_pass", "nt_min"])


AUGOCT = ("2026-08", "2026-09", "2026-10")


def augoct(d):
    """Months when 18Z was a routine launch hour (D-010)."""
    return d[d.time.dt.strftime("%Y-%m").isin(AUGOCT)]


def timing_check(pairs_dir, leads=(6, 12, 24), variables=("temp_c", "dwpt_c")):
    """0.1-1 km layer mean error per sounding, BUFKIT nearest vs time-matched, by launch hour (all dates)."""
    import pyarrow.compute as pc
    import pyarrow.dataset as pds
    from scripts.common.model import canon_source
    parts = []
    for f in sorted(glob.glob(str(pairs_dir / "errors_agl" / "valid_date=*" / "part-0.parquet"))):
        t = pds.dataset(f).to_table(
            columns=["wmo", "nominal_time", "lead_h", "source", "variable", "level", "error", "hour_class"],
            filter=pc.field("variable").isin(list(variables)) & (pc.field("level") >= 100) & (pc.field("level") <= 1000) & pc.field("qc_pass")
            & pc.field("lead_h").isin(list(leads)) & pc.field("point").isin(["nearest"]))
        d = t.to_pandas()
        if len(d):
            for c in ("source", "variable", "hour_class"):
                d[c] = d[c].astype(str)
            d["source"] = canon_source(d["source"])
            parts.append(d.groupby(["wmo", "nominal_time", "lead_h", "source", "variable", "hour_class"])
                         .error.mean().reset_index())
    if not parts:
        return pd.DataFrame()
    m = pd.concat(parts, ignore_index=True)
    w = m.pivot_table(index=["wmo", "nominal_time", "lead_h", "variable", "hour_class"], columns="source",
                      values="error").dropna(subset=["bufkit", "bufkit_tm"]).reset_index()
    w = w[w.hour_class.isin(HOURS)]
    r = w.groupby(["variable", "hour_class", "lead_h"]).agg(
        n=("bufkit", "size"), bias_nearest=("bufkit", "mean"), bias_time_matched=("bufkit_tm", "mean")).reset_index()
    r["timing_effect"] = r.bias_nearest - r.bias_time_matched
    return r.rename(columns={"hour_class": "hour"})


def stats(d, sample):
    rows = []
    for (h, L, v, lay), g in d.groupby(["hour", "lead_h", "variable", "layer_name"]):
        e = g.err.to_numpy(float)
        e = e[np.isfinite(e)]
        n = len(e)
        if n == 0:
            continue
        lo, hi = boot_ci(e, g.day.to_numpy()[np.isfinite(g.err.to_numpy(float))]) if n >= MIN_N else (np.nan, np.nan)
        rows.append(dict(sample=sample, hour=h, lead_h=L, variable=v, layer_name=lay, n=n,
                         n_days=g.day.nunique(), n_stations=g.wmo.nunique(), bias=e.mean(), ci_lo=lo, ci_hi=hi,
                         mae=np.abs(e).mean(), rmse=np.sqrt((e ** 2).mean())))
    return pd.DataFrame(rows)


def hour_fig(st, sample, measure, meta, od):
    s0 = st[(st["sample"] == sample) & (st.n >= MIN_N)]
    if s0.empty:
        return None
    nr, nc = len(SHOW_LAYERS), len(SHOW_VARS)
    fig, axs = plt.subplots(nr, nc, figsize=(3.1 * nc, 1.85 * nr + 1.1), sharex=True, squeeze=False)
    for j, v in enumerate(SHOW_VARS):
        for i, lay in enumerate(SHOW_LAYERS):
            ax = axs[i, j]
            for k, h in enumerate(HOURS):
                r = s0[(s0.hour == h) & (s0.variable == v) & (s0.layer_name == lay)].sort_values("lead_h")
                if r.empty:
                    continue
                x = r.lead_h + (k - 1) * 0.9
                if measure == "bias":
                    ax.errorbar(x, r.bias, yerr=[r.bias - r.ci_lo, r.ci_hi - r.bias], color=HOUR_COLOR[h], lw=1.6,
                                marker="o", ms=3.5, capsize=2, label=f"{h}Z")
                else:
                    ax.plot(x, r.mae, color=HOUR_COLOR[h], lw=1.6, marker="o", ms=3.5, label=f"{h}Z")
            if measure == "bias":
                ax.axhline(0, color="#888888", lw=0.8)
            if i == 0:
                ax.set_title(f"{VAR_LABEL[v][0]} ({VAR_LABEL[v][1]})", fontsize=9)
            if j == 0:
                ax.set_ylabel(lay, fontsize=9)
            ax.tick_params(labelsize=7)
            ax.set_xticks(GRIB_LEADS)
    for ax in axs[-1]:
        ax.set_xlabel("Lead (h)")
    H = fig.get_figheight()
    fig.subplots_adjust(top=1 - 1.2 / H, bottom=0.45 / H, left=0.06, right=0.99, hspace=0.12, wspace=0.22)
    h, lab = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, loc="upper left", ncol=3, fontsize=8.5, frameon=False, bbox_to_anchor=(0.005, 1 - 0.6 / H))
    what = "Bias (model − obs; bars = 95% day-block CI)" if measure == "bias" else "MAE"
    smp = ("all QC-pass soundings at each hour (18Z: sites that moved their morning launch to 18Z, Aug-Oct)"
           if sample == "all" else "Aug-Oct only (18Z routine at the switched sites; 12Z = the other sites)")
    nn = s0.groupby("hour").n.max().to_dict()
    fig.text(0.01, 1 - 0.32 / H, f"{what} by launch hour, GRIB interp", fontsize=12, fontweight="bold", va="bottom")
    ns = s0.groupby("hour").n_stations.max().to_dict()
    fig.text(0.01, 1 - 0.55 / H, f"Layer means per sounding; {smp}. Max soundings (stations) per point: "
             + ", ".join(f"{h}Z {nn.get(h, 0)} ({ns.get(h, 0)})" for h in HOURS)
             + f". Points with n < {MIN_N} omitted.",
             fontsize=8, color=TEXT2, va="bottom")
    stamp(fig, meta, y=0.0)
    out = od / f"hour_{measure}_{sample}_{SOURCE}-{POINT}.png"
    fig.savefig(out); plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    parse_args_common(ap)
    a = ap.parse_args()
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    meta = load_json(P["work"] / "reduce_meta.json")
    od = P["fig"] / "hour"; od.mkdir(exist_ok=True)
    d = load_layers(P["work"], meta)
    st = pd.concat([stats(d, "all"), stats(augoct(d), "augoct")], ignore_index=True)
    st.to_csv(P["tab"] / "launch_hour_stats.csv", index=False)
    for f in od.glob("hour_*_matched_*.png"):
        f.unlink()
    made = [hour_fig(st, s, m, meta, od) for s in ("all", "augoct") for m in ("bias", "mae")]
    tc = timing_check(P["pairs"])
    om = pd.read_parquet(P["obs"] / "soundings_meta.parquet", columns=["nominal_hour", "launch_offset_min", "qc_pass"])
    off = om[om.qc_pass.astype(bool)].groupby("nominal_hour").launch_offset_min.median()
    if len(tc):
        tc["median_launch_offset_min"] = tc.hour.astype(int).map(off)
    tc.to_csv(P["tab"] / "launch_hour_timing_check.csv", index=False)
    print(f"[fig_launch_hour] {len(d)} layer rows, {len(st)} stats rows, {len([m for m in made if m])} figures")


if __name__ == "__main__":
    main()
