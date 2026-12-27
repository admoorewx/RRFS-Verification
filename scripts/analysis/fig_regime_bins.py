"""Bias as a function of the environment itself (D-015): errors binned by the value of a physical parameter.

Five analyses, each for GRIB interp and BUFKIT nearest at leads 12/24/48/72 h:
  sfc_temp   0.1-1 km layer-mean bias of T, Td, w and wind speed vs surface (screen-level) temperature,
             -10 to 30 °C in 5 °C bins
  mixr_01    0-1 km mixing-ratio bias vs 0-1 km mean mixing ratio, 4 to 16 g/kg in 2 g/kg bins
  wspd_5_10  5-10 km mean wind-speed bias vs 5-10 km mean wind speed, 0 to 60 m/s in 5 m/s bins
  mlcape     ML/MU CAPE bias vs MLCAPE (no SBCAPE, D-022), 0 to 4000 J/kg in 500 J/kg bins
  rh_02      0.1-2 km dewpoint and mixing-ratio bias vs 0.1-2 km mean RH, bins 0-20, 20-40, 40-60, 60-80, 80-100 %
             (D-024). RH is computed per 100 m level from T and Td (over liquid water, Bolton 1980), then averaged;
             RH above 100 % counts as 100 %. Bin edges belong to the lower bin (20 % is in 0-20).
Values outside the range go into open-ended end bins (e.g. "< -10", ">= 30"); empty bins are dropped.

Every analysis is binned twice: on the OBSERVED value and on the FORECAST value of the binning parameter. Binning
on the same quantity whose error is measured biases the result by itself (regression to the mean: obs-binned
errors slope negative with the bin value, forecast-binned errors slope positive; D-014). A dependence that shows
in both is a property of the model; one that flips sign between them is mostly the selection.

Sample: QC-pass RAOBs; BUFKIT 'poor' map-quality sites dropped (D-011). Layer means need >= LAYER_MIN_FRAC of the
layer's 100 m levels (D-505); 0.1-1 km = 100..1000 m (10 levels; no screen level, D-022), 5-10 km = 5000..10000 m (51 levels). Layer-mean
error = mean(model) - mean(obs) over the same levels. CAPE comes from derived.parquet with the fig_derived sample
(also drops obs_psfc_suspect, D-507). Bins with n < MIN_N_BIN are not drawn (they stay in the table).

  work/regime_soundings.parquet               one row per sounding x source/point/lead (obs, forecast, error)
  tables/regime_bin_stats.csv                 n, n_days, bias [95% day-block CI], MAE, Wilcoxon p per bin
  figures/regime/regime_<analysis>_<source>-<point>.png
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats

from an_common import (FEATURED_LEADS, LAYER_MIN_FRAC, LEAD_COLOR, POINT_LABEL, SOURCE_LABEL, TEXT2, load_json,
                       parse_args_common, paths, setup_mpl, stamp, titles)
import fig_derived
from scripts.common.model import canon_source, source_names_on_disk

plt = setup_mpl()
SOURCES = [("grib", "interp"), ("bufkit", "nearest")]
VARS_01 = ["temp_c", "dwpt_c", "mixr_gkg", "wspd_ms"]
# name: (lo, hi m AGL incl., vars); "01" is 0.1-1 km since D-022 (the screen level is in the surface analysis)
LAYERS_R = {"01": (100, 1000, VARS_01), "02": (100, 2000, ["dwpt_c", "mixr_gkg"]), "510": (5000, 10000, ["wspd_ms"])}
RH_LAYER = (100, 2000)            # D-024: layer of the mean-RH binning variable (no screen level, D-022)
MIN_N_BIN = 30
LABEL = {"temp_c": ("Temperature", "°C"), "dwpt_c": ("Dewpoint", "°C"), "mixr_gkg": ("Mixing ratio", "g/kg"),
         "wspd_ms": ("Wind speed", "m/s"), "sbcape": ("SBCAPE", "J/kg"), "mlcape": ("MLCAPE", "J/kg"),
         "mucape": ("MUCAPE", "J/kg"), "rh": ("RH", "%")}

# name: (binning column, edges, [error columns], x-axis label, title[, options])
# options: right = bins closed on the right (edge value in the lower bin); clip = (lo, hi) applied to the binning
# value; labels = one label per bin index 0..len(edges) (only bins that can occur need a meaningful label)
ANALYSES = {
    "sfc_temp": ("sfc_temp_c", np.arange(-10, 31, 5), [f"l01_{v}" for v in VARS_01],
                 "Surface temperature (°C)", "0.1-1 km layer bias vs surface temperature"),
    "mixr_01": ("l01_mixr_gkg", np.arange(4, 17, 2), ["l01_mixr_gkg"],
                "0.1-1 km mean mixing ratio (g/kg)", "0.1-1 km mixing-ratio bias vs 0.1-1 km mixing ratio"),
    "wspd_5_10": ("l510_wspd_ms", np.arange(0, 61, 5), ["l510_wspd_ms"],
                  "5-10 km mean wind speed (m/s)", "5-10 km wind-speed bias vs 5-10 km wind speed"),
    "mlcape": ("mlcape", np.arange(0, 4001, 500), ["mlcape", "mucape"],
               "MLCAPE (J/kg)", "CAPE bias vs MLCAPE"),
    "rh_02": ("l02_rh", np.array([20, 40, 60, 80]), ["l02_dwpt_c", "l02_mixr_gkg"],
              "0.1-2 km mean relative humidity (%)", "0.1-2 km moisture bias vs 0.1-2 km mean RH",
              dict(right=True, clip=(0, 100), labels=["0–20", "20–40", "40–60", "60–80", "80–100"])),
}


def es_hpa(t_c):
    """Saturation vapour pressure over liquid water (Bolton 1980), hPa."""
    return 6.112 * np.exp(17.67 * t_c / (t_c + 243.5))


def layer_rh(t, keys):
    """Mean RH (%) over RH_LAYER per sounding x source/point/lead, obs and forecast, from per-level T and Td."""
    lo, hi = RH_LAYER
    nlev = (hi - lo) // 100 + 1
    x = t[t.variable.isin(["temp_c", "dwpt_c"]) & (t.level >= lo) & (t.level <= hi)]
    w = x.pivot_table(index=keys + ["level"], columns="variable", values=["obs", "model"], aggfunc="first")
    out = {}
    for a, pre in (("obs", "obs"), ("model", "fc")):
        if (a, "temp_c") not in w or (a, "dwpt_c") not in w:
            return pd.DataFrame()
        out[pre] = 100 * es_hpa(w[(a, "dwpt_c")]) / es_hpa(w[(a, "temp_c")])
    r = pd.DataFrame(out)
    g = r.groupby(level=keys)
    m = g.mean()
    for c in m.columns:                      # each side needs >= half of the layer's levels with both T and Td
        m.loc[g[c].count() < LAYER_MIN_FRAC * nlev, c] = np.nan
    m.columns = [f"{c}_l02_rh" for c in m.columns]
    m["err_l02_rh"] = m.fc_l02_rh - m.obs_l02_rh
    return m


# --------------------------------------------------------------------------- per-sounding table
def sounding_table(P, max_dates=None):
    """One row per sounding x source/point/lead: obs_/fc_/err_ of the surface T and the layer means."""
    cols = ["wmo", "nominal_time", "lead_h", "source", "point", "level", "variable", "model", "obs", "error",
            "qc_pass", "map_quality"]
    filt = [("lead_h", "in", FEATURED_LEADS), ("source", "in", source_names_on_disk([s for s, _ in SOURCES])),
            ("point", "in", [p for _, p in SOURCES]), ("variable", "in", VARS_01)]
    keys = ["wmo", "nominal_time", "source", "point", "lead_h"]
    out = []
    for d in sorted((P["pairs"] / "errors_agl").glob("valid_date=*"))[:max_dates]:
        for f in sorted(d.glob("*.parquet")):
            t = pq.read_table(f, columns=cols, filters=filt).to_pandas()
            for c in ("source", "point", "variable", "map_quality"):
                t[c] = t[c].astype(str)
            t["source"] = canon_source(t["source"])          # legacy IDs (D-016)
            t = t[t.qc_pass & ~(t.source.str.startswith("bufkit") & (t.map_quality == "poor"))]   # D-011
            t = t[[(s, p) in SOURCES for s, p in zip(t.source, t.point)]]
            parts = []
            for lname, (lo, hi, vs) in LAYERS_R.items():
                nlev = (hi - lo) // 100 + 1
                g = t[t.variable.isin(vs) & (t.level >= lo) & (t.level <= hi)].groupby(keys + ["variable"])
                m = g[["obs", "model", "error"]].mean()
                m = m[g.size() >= LAYER_MIN_FRAC * nlev].unstack("variable")
                m.columns = [f"{ {'obs': 'obs', 'model': 'fc', 'error': 'err'}[a]}_l{lname}_{v}" for a, v in m.columns]
                parts.append(m)
            parts.append(layer_rh(t, keys))
            out.append(pd.concat(parts, axis=1).reset_index())
    s = pd.concat(out, ignore_index=True)
    # screen-level temperature (binning variable) from the pairs index (D-022: no level-0 error rows)
    pi = pd.read_parquet(P["pairs"] / "pairs_index.parquet", columns=keys + ["sfc_obs_t", "sfc_model_t"])
    for c in ("source", "point"):
        pi[c] = pi[c].astype(str)
    pi["source"] = canon_source(pi["source"])
    pi["nominal_time"] = pd.to_datetime(pi.nominal_time, utc=True)
    s["nominal_time"] = pd.to_datetime(s.nominal_time, utc=True)
    pi = pi.rename(columns={"sfc_obs_t": "obs_sfc_temp_c", "sfc_model_t": "fc_sfc_temp_c"})
    pi["err_sfc_temp_c"] = pi.fc_sfc_temp_c - pi.obs_sfc_temp_c
    s = s.merge(pi.drop_duplicates(keys), on=keys, how="left")
    s["day"] = pd.to_datetime(s.nominal_time, utc=True).dt.floor("D")
    return s


def cape_table(P, cfg):
    d = fig_derived.load(P, cfg)
    keep = np.array([(s, p) in SOURCES for s, p in zip(d.source.astype(str), d.point2)], bool)
    d = d[keep & d.lead_h.isin(FEATURED_LEADS).to_numpy()]
    s = pd.DataFrame({"wmo": d.wmo, "nominal_time": d.nominal_time, "source": d.source.astype(str),
                      "point": d.point2, "lead_h": d.lead_h, "day": d.day})
    for p in ("mlcape", "mucape"):
        s[f"obs_{p}"], s[f"fc_{p}"], s[f"err_{p}"] = d[f"obs_{p}"].values, d[p].values, d[f"d_{p}"].values
    return s


# --------------------------------------------------------------------------- binned statistics
def bin_labels(edges):
    labs = [f"< {edges[0]:g}"] + [f"{a:g}–{b:g}" for a, b in zip(edges[:-1], edges[1:])] + [f"≥ {edges[-1]:g}"]
    return labs


def bin_stats(tab, name):
    bcol, edges, targets, _, _, *opt = ANALYSES[name]
    opt = opt[0] if opt else {}
    labs = opt.get("labels") or bin_labels(edges)
    rows = []
    for (src, pt, L), g in tab.groupby(["source", "point", "lead_h"]):
        for on, pre in (("obs", "obs_"), ("fcst", "fc_")):
            x = g[pre + bcol].to_numpy(float)
            if "clip" in opt:
                x = np.clip(x, *opt["clip"])
            b = np.digitize(x, edges, right=opt.get("right", False))   # 0 = below edges[0], len(edges) = above edges[-1]
            for tgt in targets:
                e_all = g["err_" + tgt].to_numpy(float)
                ok = np.isfinite(x) & np.isfinite(e_all)
                for k in np.unique(b[ok]):
                    m = ok & (b == k)
                    e = e_all[m]; n = len(e)
                    lo, hi = fig_derived.boot_ci(e, g.day.to_numpy()[m]) if n >= 5 else (np.nan, np.nan)
                    try:
                        pw = stats.wilcoxon(e).pvalue if n >= 10 and np.any(e != 0) else np.nan
                    except ValueError:
                        pw = np.nan
                    rows.append(dict(analysis=name, source=src, point=pt, lead_h=L, binned_on=on, bin_var=bcol,
                                     bin=int(k), bin_label=labs[k], bin_mean=x[m].mean(), variable=tgt, n=n,
                                     n_days=g.day[m].nunique(), bias=e.mean(), ci_lo=lo, ci_hi=hi,
                                     mae=np.abs(e).mean(), p_wilcoxon=pw))
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- figures
def regime_fig(st, name, src, pt, meta, od):
    bcol, edges, targets, xlab, title, *opt = ANALYSES[name]
    s = st[(st.analysis == name) & (st.source == src) & (st.point == pt)]
    if s.empty:
        return None
    present = sorted(s.bin.unique())
    xpos = {k: i for i, k in enumerate(present)}
    labs = (opt[0].get("labels") if opt else None) or bin_labels(edges)
    nr = len(targets)
    fig, axs = plt.subplots(nr + 1, 2, figsize=(11, 2.4 * nr + 1.9), sharex=True, squeeze=False,
                            gridspec_kw={"height_ratios": [1] * nr + [0.45]})
    for j, on in enumerate(("obs", "fcst")):
        for i, tgt in enumerate(targets):
            ax = axs[i, j]
            var = tgt.split("_", 1)[1] if tgt.startswith("l") else tgt
            for li, L in enumerate(FEATURED_LEADS):
                r = s[(s.binned_on == on) & (s.variable == tgt) & (s.lead_h == L) & (s.n >= MIN_N_BIN)]
                r = r.sort_values("bin")
                if r.empty:
                    continue
                x = np.array([xpos[k] for k in r.bin]) + (li - 1.5) * 0.09
                ax.errorbar(x, r.bias, yerr=[r.bias - r.ci_lo, r.ci_hi - r.bias], marker="o", ms=3.5, capsize=1.5,
                            lw=1.4, elinewidth=0.9, color=LEAD_COLOR[L], label=f"{L} h")
            ax.axhline(0, color="#888888", lw=0.8)
            name_, unit = LABEL[var]
            ax.set_ylabel(f"{name_} bias ({unit})", fontsize=8)
            if i == 0:
                ax.set_title("Binned on the observed (RAOB) value" if on == "obs" else
                             "Binned on the forecast value", fontsize=9)
        axn = axs[nr, j]
        r = s[(s.binned_on == on) & (s.variable == targets[0]) & (s.lead_h == 24)].sort_values("bin")
        axn.bar([xpos[k] for k in r.bin], r.n, width=0.6, color="#bdbdbd")
        axn.set_yscale("log")
        axn.set_ylabel("n (24 h, log)", fontsize=8)
        axn.set_xticks(range(len(present)))
        axn.set_xticklabels([labs[k] for k in present], rotation=45, ha="right", fontsize=7)
        axn.set_xlabel(xlab)
    for i in range(nr):            # same y-scale in both columns so obs- and forecast-binned compare directly
        lo = min(axs[i, 0].get_ylim()[0], axs[i, 1].get_ylim()[0])
        hi = max(axs[i, 0].get_ylim()[1], axs[i, 1].get_ylim()[1])
        axs[i, 0].set_ylim(lo, hi); axs[i, 1].set_ylim(lo, hi)
    h, l = axs[0, 0].get_legend_handles_labels()
    H = fig.get_figheight()
    fig.subplots_adjust(top=1 - 0.4 / H, bottom=1.25 / H, hspace=0.12, wspace=0.22)
    fig.legend(h, l, loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.0))
    titles(fig, f"{title}: {SOURCE_LABEL.get(src, src)} {POINT_LABEL.get(pt, pt)} (model − obs)",
           f"Left: binned on the RAOB, right: on the forecast. Selection alone tilts obs-binned errors down and "
           f"forecast-binned errors up with the bin value (regression to the mean). Bars = 95% day-block CI; "
           f"bins with n < {MIN_N_BIN} hidden.")
    stamp(fig, meta, y=-0.2 / H)
    out = od / f"regime_{name}_{src}-{pt}.png"
    fig.savefig(out); plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parse_args_common(ap)
    ap.add_argument("--max-dates", type=int, default=None, help="first N valid dates only (quick previews)")
    a = ap.parse_args()
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    meta = load_json(P["work"] / "reduce_meta.json")
    od = P["fig"] / "regime"; od.mkdir(exist_ok=True)
    snd = sounding_table(P, a.max_dates)
    snd.to_parquet(P["work"] / "regime_soundings.parquet", index=False)
    cape = cape_table(P, cfg)
    st = pd.concat([bin_stats(snd, n) for n in ("sfc_temp", "mixr_01", "wspd_5_10", "rh_02")] + [bin_stats(cape, "mlcape")],
                   ignore_index=True)
    st.to_csv(P["tab"] / "regime_bin_stats.csv", index=False, float_format="%.4g")
    made = [regime_fig(st, n, s, p, meta, od) for n in ANALYSES for s, p in SOURCES]
    print(f"[fig_regime_bins] {len(snd)} sounding rows, {len(st)} bin rows, {len([m for m in made if m])} figures")


if __name__ == "__main__":
    main()
