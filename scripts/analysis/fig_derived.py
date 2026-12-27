"""Derived sounding parameters (deliverable 5), Laflin (2013) style.

Input: <pairs_dir>/derived.parquet (one row per profile; d_<param> = model - obs, D-408/409/412).
Sample: QC-pass RAOBs with obs_psfc_suspect == False (D-414 recommendation; D-507).
Subsets (D-014): all, plus convective-environment subsets at the config threshold T (pairs.regimes.preconv_mlcape,
500 J/kg; Laflin 2013 / D-411), each selected on a different CAPE:
  obs_mlcape_ge500   observed MLCAPE >= T  (= the D-411 'preconv' regime; the Laflin comparison)
  fcst_mlcape_ge500  forecast MLCAPE >= T
  obs_mucape_ge500   observed MUCAPE >= T  (includes elevated-instability environments)
  fcst_mucape_ge500  forecast MUCAPE >= T
  any_mlcape_ge500   observed OR forecast MLCAPE >= T  (less one-sided selection)
  any_mucape_ge500   observed OR forecast MUCAPE >= T
Selecting on the obs pushes the CAPE bias negative by itself and selecting on the forecast pushes it positive
(regression to the mean), so read obs- and forecast-conditioned results together. BUFKIT also gets a
<subset>_no_fair_sites copy of each (D-011).

  tables/derived_stats.csv            n, mean obs / fcst, bias [95% day-block CI], median, MAE, RMSE, r,
                                      Wilcoxon p, % under-forecast  by source/point/lead/subset/parameter
  figures/derived/scatter_<src>-<pt>_L<lead>.png   forecast vs observed (obs MLCAPE >= T highlighted)
  figures/derived/bias_vs_lead_<subset>.png        bias (95% CI) vs lead for the key parameters, all vs <subset>
(load() and boot_ci() are also used by fig_regime_bins.py.)
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
from scipy import stats

from an_common import (MIN_DAYS_CI, CAT, FEATURED_LEADS, GRIB_LEADS, POINT_LABEL, SOURCE_LABEL, TEXT2, load_json,
                       parse_args_common, paths, setup_mpl, stamp, titles,
                       CAPE_SUBSET_DEFS, cape_subsets, cape_thr)
from scripts.common.model import canon_source

plt = setup_mpl()
PARAMS = {  # name: (label, unit)
    # SBCAPE/SBCIN left out (D-022): their parcel is the screen level, which the surface analysis covers
    "mlcape": ("MLCAPE", "J/kg"), "mucape": ("MUCAPE (parcels from 100 m)", "J/kg"),
    "mlcin": ("MLCIN", "J/kg"), "mucin": ("MUCIN", "J/kg"),
    "sb_lcl_agl_m": ("SB LCL", "m AGL"), "lr_0_3km_ckm": ("0-3 km lapse rate", "°C/km"),
    "lr_700_500_ckm": ("700-500 hPa lapse rate", "°C/km"), "pw_mm": ("PW (sfc-300 hPa)", "mm"),
    "shear_0_1km_ms": ("0-1 km shear", "m/s"), "shear_0_6km_ms": ("0-6 km shear", "m/s"),
    "srh_0_1km_m2s2": ("0-1 km SRH", "m²/s²"), "srh_0_3km_m2s2": ("0-3 km SRH", "m²/s²"),
    "fzl_agl_m": ("Freezing level", "m AGL"),
}
SCATTER = ["srh_0_3km_m2s2", "mlcape", "mucape", "mlcin", "pw_mm", "sb_lcl_agl_m", "lr_700_500_ckm", "shear_0_6km_ms",
           "srh_0_1km_m2s2"]
SELECTION_NOTE = {
    "obs": "Selected on the RAOB: this alone pushes the CAPE bias negative (regression to the mean).",
    "fcst": "Selected on the forecast: this alone pushes the CAPE bias positive (regression to the mean); "
            "membership changes with lead.",
    "any": "Selected on the RAOB or the forecast: the least one-sided of the three selections.",
}



def load(P, cfg):
    d = pd.read_parquet(P["pairs"] / "derived.parquet")
    d["source"] = canon_source(d["source"])          # legacy IDs from dates paired before D-016
    d = d[d.source != "raob"].copy()
    d["point"] = d.point.astype(str)
    d.loc[(d.source == "grib") & d.is_nearest.astype(bool) & d.point.str.startswith("c"), "point2"] = "near1"
    d["point2"] = d["point2"].fillna(d.point)
    d = d[d.point2.isin(["near1", "interp", "nearest"])]
    d["lead_h"] = d.lead_h.astype(int)
    for p in PARAMS:
        d[f"obs_{p}"] = d[p] - d[f"d_{p}"]
    thr = cape_thr(cfg)
    for p, who in CAPE_SUBSET_DEFS:          # NaN CAPE compares False, so it falls outside every subset
        o, f = d[f"obs_{p}"] >= thr, d[p] >= thr
        d[f"sub_{who}_{p}_ge{thr:g}"] = {"obs": o, "fcst": f, "any": o | f}[who]
    d["preconv"] = d[f"sub_obs_mlcape_ge{thr:g}"]
    d["day"] = pd.to_datetime(d.nominal_time, utc=True).dt.floor("D")
    sel = d.qc_pass.astype(bool) & ~d.obs_psfc_suspect.fillna(False).astype(bool)
    mq = d.map_quality.astype(str)
    sel &= ~(d.source.astype(str).str.startswith("bufkit") & (mq == "poor"))     # D-011
    d["fair_map"] = d.source.astype(str).str.startswith("bufkit") & (mq == "fair")
    return d[sel]


def boot_ci(e, day, B=1000, seed=3):
    u, inv = np.unique(day, return_inverse=True)
    if len(u) < MIN_DAYS_CI:
        return np.nan, np.nan
    s = np.bincount(inv, e); n = np.bincount(inv).astype(float)
    idx = np.random.default_rng(seed).integers(0, len(u), (B, len(u)))
    m = s[idx].sum(1) / n[idx].sum(1)
    return tuple(np.percentile(m, [2.5, 97.5]))


def stats_table(d, thr):
    rows = []
    keys = [k for k, _, _ in cape_subsets(thr)]
    for (src, pt, L), g0 in d.groupby(["source", "point2", "lead_h"]):
        subsets = [("all", g0)] + [(k, g0[g0[f"sub_{k}"]]) for k in keys]
        if src.startswith("bufkit"):          # D-011 sensitivity: without the 'fair' (10-30 km) BUFKIT sites
            subsets += [(f"{k}_no_fair_sites", g[~g.fair_map]) for k, g in list(subsets)]
        for sub, g in subsets:
            for p in PARAMS:
                ok = np.isfinite(g[p]) & np.isfinite(g[f"obs_{p}"])
                gg = g[ok]
                n = len(gg)
                if n < 5:
                    continue
                e = gg[f"d_{p}"].to_numpy(float)
                lo, hi = boot_ci(e, gg.day.to_numpy())
                try:
                    pw = stats.wilcoxon(e).pvalue if n >= 10 and np.any(e != 0) else np.nan
                except ValueError:
                    pw = np.nan
                r = np.corrcoef(gg[p], gg[f"obs_{p}"])[0, 1] if n > 2 else np.nan
                rows.append(dict(source=src, point=pt, lead_h=L, subset=sub, param=p, n=n,
                                 n_days=gg.day.nunique(), mean_obs=gg[f"obs_{p}"].mean(), mean_fcst=gg[p].mean(),
                                 bias=e.mean(), ci_lo=lo, ci_hi=hi, median_err=np.median(e),
                                 mae=np.abs(e).mean(), rmse=np.sqrt((e ** 2).mean()), r=r, p_wilcoxon=pw,
                                 pct_under=100 * (e < 0).mean(), pct_bias_rel=100 * e.mean() /
                                 gg[f"obs_{p}"].mean() if gg[f"obs_{p}"].mean() else np.nan))
    return pd.DataFrame(rows)


def scatter_fig(d, st, src, pt, L, meta, od, thr):
    g = d[(d.source == src) & (d.point2 == pt) & (d.lead_h == L)]
    if len(g) < 5:
        return None
    fig, axs = plt.subplots(3, 3, figsize=(10.5, 10.5))
    for ax, p in zip(axs.ravel(), SCATTER):
        x, y = g[f"obs_{p}"], g[p]
        ok = np.isfinite(x) & np.isfinite(y)
        pc = g.preconv & ok
        ax.scatter(x[ok & ~g.preconv], y[ok & ~g.preconv], s=7, color="#b5b5b5", lw=0, label="other")
        ax.scatter(x[pc], y[pc], s=10, color=CAT[0], lw=0.3, edgecolor="white", label=f"obs MLCAPE≥{thr:g}")
        lo = np.nanmin([x[ok].min(), y[ok].min()]) if ok.any() else 0
        hi = np.nanmax([x[ok].max(), y[ok].max()]) if ok.any() else 1
        ax.plot([lo, hi], [lo, hi], color="#555555", lw=0.8)
        pad = 0.03 * (hi - lo if hi > lo else 1)
        ax.set_xlim(lo - pad, hi + pad); ax.set_ylim(lo - pad, hi + pad)
        lab, unit = PARAMS[p]
        ax.set_title(f"{lab} ({unit})", fontsize=9)
        txt = []
        for sub, lab in (("all", "all"), (f"obs_mlcape_ge{thr:g}", f"obs MLCAPE≥{thr:g}")):
            r = st[(st.source == src) & (st.point == pt) & (st.lead_h == L) & (st.subset == sub) & (st.param == p)]
            if len(r):
                r = r.iloc[0]
                txt.append(f"{lab}: n={r.n}, bias {r.bias:+.3g}, under {r.pct_under:.0f}%")
        ax.text(0.02, 0.98, "\n".join(txt), transform=ax.transAxes, va="top", fontsize=6.5, color=TEXT2)
    for ax in axs[-1]:
        ax.set_xlabel("Observed (RAOB)")
    for ax in axs[:, 0]:
        ax.set_ylabel("Forecast")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.03))
    fig.suptitle(f"Forecast vs observed derived parameters: {SOURCE_LABEL[src]} {POINT_LABEL.get(pt, pt)}, {L} h "
                 f"(QC-pass RAOBs; 1:1 line)", x=0.01, ha="left")
    stamp(fig, meta, y=-0.05)
    out = od / f"scatter_{src}-{pt}_L{L:02d}.png"; fig.savefig(out); plt.close(fig)
    return out


def bias_lead_fig(st, meta, od, key, label, who):
    keys = ["srh_0_3km_m2s2", "mlcape", "mucape", "mlcin", "pw_mm", "sb_lcl_agl_m", "lr_700_500_ckm", "shear_0_6km_ms",
            "srh_0_1km_m2s2"]
    s = st[(st.source == "grib") & (st.point == "interp")]
    if s.empty:
        return None
    fig, axs = plt.subplots(3, 3, figsize=(11, 9), sharex=True)
    for ax, p in zip(axs.ravel(), keys):
        for i, sub in enumerate(("all", key)):
            r = s[(s.param == p) & (s.subset == sub)].sort_values("lead_h")
            if r.empty:
                continue
            ax.errorbar(r.lead_h + (i - 0.5) * 0.8, r.bias, yerr=[r.bias - r.ci_lo, r.ci_hi - r.bias], marker="o",
                        ms=4, capsize=2, lw=1.6, color=CAT[i], label=sub)
        ax.axhline(0, color="#888888", lw=0.8)
        ax.set_title(f"{PARAMS[p][0]} bias ({PARAMS[p][1]})", fontsize=9)
        ax.set_xticks(GRIB_LEADS); ax.tick_params(axis="x", labelsize=7)
    for ax in axs[-1]:
        ax.set_xlabel("Lead (h)")

    def nrange(sub):
        n = s[(s.subset == sub) & (s.param == "mlcape")].n
        return f" (n = {int(n.min()):,}–{int(n.max()):,} per lead)" if len(n) else ""
    names = {"all": "All soundings" + nrange("all"), key: label[0].upper() + label[1:] + nrange(key)}
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, [names[x] for x in l], loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.03))
    fig.subplots_adjust(top=0.95)
    titles(fig, f"Derived-parameter bias (model − obs) vs lead, GRIB interp: all soundings vs {label}",
           f"{SELECTION_NOTE[who]} Bars = 95% day-block CI.")
    stamp(fig, meta, y=-0.05)
    out = od / f"bias_vs_lead_{key}.png"; fig.savefig(out); plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    parse_args_common(ap)
    a = ap.parse_args()
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    meta = load_json(P["work"] / "reduce_meta.json")
    od = P["fig"] / "derived"; od.mkdir(exist_ok=True)
    d = load(P, cfg)
    thr = cape_thr(cfg)
    st = stats_table(d, thr)
    st.to_csv(P["tab"] / "derived_stats.csv", index=False, float_format="%.4g")
    made = []
    for L in FEATURED_LEADS:
        made.append(scatter_fig(d, st, "grib", "interp", L, meta, od, thr))
        made.append(scatter_fig(d, st, "bufkit", "nearest", L, meta, od, thr))
    (od / "bias_vs_lead.png").unlink(missing_ok=True)   # pre-D-014 name; replaced by one figure per subset
    for key, label, who in cape_subsets(thr):
        made.append(bias_lead_fig(st, meta, od, key, label, who))
    print(f"[fig_derived] {len(st)} stats rows, {len([m for m in made if m])} figures")


if __name__ == "__main__":
    main()
