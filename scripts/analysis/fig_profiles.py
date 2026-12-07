"""Vertical error profiles (deliverables 1-2): bias / MAE / RMSE vs height (0-16 km AGL) and pressure.

Figures (outputs/analysis/figures/profiles/):
  prof_<vtype>_<source>-<point>_<var>.png     bias (95% day-block CI band, Wilcoxon markers), MAE, RMSE, n;
                                              one line per lead (12/24/48/72 h featured, others thin)
  overview_<vtype>_<source>-<point>.png       bias of every variable, featured leads
  strata_<stratum>_<vtype>_L<lead>.png        GRIB interp bias profiles split by one stratification
  analysis_fit_bufkit_f000_<vtype>.png        BUFKIT f000 (analysis fit only, D-008)
  lead_dependence_<point>.png                 layer bias / MAE vs lead (72 h featured)
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

from an_common import (CAT, FEATURED_LEADS, GRIB_LEADS, LEAD_COLOR, SOURCE_LABEL, POINT_LABEL, TEXT2, VAR_LABEL,
                       VARS_AGL, VARS_PLEV, load_json, parse_args_common, paths, setup_mpl, stamp)

MIN_N = 10            # levels with fewer pairs are not drawn (D-503)
plt = setup_mpl()


def ylab(vtype):
    return "Height AGL (km)" if vtype == "agl" else "Pressure (hPa)"


def yval(d, vtype):
    return d.level / 1000.0 if vtype == "agl" else d.level


def fmt_y(ax, vtype):
    if vtype == "agl":
        ax.set_ylim(0, 16)
    else:
        ax.set_yscale("log"); ax.set_ylim(1000, 100)
        ticks = [1000, 850, 700, 500, 400, 300, 250, 200, 150, 100]
        ax.set_yticks(ticks); ax.set_yticklabels([str(t) for t in ticks]); ax.minorticks_off()


def bias_panel(ax, d, vtype, color, label, lw=2.0, band=True, marks=True):
    d = d[d.n >= MIN_N].sort_values("level")
    if d.empty:
        return
    y = yval(d, vtype)
    if band and "ci_lo" in d:
        ax.fill_betweenx(y, d.ci_lo, d.ci_hi, color=color, alpha=0.15, lw=0)
    ax.plot(d.bias, y, color=color, lw=lw, label=label)
    if marks and "sig_wilcoxon" in d:
        both = d.sig_wilcoxon & d.get("sig_boot", d.sig_wilcoxon)
        wonly = d.sig_wilcoxon & ~both
        ax.plot(d.bias[both], y[both], "o", ms=3.2, color=color, mec="white", mew=0.4, ls="none")
        ax.plot(d.bias[wonly], y[wonly], "o", ms=3.2, mfc="white", mec=color, mew=0.8, ls="none")


def profile_fig(st, vtype, source, point, var, meta, outdir, leads):
    d0 = st[(st.vtype == vtype) & (st.source == source) & (st.point == point) & (st.variable == var)]
    if d0.empty:
        return None
    name, unit = VAR_LABEL[var]
    fig, axs = plt.subplots(1, 4, figsize=(11, 4.6), sharey=True, gridspec_kw={"width_ratios": [1.3, 1, 1, 0.6]})
    for L in leads:
        d = d0[d0.lead_h == L]
        if d.empty:
            continue
        feat = L in FEATURED_LEADS
        col = LEAD_COLOR.get(L, "#999999")
        lw = 2.0 if feat else 1.0
        bias_panel(axs[0], d, vtype, col, f"{L} h", lw=lw, band=feat, marks=feat)
        dd = d[d.n >= MIN_N].sort_values("level")
        axs[1].plot(dd.mae, yval(dd, vtype), color=col, lw=lw)
        axs[2].plot(dd.rmse, yval(dd, vtype), color=col, lw=lw)
        axs[3].plot(dd.n, yval(dd, vtype), color=col, lw=lw, ls="-" if feat else "--")
    axs[0].axvline(0, color="#888888", lw=0.8)
    axs[0].set_title(f"Bias (model − obs), {unit}")
    axs[1].set_title(f"MAE, {unit}"); axs[2].set_title(f"RMSE, {unit}"); axs[3].set_title("n pairs")
    axs[0].set_ylabel(ylab(vtype))
    for ax in axs:
        fmt_y(ax, vtype)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=max(1, len(l)), fontsize=7.5, bbox_to_anchor=(0.5, -0.1), title="lead")
    fig.suptitle(f"{name}: {SOURCE_LABEL.get(source, source)} {POINT_LABEL.get(point, point)}", x=0.01, ha="left",
                 fontweight="bold", y=1.02)
    fig.text(0.01, 0.975, "Band: 95% day-block bootstrap CI (featured leads). Filled dot: Wilcoxon p<0.05 and CI "
             "excludes 0; open dot: Wilcoxon only. Levels with n<10 hidden.", fontsize=7, color=TEXT2)
    stamp(fig, meta, y=-0.13)
    out = outdir / f"prof_{vtype}_{source}-{point}_{var}.png"
    fig.savefig(out); plt.close(fig)
    return out


def overview_fig(st, vtype, source, point, meta, outdir, leads=FEATURED_LEADS):
    vars_ = VARS_AGL if vtype == "agl" else VARS_PLEV
    d0 = st[(st.vtype == vtype) & (st.source == source) & (st.point == point)]
    if d0.empty:
        return None
    fig, axs = plt.subplots(1, len(vars_), figsize=(2.0 * len(vars_) + 1, 4.4), sharey=True)
    for ax, v in zip(axs, vars_):
        for L in leads:
            bias_panel(ax, d0[(d0.variable == v) & (d0.lead_h == L)], vtype, LEAD_COLOR[L], f"{L} h")
        ax.axvline(0, color="#888888", lw=0.8)
        ax.set_title(f"{VAR_LABEL[v][0]} ({VAR_LABEL[v][1]})", fontsize=8.5)
        fmt_y(ax, vtype)
    axs[0].set_ylabel(ylab(vtype))
    axs[0].legend(loc="upper left", fontsize=7, title="lead", title_fontsize=7)
    fig.suptitle(f"Bias (model − obs) by lead: {SOURCE_LABEL.get(source, source)} {POINT_LABEL.get(point, point)}",
                 x=0.01, ha="left")
    stamp(fig, meta)
    out = outdir / f"overview_{vtype}_{source}-{point}.png"
    fig.savefig(out); plt.close(fig)
    return out


STRATUM_TITLE = {"hour": "launch-hour class", "month": "month (short record: seasonal cycle not resolved)",
                 "phase": "model phase (init time; parallel vs prod)", "segment": "breakpoint segment (init time)",
                 "regime": "observed regime (D-411)", "qc": "RAOB QC", "conv": "model convective flag (D-410)"}


def strata_fig(ss, stratum, vtype, lead, meta, outdir, source="grib3km", point="interp",
               vars_=("temp_c", "dwpt_c", "mixr_gkg", "wspd_ms")):
    d0 = ss[(ss.vtype == vtype) & (ss.source == source) & (ss.point == point) & (ss.lead_h == lead)]
    base = d0[d0.stratum == "all"]
    d1 = d0[d0.stratum == stratum]
    if d1.empty:
        return None
    vals = [v for v in d1["value"].unique() if (d1[d1["value"] == v].n >= MIN_N).any()]
    if stratum == "qc":
        vals = ["fail", "all"]
    fig, axs = plt.subplots(1, len(vars_), figsize=(2.5 * len(vars_) + 1, 4.4), sharey=True)
    for ax, v in zip(axs, vars_):
        b = base[base.variable == v]
        bias_panel(ax, b, vtype, "#555555", "QC-pass, all" if stratum == "qc" else "all", lw=1.2, band=False,
                   marks=False)
        for i, val in enumerate(sorted(vals, key=str)):
            dd = d1[(d1["value"] == val) & (d1.variable == v)]
            nmax = int(dd.n.max()) if len(dd) else 0
            bias_panel(ax, dd, vtype, CAT[i % len(CAT)], f"{val} (max n {nmax})")
        ax.axvline(0, color="#888888", lw=0.8)
        ax.set_title(f"{VAR_LABEL[v][0]} ({VAR_LABEL[v][1]})", fontsize=8.5)
        fmt_y(ax, vtype)
    axs[0].set_ylabel(ylab(vtype))
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=max(1, min(len(l), 6)), fontsize=7.5, bbox_to_anchor=(0.5, -0.1))
    fig.suptitle(f"Bias by {STRATUM_TITLE.get(stratum, stratum)}: {SOURCE_LABEL[source]} "
                 f"{POINT_LABEL[point]}, {lead} h", x=0.01, ha="left")
    stamp(fig, meta, y=-0.13)
    out = outdir / f"strata_{stratum}_{vtype}_{source}-{point}_L{lead:02d}.png"
    fig.savefig(out); plt.close(fig)
    return out


def lead_fig(ls, meta, outdir, point="interp", vars_=("temp_c", "dwpt_c", "mixr_gkg", "wspd_ms")):
    d0 = ls[(ls.stratum == "all") & (ls.source == "grib3km") & (ls.point == point)]
    if d0.empty:
        return None
    layers = ["0-1km", "1-3km", "3-6km", "850hPa", "500hPa", "250hPa"]
    fig, axs = plt.subplots(2, len(vars_), figsize=(3 * len(vars_), 5.6), sharex=True)
    for j, v in enumerate(vars_):
        for i, lay in enumerate(layers):
            d = d0[(d0.variable == v) & (d0.layer_name == lay) & (d0.n >= MIN_N)].sort_values("lead_h")
            if d.empty:
                continue
            c = CAT[i]
            axs[0, j].errorbar(d.lead_h, d.bias, yerr=[d.bias - d.ci_lo, d.ci_hi - d.bias], color=c, lw=1.6,
                               marker="o", ms=4, capsize=2, label=lay)
            axs[1, j].plot(d.lead_h, d.mae, color=c, lw=1.6, marker="o", ms=4)
        axs[0, j].axhline(0, color="#888888", lw=0.8)
        axs[0, j].set_title(f"{VAR_LABEL[v][0]} ({VAR_LABEL[v][1]})", fontsize=9)
        axs[1, j].set_xlabel("Lead (h)")
        axs[1, j].set_xticks(GRIB_LEADS); axs[1, j].tick_params(axis="x", labelsize=7)
        axs[1, j].axvspan(66, 76, color="#f2a600", alpha=0.12, lw=0)
        axs[0, j].axvspan(66, 76, color="#f2a600", alpha=0.12, lw=0)
    axs[0, 0].set_ylabel("Bias (model − obs)"); axs[1, 0].set_ylabel("MAE")
    axs[0, -1].legend(fontsize=7, loc="best")
    fig.suptitle(f"Error growth with lead, GRIB {POINT_LABEL[point]} (layer means per sounding; bars = 95% "
                 f"day-block CI; 72 h shaded)", x=0.01, ha="left")
    stamp(fig, meta)
    out = outdir / f"lead_dependence_{point}.png"
    fig.savefig(out); plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    parse_args_common(ap)
    a = ap.parse_args()
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    meta = load_json(P["work"] / "reduce_meta.json")
    od = P["fig"] / "profiles"; od.mkdir(exist_ok=True)
    st = pd.read_parquet(P["work"] / "stats_base.parquet")
    made = []
    for vtype in ("agl", "plev"):
        vars_ = VARS_AGL if vtype == "agl" else VARS_PLEV
        for source, point, leads in [("grib3km", "interp", GRIB_LEADS), ("grib3km", "near1", GRIB_LEADS),
                                     ("bufkit_aws", "nearest", [6, 12, 24, 36, 48, 72, 84])]:
            for v in vars_:
                made.append(profile_fig(st, vtype, source, point, v, meta, od, leads))
            made.append(overview_fig(st, vtype, source, point, meta, od))
        # analysis-fit check (D-008)
        d = st[(st.source == "bufkit_aws") & (st.lead_h == 0)]
        if len(d):
            fig, axs = plt.subplots(1, len(vars_), figsize=(2.0 * len(vars_) + 1, 4.2), sharey=True)
            for ax, v in zip(axs, vars_):
                bias_panel(ax, d[(d.variable == v) & (d.vtype == vtype)], vtype, "#888888", "f000")
                ax.axvline(0, color="#888888", lw=0.8); ax.set_title(VAR_LABEL[v][0], fontsize=8.5)
                fmt_y(ax, vtype)
            fig.suptitle("BUFKIT f000 minus RAOB: ANALYSIS-FIT CHECK ONLY (RAOBs are assimilated; not forecast "
                         "skill, D-008)", x=0.01, ha="left")
            stamp(fig, meta)
            out = od / f"analysis_fit_bufkit_f000_{vtype}.png"; fig.savefig(out); plt.close(fig); made.append(out)
    ss = pd.read_parquet(P["work"] / "stats_strata.parquet")
    od2 = P["fig"] / "strata"; od2.mkdir(exist_ok=True)
    for stratum in ("hour", "month", "phase", "segment", "regime", "qc", "conv"):
        for vtype in ("agl", "plev"):
            for lead in FEATURED_LEADS:
                made.append(strata_fig(ss, stratum, vtype, lead, meta, od2))
            made.append(strata_fig(ss, stratum, vtype, 24, meta, od2, source="bufkit_aws", point="nearest"))
    ls = pd.read_parquet(P["work"] / "layer_stats.parquet")
    for p in ("interp", "near1"):
        made.append(lead_fig(ls, meta, P["fig"], point=p))
    made = [m for m in made if m is not None]
    print(f"[fig_profiles] {len(made)} figures")


if __name__ == "__main__":
    main()
