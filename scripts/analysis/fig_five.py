"""The "five estimates" question (deliverable 4): is the nearest grid point the best representation of the RAOB?

Figures (outputs/analysis/figures/five/), tables (outputs/analysis/tables/):
  five_mae_<vtype>_L<lead>.png          MAE profiles: nearest, 2nd, 3rd, farthest corner, interp, best-of-4 oracle
  five_pairdiff_<vtype>_L<lead>.png     paired mean(|e_nearest| - |e_X|) with 95% day-block CI, Wilcoxon markers;
                                        rows = all / model-convective flag off / on. > 0 means nearest is WORSE (D-504)
  five_spread_vs_error.png              4-corner spread bins vs mean |error| (nearest, interp, oracle), conv off/on
  five_bestrank.png                     how often each distance-ranked corner had the smallest |error|
  bufkit_vs_grib_L<lead>.png            BUFKIT point vs GRIB nearest vs GRIB interp on identical pressure-level samples
  tables: five_estimates_layer_summary.csv, five_pairdiff_layer_summary.csv, bufkit_vs_grib_summary.csv
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

from an_common import (CAT, FEATURED_LEADS, GRIB_LEADS, LAYERS, POINT_COLOR, POINT_LABEL, TEXT2, VAR_LABEL,
                       VAR_RES, VARS_AGL, load_json, parse_args_common, paths, setup_mpl, stamp, titles)
from fig_profiles import MIN_N, bias_panel, fmt_y, ylab, yval

plt = setup_mpl()
FIVE_VARS = ["temp_c", "dwpt_c", "mixr_gkg", "wspd_ms", "wdir_deg"]
COMP_COLOR = {"near2": POINT_COLOR["near2"], "near3": POINT_COLOR["near3"], "near4": POINT_COLOR["near4"],
              "interp": POINT_COLOR["interp"]}
AGL_LAYERS = [x for x in LAYERS if x[1] == "agl"]


def layer_of_level(level, vtype):
    if vtype != "agl":
        return None
    for k, (name, _, lo, hi) in enumerate(AGL_LAYERS):
        if (k == 0 and lo <= level <= hi) or (k > 0 and lo < level <= hi):
            return name
    return None


def add_layer(df):
    agl = df[df.vtype == "agl"].copy()
    agl["layer"] = [layer_of_level(z, "agl") for z in agl.level]
    plev = df[(df.vtype == "plev") & df.level.isin([925, 850, 700, 500, 300, 250])].copy()
    plev["layer"] = plev.level.astype(str) + "hPa"
    return pd.concat([agl, plev], ignore_index=True)


def mae_fig(st, vtype, lead, meta, od):
    d0 = st[(st.source == "grib3km") & (st.vtype == vtype) & (st.lead_h == lead)]
    if d0.empty:
        return None
    fig, axs = plt.subplots(1, len(FIVE_VARS), figsize=(2.4 * len(FIVE_VARS) + 1, 4.4), sharey=True)
    for ax, v in zip(axs, FIVE_VARS):
        for p in ["near1", "near2", "near3", "near4", "interp", "best4"]:
            d = d0[(d0.point == p) & (d0.variable == v) & (d0.n >= MIN_N)].sort_values("level")
            ax.plot(d.mae, yval(d, vtype), color=POINT_COLOR[p], lw=2.2 if p in ("near1", "interp") else 1.2,
                    ls="--" if p == "best4" else "-", label=POINT_LABEL[p])
        ax.set_title(f"{VAR_LABEL[v][0]} MAE ({VAR_LABEL[v][1]})", fontsize=8.5)
        fmt_y(ax, vtype)
    axs[0].set_ylabel(ylab(vtype))
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=6, fontsize=7.5, bbox_to_anchor=(0.5, -0.08))
    fig.suptitle(f"Five estimates (+ oracle): MAE by grid point, GRIB {lead} h. Best-of-4 uses the observation "
                 f"(optimistic lower bound, not a forecast).", x=0.01, ha="left")
    stamp(fig, meta, y=-0.1)
    out = od / f"five_mae_{vtype}_L{lead:02d}.png"; fig.savefig(out); plt.close(fig)
    return out


def pairdiff_fig(pdf, vtype, lead, meta, od):
    d0 = pdf[(pdf.vtype == vtype) & (pdf.lead_h == lead)]
    if d0.empty:
        return None
    convs = ["all", "off", "on"]
    fig, axs = plt.subplots(3, len(FIVE_VARS), figsize=(2.4 * len(FIVE_VARS) + 1, 11), sharey=True)
    for i, c in enumerate(convs):
        for j, v in enumerate(FIVE_VARS):
            ax = axs[i, j]
            for comp in ["near2", "near3", "near4", "interp"]:
                d = d0[(d0.conv == c) & (d0.comp == comp) & (d0.variable == v)]
                bias_panel(ax, d, vtype, COMP_COLOR[comp], f"vs {POINT_LABEL[comp]}")
            ax.axvline(0, color="#888888", lw=0.8)
            fmt_y(ax, vtype)
            if i == 0:
                ax.set_title(f"{VAR_LABEL[v][0]} ({VAR_LABEL[v][1]})", fontsize=8.5)
            if j == 0:
                nmax = int(d0[d0.conv == c].n.max()) if (d0.conv == c).any() else 0
                ax.set_ylabel(f"model conv flag: {c} (max n {nmax})\n{ylab(vtype)}")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=8, bbox_to_anchor=(0.5, -0.03))
    fig.tight_layout()
    titles(fig, f"Paired difference |e_nearest| − |e_X|, GRIB {lead} h  (> 0: nearest corner is worse than X)",
           "Band: 95% day-block CI; filled dot: Wilcoxon p<0.05 and CI excludes 0; open: Wilcoxon only. "
           "Convective flag: REFC>=35 dBZ within 20 km or PRATE>=5 mm/h within 10 km (D-410).")
    stamp(fig, meta, y=-0.04)
    out = od / f"five_pairdiff_{vtype}_L{lead:02d}.png"; fig.savefig(out); plt.close(fig)
    return out


def spread_fig(spread, meta, od, leads_idx):
    """spread[q, conv, lead, var, layer, bin]; q: 0 sum|near1| 1 sum|interp| 2 sum|best4| 3 count 4 sum spread."""
    sp = spread[:, :, leads_idx].sum(2)       # pool the chosen leads
    vars_ = ["temp_c", "dwpt_c", "wspd_ms"]
    lays = [0, 1, 2]
    fig, axs = plt.subplots(len(lays), len(vars_), figsize=(11, 8.5), squeeze=False)
    for i, li in enumerate(lays):
        for j, v in enumerate(vars_):
            vi = VARS_AGL.index(v)
            ax = axs[i, j]
            for c, ls in ((0, "-"), (1, "--")):
                n = sp[3, c, vi, li]
                ok = n >= 20
                if not ok.any():
                    continue
                xs = sp[4, c, vi, li][ok] / n[ok]
                for q, p in ((0, "near1"), (1, "interp"), (2, "best4")):
                    ax.plot(xs, sp[q, c, vi, li][ok] / n[ok], ls=ls, marker="o", ms=3.5, color=POINT_COLOR[p],
                            label=f"{POINT_LABEL[p]}, conv {'on' if c else 'off'}")
            ax.set_xscale("symlog", linthresh=VAR_RES[v] * 5)
            if i == 0:
                ax.set_title(f"{VAR_LABEL[v][0]} ({VAR_LABEL[v][1]})", fontsize=9)
            if j == 0:
                ax.set_ylabel(f"{AGL_LAYERS[li][0]} AGL\nmean |error|")
            if i == len(lays) - 1:
                ax.set_xlabel("4-corner spread (max − min)")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, fontsize=7.5, bbox_to_anchor=(0.5, -0.05))
    fig.suptitle("Does the 4-corner spread predict error? (GRIB, leads 12-72 h pooled; bins with n<20 hidden; "
                 "solid = model conv flag off, dashed = on)", x=0.01, ha="left")
    stamp(fig, meta, y=-0.07)
    out = od / "five_spread_vs_error.png"; fig.savefig(out); plt.close(fig)
    return out


def bestrank_fig(br, meta, od, leads_idx):
    b = br[:, leads_idx].sum(1)        # (conv, var, layer, rank)
    vars_ = ["temp_c", "dwpt_c", "mixr_gkg", "wspd_ms"]
    fig, axs = plt.subplots(2, len(vars_), figsize=(12, 6), sharey=True)
    w = 0.2
    labs = ["Nearest", "2nd", "3rd", "Farthest"]
    cols = [POINT_COLOR["near1"], POINT_COLOR["near2"], POINT_COLOR["near3"], POINT_COLOR["near4"]]
    for i, c in enumerate((0, 1)):
        for j, v in enumerate(vars_):
            ax = axs[i, j]
            vi = VARS_AGL.index(v)
            x = np.arange(len(AGL_LAYERS))
            tot = b[c, vi].sum(-1)
            with np.errstate(invalid="ignore", divide="ignore"):
                fr = b[c, vi] / tot[:, None]
            for r in range(4):
                ax.bar(x + (r - 1.5) * w, fr[:, r], width=w * 0.9, color=cols[r], label=labs[r])
            ax.axhline(0.25, color="#555555", lw=0.8, ls=":")
            ax.set_xticks(x); ax.set_xticklabels([a[0] for a in AGL_LAYERS], fontsize=7)
            if i == 0:
                ax.set_title(f"{VAR_LABEL[v][0]}", fontsize=9)
            if j == 0:
                ax.set_ylabel(f"conv flag {'on' if c else 'off'}\nfraction best")
            ax.text(0.98, 0.95, f"n={int(tot.sum())}", transform=ax.transAxes, ha="right", va="top", fontsize=7,
                    color=TEXT2)
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=8, bbox_to_anchor=(0.5, -0.04), title="corner (by distance)")
    fig.suptitle("Which corner's forecast was closest to the RAOB? (per level-sample; dotted = 0.25 expected if distance did "
                 "not matter; GRIB 12-72 h pooled)", x=0.01, ha="left")
    stamp(fig, meta, y=-0.08)
    out = od / "five_bestrank.png"; fig.savefig(out); plt.close(fig)
    return out


def bkgrib_fig(bk, lead, meta, od):
    d0 = bk[(bk.lead_h == lead) & (bk.vtype == "plev")]
    if d0.empty:
        return None
    vars_ = ["temp_c", "dwpt_c", "wspd_ms", "hght_m"]
    fig, axs = plt.subplots(2, len(vars_), figsize=(11, 8), sharey=True)
    ser = [("e_bufkit", "BUFKIT point", POINT_COLOR["nearest"]), ("e_grib_near1", "GRIB nearest", POINT_COLOR["near1"]),
           ("e_grib_interp", "GRIB interp", POINT_COLOR["interp"])]
    for j, v in enumerate(vars_):
        for s, lab, col in ser:
            bias_panel(axs[0, j], d0[(d0.series == s) & (d0.variable == v)], "plev", col, lab)
        bias_panel(axs[1, j], d0[(d0.series == "dabs_bufkit_minus_near1") & (d0.variable == v)], "plev", "#555555",
                   "|e_BUFKIT| − |e_GRIB nearest|")
        for i in (0, 1):
            axs[i, j].axvline(0, color="#888888", lw=0.8); fmt_y(axs[i, j], "plev")
        axs[0, j].set_title(f"{VAR_LABEL[v][0]} ({VAR_LABEL[v][1]})", fontsize=9)
    axs[0, 0].set_ylabel("bias (model − obs)\nPressure (hPa)")
    axs[1, 0].set_ylabel("|e_BUFKIT| − |e_GRIB nearest|\n(> 0: BUFKIT worse)\nPressure (hPa)")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, fontsize=8, bbox_to_anchor=(0.5, -0.03))
    nmax = int(d0.n.max())
    fig.suptitle(f"BUFKIT point (native column, median ~2 km away, 'poor' sites excluded; D-203/D-309/D-011) vs GRIB, {lead} h, identical "
                 f"samples (max n {nmax})", x=0.01, ha="left")
    stamp(fig, meta, y=-0.06)
    out = od / f"bufkit_vs_grib_L{lead:02d}.png"; fig.savefig(out); plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    parse_args_common(ap)
    a = ap.parse_args()
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    W = P["work"]
    meta = load_json(W / "reduce_meta.json")
    od = P["fig"] / "five"; od.mkdir(exist_ok=True)
    st = pd.read_parquet(W / "stats_base.parquet")
    pdf = pd.read_parquet(W / "stats_pairdiff.parquet")
    bk = pd.read_parquet(W / "stats_bkgrib.parquet")
    made = []
    for vtype in ("agl", "plev"):
        for L in FEATURED_LEADS:
            made += [mae_fig(st, vtype, L, meta, od), pairdiff_fig(pdf, vtype, L, meta, od)]
    lead_idx = [GRIB_LEADS.index(L) for L in GRIB_LEADS if L >= 12]
    made.append(spread_fig(np.load(W / "spread.npy"), meta, od, lead_idx))
    made.append(bestrank_fig(np.load(W / "bestrank.npy"), meta, od, lead_idx))
    for L in FEATURED_LEADS:
        made.append(bkgrib_fig(bk, L, meta, od))
    # ---- tables
    g = add_layer(st[(st.source == "grib3km") & st.point.isin(["near1", "near2", "near3", "near4", "interp", "best4"])])
    g = g.dropna(subset=["layer"])
    g["w_mae"] = g.mae * g.n; g["w_bias"] = g.bias * g.n; g["w_mse"] = g.rmse ** 2 * g.n
    t = g.groupby(["lead_h", "variable", "layer", "point"], observed=True)[["n", "w_mae", "w_bias", "w_mse"]].sum()
    t = t.assign(mae=t.w_mae / t.n, bias=t.w_bias / t.n, rmse=np.sqrt(t.w_mse / t.n))[["n", "bias", "mae", "rmse"]]
    t = t.reset_index()
    t.to_csv(P["tab"] / "five_estimates_layer_summary.csv", index=False, float_format="%.4g")
    q = add_layer(pdf).dropna(subset=["layer"])
    q["sig_pos"] = q.sig_wilcoxon & q.sig_boot & (q.bias > 0)
    q["sig_neg"] = q.sig_wilcoxon & q.sig_boot & (q.bias < 0)
    q["w"] = q.bias * q.n
    r = q.groupby(["conv", "comp", "lead_h", "variable", "layer"], observed=True).agg(
        n_levels=("n", "size"), n=("n", "sum"), w=("w", "sum"), frac_levels_nearest_worse=("sig_pos", "mean"),
        frac_levels_nearest_better=("sig_neg", "mean")).reset_index()
    r["mean_dabs"] = r.w / r.n
    r["n_per_level"] = r.n / r.n_levels
    r.drop(columns=["w", "n"]).to_csv(P["tab"] / "five_pairdiff_layer_summary.csv", index=False, float_format="%.4g")
    b = bk[bk.vtype == "plev"].copy()
    b["layer"] = b.level
    b[b.level.isin([850, 700, 500, 250])][["series", "lead_h", "variable", "level", "n", "bias", "mae", "rmse",
                                           "ci_lo", "ci_hi", "p_wilcoxon"]] \
        .to_csv(P["tab"] / "bufkit_vs_grib_summary.csv", index=False, float_format="%.4g")
    print(f"[fig_five] {len([m for m in made if m])} figures")


if __name__ == "__main__":
    main()
