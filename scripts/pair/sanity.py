#!/usr/bin/env python
"""Sanity checks for the pairing stage: sign convention, error distributions, outliers, spot-check plots.

Checks a sample of the pairs (--max-dates valid dates, leads --lead and 48 h), outliers included.
Outputs (<outputs_dir>/pair/, RRFS: outputs/pair/): sanity_report.txt, error_hist_0-3km.png, mean_error_profiles.png, outliers.csv,
spot_<ICAO>_<YYYYmmddHH>_f<lead>.png
Run: ~/miniconda3/envs/rrfs_verif/bin/python scripts/pair/sanity.py [--pairs-dir DIR] [--lead 12] [--n-spot 4]
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pyarrow.dataset as ds  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.common.config import load_config, mpath, project_path  # noqa: E402
from scripts.common.model import canon_source  # noqa: E402

# reference categorical palette (dataviz skill), fixed order; obs drawn in primary text ink
COL = {"obs": "#191919", "grib": "#257de0", "bufkit": "#f47230", "bufkit_tm": "#00b894",
       "corner": "#9c9c9c"}
LABEL = {"grib": "GRIB interp", "bufkit": "BUFKIT nearest", "bufkit_tm": "BUFKIT time-matched"}
OUTLIER_ABS = {"temp_c": 10, "dwpt_c": 30, "mixr_gkg": 8, "u_ms": 25, "v_ms": 25, "wspd_ms": 25, "hght_m": 100}


def style(ax):
    ax.grid(True, color="#e6e6e6", lw=0.6)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#999999")
    ax.tick_params(colors="#666666", labelsize=8)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs-dir")
    ap.add_argument("--out", default=None, help="default: <outputs_dir>/pair")
    ap.add_argument("--lead", type=int, default=12)
    ap.add_argument("--n-spot", type=int, default=4)
    ap.add_argument("--max-dates", type=int, default=5,
                    help="valid dates sampled, evenly spaced (the full set does not fit in memory)")
    a = ap.parse_args()
    cfg = load_config()
    pdir = project_path(a.pairs_dir or cfg["pairs"]["out_dir"])
    out = project_path(a.out) if a.out else mpath("outputs_dir") / "pair"
    out.mkdir(parents=True, exist_ok=True)
    for f in out.glob("spot_*.png"):      # spot plots are regenerated each run
        f.unlink()
    rep = []
    agl = ds.dataset(pdir / "errors_agl", partitioning="hive")
    cols = ["wmo", "icao", "nominal_time", "init_time", "lead_h", "source", "point", "estimate_type", "level",
            "variable", "model", "obs", "error", "qc_pass"]
    dates = sorted(p.name.split("=", 1)[1] for p in (pdir / "errors_agl").glob("valid_date=*"))
    pick_i = np.unique(np.linspace(0, len(dates) - 1, min(a.max_dates, len(dates))).round().astype(int))
    dates = [dates[i] for i in pick_i]
    leads = sorted({a.lead, 48})
    sample = ((ds.field("estimate_type") == "model") & ds.field("valid_date").isin(dates)
              & ds.field("lead_h").isin(leads))
    rep.append(f"SAMPLE, not the full set: valid dates {', '.join(dates)}; leads {leads} h.")
    e = agl.to_table(columns=cols, filter=sample).to_pandas()
    for c in ("source", "point", "variable", "estimate_type"):
        e[c] = e[c].astype(str)
    e["source"] = canon_source(e["source"])          # legacy IDs from dates paired before D-016

    # 1. sign convention
    nd = e.variable != "wdir_deg"
    d = (e.model - e.obs - e.error)[nd].abs().max()
    wd = e[~nd]
    cd = ((wd.model - wd.obs + 180) % 360 - 180 - wd.error).abs()
    cd = np.minimum(cd, 360 - cd).max() if len(wd) else 0.0
    rep.append(f"Sign convention: error = model - obs. max|model-obs-error| (non-direction) = {d:.2e}; "
               f"wdir max circular residual = {cd:.2e}  -> {'OK' if d < 1e-3 and cd < 1e-2 else 'PROBLEM'}")
    # T warm model must give positive error: show one example row
    ex = e[(e.variable == "temp_c") & (e.error > 1)].head(1)
    if len(ex):
        r = ex.iloc[0]
        rep.append(f"  example: {r.icao} {r.nominal_time} {r.source}/{r.point} f{r.lead_h} z={r.level} m: model "
                   f"{r.model:.2f} C, obs {r.obs:.2f} C, error {r.error:+.2f} (model warmer -> positive)")

    # 2. distributions (0-3 km, QC pass, GRIB interp vs BUFKIT nearest, all leads > 0)
    sel = e[(e.level <= 3000) & e.qc_pass & (e.lead_h > 0) & e.point.isin(["interp", "nearest"])]
    vars_ = ["temp_c", "dwpt_c", "mixr_gkg", "wspd_ms", "wdir_deg", "u_ms"]
    fig, axs = plt.subplots(2, 3, figsize=(12, 6.5))
    rep.append("\nError distributions 0-3 km AGL, qc_pass, leads > 0 (mean / sd / p01 / p99 / n):")
    for ax, v in zip(axs.flat, vars_):
        x = sel[sel.variable == v]
        lim = np.nanpercentile(np.abs(x.error), 99.5) if len(x) else 1
        bins = np.linspace(-lim, lim, 61)
        for src in ("grib", "bufkit", "bufkit_tm"):
            y = x[x.source == src].error
            if len(y) == 0:
                continue
            ax.hist(y, bins=bins, histtype="step", lw=2, color=COL[src], density=True, label=LABEL[src])
            rep.append(f"  {v:9s} {src:14s} {y.mean():7.2f} {y.std():6.2f} {y.quantile(.01):7.2f} "
                       f"{y.quantile(.99):7.2f} {len(y):8d}")
        ax.axvline(0, color="#666666", lw=0.8)
        ax.set_title(f"{v} error (model - obs)", fontsize=9, color="#191919")
        style(ax)
    axs.flat[0].legend(fontsize=8, frameon=False)
    fig.suptitle("Error distributions, 0-3 km AGL, QC-passed RAOBs, leads > 0 h (PRELIMINARY)", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "error_hist_0-3km.png", dpi=110)
    plt.close(fig)

    # 3. mean error profiles at one lead
    lead = a.lead if (e.lead_h == a.lead).any() else int(e.lead_h[e.lead_h > 0].mode().iloc[0])
    sl = e[(e.lead_h == lead) & e.qc_pass & e.point.isin(["interp", "nearest"])]
    fig, axs = plt.subplots(1, 4, figsize=(12, 5.5), sharey=True)
    for ax, v in zip(axs, ["temp_c", "dwpt_c", "u_ms", "v_ms"]):
        for src in ("grib", "bufkit", "bufkit_tm"):
            g = sl[(sl.variable == v) & (sl.source == src)].groupby("level").error.agg(["mean", "count"])
            g = g[g["count"] >= 5]
            if len(g):
                ax.plot(g["mean"], g.index / 1000, color=COL[src], lw=2, label=f"{LABEL[src]}")
        ax.axvline(0, color="#666666", lw=0.8)
        ax.set_title(f"mean {v} error, f{lead:03d}", fontsize=9)
        style(ax)
    axs[0].set_ylabel("height AGL (km)")
    axs[0].legend(fontsize=8, frameon=False)
    n_s = sl.groupby("source")[["wmo", "nominal_time"]].apply(lambda x: x.drop_duplicates().shape[0]).to_dict()
    fig.suptitle(f"Mean model-minus-obs profiles at {lead} h (levels with n>=5; RAOBs per source {n_s}) PRELIMINARY",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(out / "mean_error_profiles.png", dpi=110)
    plt.close(fig)

    # 4. outliers
    pl = ds.dataset(pdir / "errors_plev", partitioning="hive").to_table(
        columns=cols, filter=sample).to_pandas()
    pl["variable"] = pl.variable.astype(str)
    allx = pd.concat([e.assign(kind="agl"), pl.assign(kind="plev")], ignore_index=True)
    thr = allx.variable.map(OUTLIER_ABS)
    o = allx[thr.notna() & (allx.error.abs() > thr)]
    if len(o):
        o = (o.assign(abs_err=o.error.abs()).sort_values("abs_err", ascending=False)
             .groupby(["kind", "icao", "nominal_time", "variable"], observed=True).head(1))
        o.to_csv(out / "outliers.csv", index=False)
        rep.append(f"\nOutliers (|error| above {OUTLIER_ABS}): {len(o)} (sounding, variable) cases -> outliers.csv")
        rep.append(o.groupby(["icao", "nominal_time"], observed=True).size().sort_values(ascending=False)
                   .head(10).to_string())
    # 5. spot checks: random QC-passed RAOBs having both GRIB and BUFKIT at a common lead
    rng = np.random.default_rng(42)
    picks = []
    for src in ("grib", "bufkit"):
        c = e[e.qc_pass & (e.source == src) & (e.lead_h > 0)][["icao", "nominal_time", "lead_h"]].drop_duplicates()
        if len(c):
            picks.append(c.iloc[rng.choice(len(c), size=min((a.n_spot + 1) // 2, len(c)), replace=False)])
    pick = pd.concat(picks) if picks else pd.DataFrame(columns=["icao", "nominal_time", "lead_h"])
    for r in pick.itertuples():
        x = e[(e.icao == r.icao) & (e.nominal_time == r.nominal_time) & (e.lead_h == r.lead_h)]
        fig, axs = plt.subplots(1, 3, figsize=(12, 6), sharey=True)
        for ax, v in zip(axs, ["temp_c", "dwpt_c", "wspd_ms"]):
            xv = x[x.variable == v]
            ob = xv.drop_duplicates("level").sort_values("level")
            for pt in ("c00", "c10", "c01", "c11"):
                c = xv[(xv.source == "grib") & (xv.point == pt)].sort_values("level")
                ax.plot(c.model, c.level / 1000, color=COL["corner"], lw=0.8,
                        label="GRIB corners" if pt == "c00" else None)
            for src, pt in (("grib", "interp"), ("bufkit", "nearest"), ("bufkit_tm", "nearest")):
                c = xv[(xv.source == src) & (xv.point == pt)].sort_values("level")
                if len(c):
                    ax.plot(c.model, c.level / 1000, color=COL[src], lw=2, label=LABEL[src])
            ax.plot(ob.obs, ob.level / 1000, color=COL["obs"], lw=2, label="RAOB")
            ax.set_title(v, fontsize=9)
            ax.set_ylim(0, 12)
            style(ax)
        axs[0].set_ylabel("height AGL (km)")
        axs[0].legend(fontsize=8, frameon=False)
        t = pd.Timestamp(r.nominal_time)
        fig.suptitle(f"Spot check {r.icao} {t:%Y-%m-%d %HZ} f{r.lead_h:03d} (model lines; RAOB black)", fontsize=10)
        fig.tight_layout()
        fig.savefig(out / f"spot_{r.icao}_{t:%Y%m%d%H}_f{r.lead_h:03d}.png", dpi=100)
        plt.close(fig)
        rep.append(f"spot plot: {r.icao} {t:%Y%m%d%H} f{r.lead_h:03d}")
    (out / "sanity_report.txt").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))


if __name__ == "__main__":
    main()
