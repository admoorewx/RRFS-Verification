"""Histograms of the CAPE percent error by lead time when the observed MLCAPE is >= the threshold (500 J/kg).

Percent error = 100 * (model - obs) / obs, per forecast-RAOB pair, GRIB bilinear interp. Two panels (MLCAPE, MUCAPE),
one line per featured lead. One figure per CAPE package; the package computes both the forecast and the observed value.
Every figure uses the same pairs: observed MLCAPE >= threshold in the primary package, and all CAPE values finite and
observed CAPE > 0 in every package (percent error is undefined at 0; MetPy returns MUCAPE = 0 on a few RAOBs, D-023).

Outputs (under outputs/analysis):
  figures/derived/cape_pct_error_hist_<engine>.png
  tables/cape_pct_error.csv    per engine, parameter, lead: n, percentiles, share too low / within 25% / over the axis
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

import fig_derived as FD
from an_common import FEATURED_LEADS, LEAD_COLOR, TEXT2, cape_thr, load_json, parse_args_common, paths, setup_mpl, stamp

plt = setup_mpl()
ENG_LABEL = {"sharplib": "SHARPlib", "metpy": "MetPy"}
PARAMS = {"mlcape": "MLCAPE", "mucape": "MUCAPE"}
STEP, XMAX = 10, 150                       # %; errors above XMAX go into the last bin (CAPE error cannot be < -100%)
# 72 h: LEAD_COLOR's purple is too close to the 12 h blue for overlapping lines (validate_palette.js --pairs all)
COLOR = {**LEAD_COLOR, 72: "#8f1d5e"}
BINS = np.arange(-100, XMAX + STEP, STEP)


def sample(d, engines, thr):
    g = d[(d.source == "grib") & (d.point2 == "interp") & d.lead_h.isin(FEATURED_LEADS) & (d.obs_mlcape >= thr)].copy()
    ok = np.ones(len(g), bool)
    for e in engines:
        for p in PARAMS:
            f, err = g[f"{e}_{p}"].to_numpy(float), g[f"d_{e}_{p}"].to_numpy(float)
            obs = f - err
            good = np.isfinite(err) & (obs > 0)
            ok &= good
            g[f"pct_{e}_{p}"] = 100 * np.divide(err, obs, out=np.full(len(g), np.nan), where=good)
    return g[ok], int((~ok).sum())


def table(g, engines):
    rows = []
    for e in engines:
        for p in PARAMS:
            for L, x in g.groupby("lead_h")[f"pct_{e}_{p}"]:
                q = np.percentile(x, [10, 25, 50, 75, 90])
                rows.append(dict(engine=e, param=p, lead_h=L, n=len(x), p10=q[0], p25=q[1],
                                 median=q[2], p75=q[3], p90=q[4], pct_too_low=100 * (x < 0).mean(),
                                 pct_below_m50=100 * (x < -50).mean(), pct_within_25=100 * (x.abs() <= 25).mean(),
                                 pct_off_axis=100 * (x > XMAX).mean()))
    return pd.DataFrame(rows)


def hist(x):
    return 100 * np.histogram(np.minimum(x, XMAX - 1e-6), BINS)[0] / len(x)


def figure(g, tb, e, thr, ymax, meta, od):
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.9), sharex=True, sharey=True)
    for ax, (p, lab) in zip(axs, PARAMS.items()):
        ax.set_axisbelow(True)
        ax.axvline(0, color="#888888", lw=1, zorder=1)
        for L in FEATURED_LEADS:
            x = g.loc[g.lead_h == L, f"pct_{e}_{p}"].to_numpy()
            if not len(x):
                continue
            r = tb[(tb.engine == e) & (tb.param == p) & (tb.lead_h == L)].iloc[0]
            ax.stairs(hist(x), BINS, color=COLOR[L], lw=2, baseline=None,
                      label=f"{L} h: median {r['median']:+.0f}%, {r.pct_too_low:.0f}% too low (n={int(r.n)})")
            ax.plot(r["median"], ymax * 0.985, marker="v", ms=8, color=COLOR[L], mec="white", mew=1, clip_on=False)
        ax.set_title(lab, loc="left")
        ax.set_xlabel("Percent error, (model − obs) / obs (%)")
        ax.set_xlim(-100, XMAX); ax.set_ylim(0, ymax)
        ax.set_xticks(range(-100, XMAX + 1, 50))
        ax.set_xticklabels([f"{t:+d}" if t else "0" for t in range(-100, XMAX + 1, 50)])
        ax.legend(loc="upper right", fontsize=8.5, bbox_to_anchor=(1, 0.95))
    axs[0].set_ylabel("Relative frequency (% of soundings)")
    fig.subplots_adjust(left=0.06, right=0.99, top=0.83, bottom=0.13, wspace=0.1)
    fig.text(0.01, 0.945, f"CAPE percent error by lead time when observed MLCAPE ≥ {thr:g} J/kg ({ENG_LABEL[e]})",
             fontsize=12, fontweight="bold", va="bottom")
    fig.text(0.01, 0.935, f"GRIB interp vs QC-pass RAOBs. Bins are {STEP} points wide; each line sums to 100%. Triangles = medians. Last bin holds all errors above "
             f"+{XMAX - STEP}%. −100% = no CAPE in the forecast.", fontsize=8, color=TEXT2, va="top")
    stamp(fig, meta, y=0.02)
    out = od / f"cape_pct_error_hist_{e}.png"
    fig.savefig(out); plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    parse_args_common(ap)
    a = ap.parse_args()
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    od = P["fig"] / "derived"; od.mkdir(exist_ok=True)
    d = FD.load(P, cfg)
    engines = [e for e in ENG_LABEL if f"{e}_mlcape" in d]
    if not engines:
        print("[fig_cape_pct_error] derived.parquet has no per-package CAPE columns; skipped")
        return
    thr = cape_thr(cfg)
    g, dropped = sample(d, engines, thr)
    tb = table(g, engines)
    tb.to_csv(P["tab"] / "cape_pct_error.csv", index=False, float_format="%.2f")
    ymax = 1.12 * max(hist(x).max() for e in engines for p in PARAMS for _, x in g.groupby("lead_h")[f"pct_{e}_{p}"])
    for e in engines:                      # same axes in every figure, so the packages compare directly
        print(figure(g, tb, e, thr, ymax, load_json(P["work"] / "reduce_meta.json"), od))
    print(f"[fig_cape_pct_error] {len(g)} pairs, {dropped} dropped (missing or zero observed CAPE in a package)")


if __name__ == "__main__":
    main()
