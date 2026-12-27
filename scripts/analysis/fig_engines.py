"""MetPy vs SHARPlib derived parameters (D-018): does the package change CAPE, CIN or SRH, and the verification?

Needs derived.parquet built with both engines (config derived_engines.use: both), which adds metpy_<p>,
sharplib_<p> and d_<engine>_<p> columns. Both engines get identical profiles and settings (pairs.derived); see
scripts/pair/derived_sharplib.py for where the packages differ (both use virtual-temperature buoyancy; they differ in
moist ascent, LFC/EL choice, the most-unstable parcel search, integration coordinate and the Bunkers method).

  tables/engine_comparison.csv          per parameter, on QC-pass RAOBs: n, means, SHARPlib − MetPy difference
                                        (mean, median, MAD, 95th percentile |diff|), share of soundings differing by
                                        more than a practical threshold, correlation; for CAPE/CIN also on soundings
                                        with CAPE >= 100 J/kg in either engine.
  tables/engine_bias.csv                model − obs bias per lead with each engine on the same sample (GRIB interp,
                                        fig_derived sample), all soundings and convective environments.
  tables/engine_cape_<table>.csv        detailed ML/MU CAPE comparison (SHARPlib − MetPy), see cape_detail():
                                        distribution, zero_agreement, both_positive, by_magnitude, threshold,
                                        verification, by_regime, metpy_zero (MetPy MUCAPE = 0 while its MLCAPE >= 100)
  figures/derived/engine_scatter.png    SHARPlib vs MetPy, QC-pass RAOBs (hexbin density, 1:1 line)
  figures/derived/engine_blandaltman.png  difference vs mean of the two (does the gap grow with magnitude?)
  figures/derived/engine_bias_<subset>.png  bias vs lead, MetPy and SHARPlib (95% day-block CI)
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd

import fig_derived as FD
from an_common import CAT, GRIB_LEADS, TEXT2, cape_thr, load_json, parse_args_common, paths, setup_mpl, stamp

plt = setup_mpl()
ENG = ["metpy", "sharplib"]
ENG_LABEL = {"metpy": "MetPy", "sharplib": "SHARPlib"}
ENG_COLOR = {"metpy": CAT[0], "sharplib": CAT[1]}
SHOW = ["mlcape", "mucape", "mlcin", "mucin", "srh_0_1km_m2s2", "srh_0_3km_m2s2"]   # no SB parcel (D-022)
TABLE = SHOW + ["sb_lcl_agl_m", "pw_mm", "lr_0_3km_ckm", "lr_700_500_ckm", "shear_0_1km_ms", "shear_0_6km_ms",
                "bunkers_rm_u_ms", "bunkers_rm_v_ms"]
PRACTICAL = {"cape": 100.0, "cin": 25.0, "srh": 20.0, "sb_lcl_agl_m": 100.0, "pw_mm": 1.0, "lr": 0.2,
             "shear": 1.0, "bunkers": 1.0}


def practical(p):
    for k, v in PRACTICAL.items():
        if p.startswith(k) or k in p:
            return v
    return np.nan


def raob_table(P):
    cols = ["source", "qc_pass", "obs_psfc_suspect"] + [f"{e}_{p}" for e in ENG for p in TABLE]
    d = pd.read_parquet(P["pairs"] / "derived.parquet", columns=cols)
    d = d[(d.source == "raob") & d.qc_pass.astype(bool) & ~d.obs_psfc_suspect.fillna(False).astype(bool)]
    return d


def compare_rows(d):
    rows = []
    for p in TABLE:
        a, b = d[f"metpy_{p}"].to_numpy(float), d[f"sharplib_{p}"].to_numpy(float)
        subsets = [("all", np.isfinite(a) & np.isfinite(b))]
        if "cape" in p or "cin" in p:
            cp = p.replace("cin", "cape")
            big = (d[f"metpy_{cp}"].to_numpy(float) >= 100) | (d[f"sharplib_{cp}"].to_numpy(float) >= 100)
            subsets.append(("cape_ge100", subsets[0][1] & big))
        for sub, ok in subsets:
            x, y = a[ok], b[ok]
            if len(x) < 10:
                continue
            df = y - x
            thr = practical(p)
            rows.append(dict(param=p, subset=sub, n=len(x), mean_metpy=x.mean(), mean_sharplib=y.mean(),
                             mean_diff=df.mean(), median_diff=np.median(df), mad_diff=np.abs(df).mean(),
                             p95_abs_diff=np.percentile(np.abs(df), 95), practical_thr=thr,
                             pct_over_thr=100 * (np.abs(df) > thr).mean(),
                             rel_mean_diff_pct=100 * df.mean() / x.mean() if x.mean() else np.nan,
                             r=np.corrcoef(x, y)[0, 1] if np.std(x) > 0 and np.std(y) > 0 else np.nan))
    return pd.DataFrame(rows)


CAPES = ["mlcape", "mucape"]
MAG_BINS = [0, 1, 100, 500, 1000, 2000, 3000, np.inf]
MAG_LABELS = ["0", "1-100", "100-500", "500-1000", "1000-2000", "2000-3000", ">3000"]


def _pair(g, p):
    m, s = g[f"metpy_{p}"].to_numpy(float), g[f"sharplib_{p}"].to_numpy(float)
    ok = np.isfinite(m) & np.isfinite(s)
    return m[ok], s[ok], ok


def metpy_zero_mask(g):
    """MetPy MUCAPE = 0 while MetPy's own MLCAPE >= 100 J/kg and SHARPlib, given the same profile and the same MU
    search layer (from 100 m, D-022), finds MUCAPE >= 100: a MetPy failure. (Since D-022 the MU search excludes the
    screen level that the ML layer still averages in, so MU < ML alone is no longer proof of an error; the SHARPlib
    condition is what makes the flag.)"""
    return ((g["metpy_mucape"].to_numpy(float) == 0) & (g["metpy_mlcape"].to_numpy(float) >= 100)
            & (g["sharplib_mucape"].to_numpy(float) >= 100))


def distribution_rows(g, sample):
    rows = []
    for p in CAPES:
        m, s, _ = _pair(g, p)
        df = s - m
        q = np.percentile(df, [1, 5, 25, 50, 75, 95, 99])
        rows.append(dict(sample=sample, param=p, n=len(df), mean=df.mean(), sd=df.std(),
                         loa_lo=df.mean() - 1.96 * df.std(), loa_hi=df.mean() + 1.96 * df.std(),
                         p01=q[0], p05=q[1], p25=q[2], p50=q[3], p75=q[4], p95=q[5], p99=q[6], min=df.min(),
                         max=df.max(), n_absdiff_gt300=int((np.abs(df) > 300).sum()),
                         n_absdiff_gt1000=int((np.abs(df) > 1000).sum())))
    return rows


def cape_detail(P, cfg, r):
    """Detailed ML/MU CAPE statistics, SHARPlib − MetPy. r = QC-pass RAOB table (raob_table)."""
    out = {}
    cols = ["source", "point", "qc_pass", "obs_psfc_suspect", "icao", "regime"] + \
        [f"{e}_{p}" for e in ENG for p in CAPES] + [f"d_{e}_{p}" for e in ENG for p in CAPES]
    d = pd.read_parquet(P["pairs"] / "derived.parquet", columns=cols)
    d = d[d.qc_pass.astype(bool) & ~d.obs_psfc_suspect.fillna(False).astype(bool)]
    ro = d[d.source == "raob"]
    gi = d[(d.source == "grib") & (d.point == "interp")]
    bk = d[d.source == "bufkit"]
    bad = metpy_zero_mask(ro)
    out["distribution"] = pd.DataFrame(
        distribution_rows(ro, "RAOB") + distribution_rows(ro[~bad], "RAOB without MetPy-zero cases")
        + distribution_rows(gi, "GRIB interp forecasts"))
    rows = []
    for smp, g in (("RAOB", ro), ("GRIB interp forecasts", gi)):
        for p in CAPES:
            m, s, _ = _pair(g, p)
            om, os_ = (s > 0) & (m == 0), (m > 0) & (s == 0)
            rows.append(dict(sample=smp, param=p, n=len(m), pct_both_zero=100 * ((m == 0) & (s == 0)).mean(),
                             pct_only_sharplib_pos=100 * om.mean(), median_sharplib_when_only=np.median(s[om]) if om.any() else np.nan,
                             p95_sharplib_when_only=np.percentile(s[om], 95) if om.any() else np.nan,
                             pct_only_metpy_pos=100 * os_.mean(), max_metpy_when_only=m[os_].max() if os_.any() else np.nan))
    out["zero_agreement"] = pd.DataFrame(rows)
    rows = []
    for smp, g in (("RAOB", ro), ("GRIB interp forecasts", gi)):
        for p in CAPES:
            m, s, _ = _pair(g, p)
            k = (m > 0) & (s > 0)
            m, s = m[k], s[k]
            df = s - m
            rel = 100 * df / ((m + s) / 2)
            rows.append(dict(sample=smp, param=p, n=len(m), mean_abs=np.abs(df).mean(), median_abs=np.median(np.abs(df)),
                             rel_median_pct=np.median(rel), rel_p25_pct=np.percentile(rel, 25),
                             rel_p75_pct=np.percentile(rel, 75), pct_rel_gt5=100 * (np.abs(rel) > 5).mean(),
                             pct_rel_gt10=100 * (np.abs(rel) > 10).mean(), pct_rel_gt25=100 * (np.abs(rel) > 25).mean(),
                             pct_sharplib_higher=100 * (df > 0).mean(), r=np.corrcoef(m, s)[0, 1]))
    out["both_positive"] = pd.DataFrame(rows)
    rows = []
    for p in CAPES:
        m, s, _ = _pair(ro, p)
        mid, df = (m + s) / 2, s - m
        k = np.digitize(mid, MAG_BINS) - 1
        for i, lab in enumerate(MAG_LABELS):
            x = df[k == i]
            if len(x) == 0:
                continue
            mm = mid[k == i].mean()
            rows.append(dict(param=p, bin=lab, n=len(x), mean=x.mean(), median=np.median(x), mean_abs=np.abs(x).mean(),
                             p95_abs=np.percentile(np.abs(x), 95), rel_mean_pct=100 * x.mean() / mm if mm > 0 else np.nan,
                             pct_absdiff_gt100=100 * (np.abs(x) > 100).mean()))
    out["by_magnitude"] = pd.DataFrame(rows)
    thr = cape_thr(cfg)
    rows = []
    for p in CAPES:
        m, s, _ = _pair(ro, p)
        a, b = m >= thr, s >= thr
        rows.append(dict(param=p, threshold=thr, n=len(m), both_above=int((a & b).sum()), metpy_only=int((a & ~b).sum()),
                         sharplib_only=int((~a & b).sum()), agreement_pct=100 * (a == b).mean()))
    out["threshold"] = pd.DataFrame(rows)
    rows = []
    for p in CAPES:
        em, es = gi[f"d_metpy_{p}"], gi[f"d_sharplib_{p}"]
        ok = em.notna() & es.notna()
        em, es = em[ok], es[ok]
        ch = es - em
        rows.append(dict(param=p, n=int(ok.sum()), bias_metpy=em.mean(), bias_sharplib=es.mean(), mae_metpy=em.abs().mean(),
                         mae_sharplib=es.abs().mean(), err_change_median=ch.median(), err_change_p05=ch.quantile(.05),
                         err_change_p95=ch.quantile(.95), pct_err_change_gt100=100 * (ch.abs() > 100).mean(),
                         pct_sign_flip=100 * ((np.sign(em) != np.sign(es)) & (em.abs() > 50)).mean()))
    out["verification"] = pd.DataFrame(rows)
    rows = []
    for reg, g in ro.groupby("regime"):
        row = {"regime": reg, "n": len(g)}
        for p in CAPES:
            m, s, _ = _pair(g, p)
            df = s - m
            row.update({f"{p}_mean": df.mean(), f"{p}_median": np.median(df) if len(df) else np.nan,
                        f"{p}_pct_gt100": 100 * (np.abs(df) > 100).mean() if len(df) else np.nan})
        rows.append(row)
    out["by_regime"] = pd.DataFrame(rows)
    rows = []
    for smp, g in (("RAOB", ro), ("GRIB interp forecasts", gi), ("BUFKIT forecasts", bk)):
        b = metpy_zero_mask(g)
        top = g[b].icao.astype(str).value_counts().head(6)
        rows.append(dict(sample=smp, n=len(g), n_metpy_zero=int(b.sum()), pct=100 * b.mean(),
                         sites=", ".join(f"{k} {v}" for k, v in top.items())))
    out["metpy_zero"] = pd.DataFrame(rows)
    for k, v in out.items():
        v.to_csv(P["tab"] / f"engine_cape_{k}.csv", index=False)
    return out


def unit(p):
    return FD.PARAMS[p][1]


def scatter_fig(d, cmp, meta, od, bland=False):
    nc = 4
    nr = int(np.ceil(len(SHOW) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(3.4 * nc, 3.3 * nr + 0.9), squeeze=False)
    for ax, p in zip(axs.flat, SHOW):
        x, y = d[f"metpy_{p}"].to_numpy(float), d[f"sharplib_{p}"].to_numpy(float)
        ok = np.isfinite(x) & np.isfinite(y)
        x, y = x[ok], y[ok]
        name, u = FD.PARAMS[p]
        if bland:
            mx, df = (x + y) / 2, y - x
            ax.hexbin(mx, df, gridsize=45, bins="log", cmap="Blues", mincnt=1, linewidths=0)
            ax.axhline(0, color="#888888", lw=0.8)
            ax.set_xlabel(f"mean of the two ({u})", fontsize=8)
            ax.set_ylabel(f"SHARPlib − MetPy ({u})", fontsize=8)
        else:
            lo, hi = np.nanpercentile(np.r_[x, y], [0.1, 99.9])
            ax.hexbin(x, y, gridsize=45, bins="log", cmap="Blues", mincnt=1, linewidths=0,
                      extent=(lo, hi, lo, hi))
            ax.plot([lo, hi], [lo, hi], color="#888888", lw=0.8)
            ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
            ax.set_xlabel(f"MetPy ({u})", fontsize=8); ax.set_ylabel(f"SHARPlib ({u})", fontsize=8)
        c = cmp[(cmp.param == p) & (cmp.subset == "all")].iloc[0]
        ax.set_title(name, fontsize=10)
        ax.text(0.03, 0.97, f"n={int(c.n)}\nmean diff {c.mean_diff:+.1f}\nmedian {c.median_diff:+.1f}"
                + ("" if bland else f"\nr={c.r:.3f}"), transform=ax.transAxes, va="top", fontsize=7.5, color=TEXT2)
        ax.tick_params(labelsize=7)
    for ax in axs.flat[len(SHOW):]:
        ax.set_visible(False)
    H = fig.get_figheight()
    fig.subplots_adjust(top=1 - 0.85 / H, bottom=0.55 / H, left=0.06, right=0.99, hspace=0.42, wspace=0.32)
    title = ("Difference vs magnitude: SHARPlib − MetPy" if bland else "SHARPlib vs MetPy") + \
        ", observed soundings (QC-pass)"
    fig.text(0.01, 1 - 0.32 / H, title, fontsize=12, fontweight="bold", va="bottom")
    fig.text(0.01, 1 - 0.55 / H, "Same 100-m profiles and settings in both packages. Hexbin colour = log count. "
             "Both use virtual-temperature buoyancy; they differ in moist ascent, LFC/EL choice, MU search and Bunkers "
             "motion (SRH). CIN is negative.",
             fontsize=8, color=TEXT2, va="bottom")
    stamp(fig, meta, y=0.0)
    out = od / ("engine_blandaltman.png" if bland else "engine_scatter.png")
    fig.savefig(out); plt.close(fig)
    return out


def bias_table(d, conv_col):
    rows = []
    g0 = d[(d.source == "grib") & (d.point2 == "interp")]
    for sub, g1 in (("all", g0), ("conv", g0[g0[conv_col]])):
        for L, g in g1.groupby("lead_h"):
            for p in SHOW:
                em, es = g[f"d_metpy_{p}"].to_numpy(float), g[f"d_sharplib_{p}"].to_numpy(float)
                ok = np.isfinite(em) & np.isfinite(es)          # identical sample for both engines
                if ok.sum() < 30:
                    continue
                day = g.day.to_numpy()[ok]
                for e, x in (("metpy", em[ok]), ("sharplib", es[ok])):
                    lo, hi = FD.boot_ci(x, day)
                    rows.append(dict(subset=sub, lead_h=L, param=p, engine=e, n=int(ok.sum()), bias=x.mean(),
                                     ci_lo=lo, ci_hi=hi, mae=np.abs(x).mean()))
    return pd.DataFrame(rows)


def bias_fig(bt, sub, sub_label, meta, od):
    b0 = bt[bt.subset == sub]
    if b0.empty:
        return None
    nc = 4
    nr = int(np.ceil(len(SHOW) / nc))
    fig, axs = plt.subplots(nr, nc, figsize=(3.4 * nc, 2.9 * nr + 1.0), squeeze=False, sharex=True)
    for ax, p in zip(axs.flat, SHOW):
        for k, e in enumerate(ENG):
            r = b0[(b0.param == p) & (b0.engine == e)].sort_values("lead_h")
            ax.errorbar(r.lead_h + (k - 0.5) * 0.9, r.bias, yerr=[r.bias - r.ci_lo, r.ci_hi - r.bias],
                        color=ENG_COLOR[e], lw=1.6, marker="o", ms=3.5, capsize=2, label=ENG_LABEL[e])
        ax.axhline(0, color="#888888", lw=0.8)
        ax.set_title(f"{FD.PARAMS[p][0]} bias ({unit(p)})", fontsize=9)
        ax.set_xticks(GRIB_LEADS); ax.tick_params(labelsize=7)
    for ax in axs.flat[len(SHOW):]:
        ax.set_visible(False)
    for ax in axs.flat[max(0, len(SHOW) - nc):len(SHOW)]:      # lowest used panel of each column (sharex hides its labels)
        ax.tick_params(labelbottom=True)
        ax.set_xlabel("Lead (h)")
    H = fig.get_figheight()
    fig.subplots_adjust(top=1 - 1.1 / H, bottom=0.55 / H, left=0.06, right=0.99, hspace=0.35, wspace=0.3)
    h, lab = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, loc="upper left", ncol=2, fontsize=8.5, frameon=False, bbox_to_anchor=(0.005, 1 - 0.58 / H))
    n = int(b0.n.max())
    fig.text(0.01, 1 - 0.3 / H, f"Model − obs bias by package, GRIB interp: {sub_label}", fontsize=12,
             fontweight="bold", va="bottom")
    fig.text(0.30, 1 - 0.62 / H, f"Each package computes both the forecast and the observed value; identical samples "
             f"(max n {n}). Bars = 95% day-block CI.", fontsize=8, color=TEXT2, va="bottom")
    stamp(fig, meta, y=0.0)
    out = od / f"engine_bias_{sub}.png"
    fig.savefig(out); plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    parse_args_common(ap)
    a = ap.parse_args()
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    import pyarrow.parquet as pq
    names = pq.read_schema(P["pairs"] / "derived.parquet").names
    if not all(f"{e}_mlcape" in names for e in ENG):
        print("[fig_engines] derived.parquet has no metpy_/sharplib_ columns (derived_engines.use is not 'both'); "
              "skipped")
        return
    meta = load_json(P["work"] / "reduce_meta.json")
    od = P["fig"] / "derived"; od.mkdir(exist_ok=True)
    r = raob_table(P)
    cmp = compare_rows(r)
    cmp.to_csv(P["tab"] / "engine_comparison.csv", index=False)
    cape_detail(P, cfg, r)
    made = [scatter_fig(r, cmp, meta, od), scatter_fig(r, cmp, meta, od, bland=True)]
    d = FD.load(P, cfg)
    thr = cape_thr(cfg)
    conv = f"sub_any_mucape_ge{thr:g}"
    bt = bias_table(d, conv)
    bt.to_csv(P["tab"] / "engine_bias.csv", index=False)
    made += [bias_fig(bt, "all", "all QC-pass soundings", meta, od),
             bias_fig(bt, "conv", f"convective environments (RAOB or forecast MUCAPE ≥ {thr:g} J/kg, MetPy)",
                      meta, od)]
    print(f"[fig_engines] {len(r)} RAOBs compared, {len(bt)} bias rows, {len([m for m in made if m])} figures")


if __name__ == "__main__":
    main()
