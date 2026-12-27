"""Stage 4b: turn the reduced sums (reduce_pairs.py) into tidy statistics tables.

Outputs (work dir = profile analysis_work_dir, CSV copies of the small ones in <outputs_dir>/analysis/tables):
  stats_<family>.parquet  one row per cell with n, bias, MAE, RMSE, SD, Wilcoxon p (D-502), day-block bootstrap
                          95% CI of the bias + its SE, effective sample size n_eff = SD^2 / SE^2 (D-501), n_days
  layer_stats.parquet     per-sounding layer means -> same statistics by stratum (exact Wilcoxon, D-505)
  station_layer_stats.parquet  per station (maps)
  breakpoints.csv         before/after tests of the configured breakpoints (D-506)
"""
from __future__ import annotations

import argparse

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

from an_common import (MIN_DAYS_CI, PHASE_NAMES, GRIB_LEADS, LAYER_NAMES, NVL, VL, day_block_bootstrap, day_weights, load_json,
                       parse_args_common, paths, save_json, wilcoxon_from_hist)

B = 1000
ALPHA = 0.05


def daily_matrices(work, fam, dates, lo, hi):
    """Sparse (ndays, hi-lo) matrices of per-day n and sum for cells [lo, hi)."""
    rows, cols, nv, sv = [], [], [], []
    for d, date in enumerate(dates):
        f = work / "daily" / f"{fam}_{date}.npz"
        if not f.exists():
            continue
        z = np.load(f)
        idx = z["idx"]
        m = (idx >= lo) & (idx < hi)
        rows.append(np.full(m.sum(), d, np.int32)); cols.append(idx[m] - lo)
        nv.append(z["n"][m]); sv.append(z["s"][m])
    shape = (len(dates), hi - lo)
    if not rows:
        z = sp.csc_matrix(shape, dtype=np.float32)
        return z, z
    r, c = np.concatenate(rows), np.concatenate(cols)
    N = sp.csc_matrix((np.concatenate(nv), (r, c)), shape=shape, dtype=np.float32)
    S = sp.csc_matrix((np.concatenate(sv), (r, c)), shape=shape, dtype=np.float32)
    return N, S


def basic(tot):
    n = tot[0]
    with np.errstate(invalid="ignore", divide="ignore"):
        bias = tot[1] / n
        mae = tot[3] / n
        rmse = np.sqrt(tot[2] / n)
        sd = np.sqrt(np.maximum(tot[2] / n - bias ** 2, 0) * n / np.maximum(n - 1, 1))
    return n, bias, mae, rmse, sd


def summarize_family(name, meta, work, W, chunk=150000):
    f = meta["families"][name]
    shape = f["shape"]
    dims = f["dims"]
    tot = np.load(work / f"tot_{name}.npy")
    hist = np.load(work / f"hist_{name}.npy")
    ncell = tot.shape[1]
    n, bias, mae, rmse, sd = basic(tot)
    p = np.full(ncell, np.nan)
    for a in range(0, ncell, 100000):                 # chunked: the float64 work arrays are large
        p[a:a + 100000] = wilcoxon_from_hist(hist[a:a + 100000])[0]
    del hist
    lo = np.full(ncell, np.nan); hi = np.full(ncell, np.nan); se = np.full(ncell, np.nan)
    ndays = np.zeros(ncell, np.int32)
    has = np.flatnonzero(n > 0)
    for a in range(0, ncell, chunk):
        b = min(a + chunk, ncell)
        if not ((has >= a) & (has < b)).any():
            continue
        N, S = daily_matrices(work, name, meta["dates"], a, b)
        ndays[a:b] = np.diff(N.indptr)
        keep = np.flatnonzero(np.asarray(N.sum(0)).ravel() > 0)
        if len(keep):
            l_, h_, s_ = day_block_bootstrap(S[:, keep], N[:, keep], W)
            lo[a + keep], hi[a + keep], se[a + keep] = l_, h_, s_
    few = ndays < MIN_DAYS_CI
    lo[few] = hi[few] = se[few] = np.nan
    # decode cell index -> labels
    idx = has
    rem = idx.copy()
    cols = {}
    sizes = shape
    strides = np.cumprod([1] + sizes[::-1][:-1])[::-1]
    dim_names = [d[0] for d in dims] + ["vl"]
    for k, dn in enumerate(dim_names):
        code = (rem // strides[k]) % sizes[k]
        cols[dn] = code
    out = pd.DataFrame({"cell": idx})
    for dn, labels in dims:
        code = cols[dn]
        if dn in ("pl",):
            lab = np.array([tuple(x) for x in labels], dtype=object)
            out["source"] = [labels[c][0] for c in code]
            out["point"] = [labels[c][1] for c in code]
            out["lead_h"] = np.array([labels[c][2] for c in code], np.int16)
        elif dn == "stratum":
            out["stratum"] = [labels[c][0] for c in code]
            out["value"] = [labels[c][1] for c in code]
        elif dn == "lead":
            out["lead_h"] = np.array([labels[c] for c in code], np.int16)
        else:
            out[dn] = [labels[c] for c in code]
    vl = cols["vl"]
    out["vtype"] = [VL[c][0] for c in vl]
    out["variable"] = [VL[c][1] for c in vl]
    out["level"] = np.array([VL[c][2] for c in vl], np.int16)
    for k, v in dict(n=n, bias=bias, mae=mae, rmse=rmse, sd=sd, p_wilcoxon=p, ci_lo=lo, ci_hi=hi,
                     se_boot=se, n_days=ndays).items():
        out[k] = v[idx]
    with np.errstate(invalid="ignore", divide="ignore"):
        out["n_eff"] = np.minimum((out.sd / out.se_boot) ** 2, out.n)
    out["sig_wilcoxon"] = out.p_wilcoxon < ALPHA
    out["sig_boot"] = (out.ci_lo > 0) | (out.ci_hi < 0)
    out["sig_both"] = out.sig_wilcoxon & out.sig_boot
    for c in ("source", "point", "vtype", "variable", "stratum", "value", "conv", "comp", "series"):
        if c in out:
            out[c] = out[c].astype("category")
    out.drop(columns="cell").to_parquet(work / f"stats_{name}.parquet", index=False)
    return out


def combine_conv(work, meta, name):
    """Families split by the model convective flag get an extra conv='all' slice (= off + on), built by
    summing the sums - exact, no re-read of the error tables."""
    f = meta["families"][name]
    if f["dims"][0][0] != "conv" or "all" in f["dims"][0][1]:
        return
    tot = np.load(work / f"tot_{name}.npy"); hist = np.load(work / f"hist_{name}.npy")
    half = tot.shape[1] // 2
    np.save(work / f"tot_{name}.npy", np.concatenate([tot, tot[:, :half] + tot[:, half:]], 1))
    np.save(work / f"hist_{name}.npy", np.concatenate([hist, hist[:half] + hist[half:]], 0))
    for date in meta["dates"]:
        fp = work / "daily" / f"{name}_{date}.npz"
        if not fp.exists():
            continue
        z = np.load(fp)
        idx, n, s = z["idx"], z["n"], z["s"]
        j = np.where(idx >= half, idx - half, idx)
        u, inv = np.unique(j, return_inverse=True)
        n2 = np.bincount(inv, n).astype(np.float32); s2 = np.bincount(inv, s).astype(np.float32)
        np.savez(fp, idx=np.concatenate([idx, u + 2 * half]).astype(np.int32),
                 n=np.concatenate([n, n2]), s=np.concatenate([s, s2]))
    f["dims"][0][1] = f["dims"][0][1] + ["all"]
    f["shape"][0] += 1


# --------------------------------------------------------------------------- layer table
def load_layers(work, meta, cols=None, filters=None):
    files = sorted((work / "layers").glob("*.parquet"))
    if not files:
        return pd.DataFrame()
    df = pd.concat([pd.read_parquet(f, columns=cols, filters=filters) for f in files], ignore_index=True)
    return df


def attach(df, meta, regimes):
    """Decode the compact layer-table codes into (categorical) labels and join the observed regime."""
    pl = meta["layer_pl"]
    cat = lambda codes, labels: pd.Categorical.from_codes(np.asarray(codes, np.int64), categories=labels)
    src_l = sorted({x[0] for x in pl}); pt_l = sorted({x[1] for x in pl})
    df["source"] = cat([src_l.index(pl[i][0]) for i in range(len(pl))], src_l)[df.pl.to_numpy()]
    df["point"] = cat([pt_l.index(pl[i][1]) for i in range(len(pl))], pt_l)[df.pl.to_numpy()]
    df["lead_h"] = np.array([x[2] for x in pl], np.int16)[df.pl.to_numpy()]
    df["variable"] = cat(df["var"].to_numpy(), meta["var_all"])
    df["layer_name"] = cat(df["layer"].to_numpy(), LAYER_NAMES)
    df["day"] = (df.nt_min // 1440).astype(np.int32)
    ud = np.unique(df.day.to_numpy())
    months = pd.to_datetime(ud.astype(np.int64) * 86400, unit="s").strftime("%Y-%m")
    mlab = sorted(set(months))
    mcode = np.array([mlab.index(m) for m in months])
    df["month"] = cat(mcode[np.searchsorted(ud, df.day.to_numpy())], mlab)
    hours = meta["hours"] + ["?"]
    h = df.hour.to_numpy().astype(np.int64)
    df["hour_class"] = cat(np.where(h < 0, len(meta["hours"]), h), hours)
    if regimes is not None and len(regimes):
        df = df.merge(regimes, on=["wmo", "nt_min"], how="left")
    else:
        df["regime"] = "unknown"
    df["regime"] = df["regime"].fillna("unknown").astype("category")
    return df


def group_stats(df, keys, W, day0):
    """Per-group statistics on per-sounding values, vectorised (one pass, no Python loop over groups).

    Wilcoxon signed-rank (zeros dropped, average ranks for ties, normal approximation with tie correction - the
    same test as scipy's for n > 50), and the day-block bootstrap CI of the mean using the global day weights W
    (D-501)."""
    from scipy.stats import norm
    if df.empty:
        return pd.DataFrame()
    gb = df.groupby(keys, observed=True, sort=True)
    g = gb.ngroup().to_numpy()
    lab = gb.size().reset_index().drop(columns=0)
    ng = len(lab)
    e = df.err.to_numpy(np.float64)
    n = np.bincount(g, minlength=ng).astype(float)
    s1 = np.bincount(g, e, minlength=ng); s2 = np.bincount(g, e * e, minlength=ng)
    sa = np.bincount(g, np.abs(e), minlength=ng)
    out = lab.copy()
    out["n"] = n.astype(int)
    with np.errstate(invalid="ignore", divide="ignore"):
        out["bias"] = s1 / n; out["mae"] = sa / n; out["rmse"] = np.sqrt(s2 / n)
        out["sd"] = np.sqrt(np.maximum(s2 / n - (s1 / n) ** 2, 0) * n / np.maximum(n - 1, 1))
    out["median"] = pd.Series(e).groupby(g).median().reindex(range(ng)).to_numpy()
    # Wilcoxon
    nz = e != 0
    t = pd.DataFrame({"g": g[nz], "a": np.abs(e[nz]).astype(np.float32), "pos": e[nz] > 0})
    t["r"] = t.groupby("g").a.rank(method="average")
    nn = np.bincount(t.g, minlength=ng).astype(float)
    wp = np.bincount(t.g, t.r * t.pos, minlength=ng)
    ties = t.groupby(["g", "a"]).size()
    tc = ((ties.to_numpy().astype(float) ** 3 - ties.to_numpy()) / 48.0)
    tcorr = np.bincount(ties.index.get_level_values(0).to_numpy(), tc, minlength=ng)
    var = nn * (nn + 1) * (2 * nn + 1) / 24.0 - tcorr
    with np.errstate(invalid="ignore", divide="ignore"):
        z = (wp - nn * (nn + 1) / 4.0) / np.sqrt(var)
    out["p_wilcoxon"] = np.where(nn >= 10, 2 * norm.sf(np.abs(z)), np.nan)
    # day-block bootstrap
    d = df.day.to_numpy() - day0
    N = sp.csc_matrix((np.ones(len(e), np.float32), (d, g)), shape=(W.shape[0], ng))
    S = sp.csc_matrix((e.astype(np.float32), (d, g)), shape=(W.shape[0], ng))
    N.sum_duplicates(); S.sum_duplicates()
    out["n_days"] = np.diff(N.indptr)
    lo, hi, se = day_block_bootstrap(S, N, W)
    few = out.n_days.to_numpy() < MIN_DAYS_CI
    lo[few] = hi[few] = se[few] = np.nan
    out["ci_lo"], out["ci_hi"], out["se_boot"] = lo, hi, se
    with np.errstate(invalid="ignore", divide="ignore"):
        out["n_eff"] = np.minimum((out.sd / out.se_boot) ** 2, out.n)
    out["sig_wilcoxon"] = out.p_wilcoxon < ALPHA
    out["sig_boot"] = (out.ci_lo > 0) | (out.ci_hi < 0)
    return out


def boot_diff(e1, d1, e2, d2, B_=1000, seed=2):
    """Day-block bootstrap CI of mean(e2) - mean(e1), days resampled independently on each side."""
    rng = np.random.default_rng(seed)
    def reps(e, d):
        u, inv = np.unique(d, return_inverse=True)
        s = np.bincount(inv, e); n = np.bincount(inv).astype(float)
        idx = rng.integers(0, len(u), (B_, len(u)))
        return s[idx].sum(1) / n[idx].sum(1)
    if len(np.unique(d1)) < MIN_DAYS_CI or len(np.unique(d2)) < MIN_DAYS_CI:
        return np.nan, np.nan
    diff = reps(e2, d2) - reps(e1, d1)
    return tuple(np.percentile(diff, [2.5, 97.5]))


def layer_analyses(work, P, meta, pairs_dir):
    # day index = position in the list of valid dates (same resampling units as the dense families)
    dnum = np.array([pd.Timestamp(d).value // 10**9 // 86400 for d in meta["dates"]])
    lut = np.full(dnum.max() - dnum.min() + 1, -1, np.int64); lut[dnum - dnum.min()] = np.arange(len(dnum))
    W = day_weights(len(dnum), B)
    day0 = 0
    regimes = None
    rp = pairs_dir / "regimes.parquet"
    if rp.exists():
        r = pd.read_parquet(rp, columns=["wmo", "nominal_time", "regime"])
        regimes = pd.DataFrame({"wmo": r.wmo.astype(np.int32),
                                "nt_min": (pd.to_datetime(r.nominal_time, utc=True).astype("int64") // 60 // 10**9)
                                .astype(np.int32), "regime": r.regime}).drop_duplicates(["wmo", "nt_min"])
    all_strat, all_stn, all_bp = [], [], []
    bps = [pd.Timestamp(b) for b in meta["breakpoints"]]
    for vi, var in enumerate(meta["var_all"]):
        df = load_layers(work, meta, filters=[("var", "==", vi)])
        if df.empty:
            continue
        df = attach(df, meta, regimes)
        df["cday"] = df.day
        df["day"] = lut[np.clip(df.day.to_numpy() - dnum.min(), 0, len(lut) - 1)]
        base = ["source", "point", "lead_h", "variable", "layer_name"]
        q = df[df.qc_pass]
        # strata (one at a time)
        parts = [group_stats(q, base, W, day0).assign(stratum="all", value="all")]
        for s, col in [("hour", "hour_class"), ("month", "month"), ("regime", "regime"), ("segment", "seg"),
                       ("phase", "phase"), ("conv", "model_conv")]:
            g = group_stats(q, base + [col], W, day0).rename(columns={col: "value"}).assign(stratum=s)
            if s == "segment":
                g["value"] = "S" + (g.value.astype(int) + 1).astype(str)
            if s == "phase":
                g["value"] = np.array(PHASE_NAMES, dtype=object)[g.value.astype(int).to_numpy()]
            if s == "conv":
                g["value"] = np.where(g.value.astype(bool), "on", "off")
            parts.append(g)
        if "mapq" in q:   # D-011 sensitivity: without the 'fair' BUFKIT sites
            fair = meta.get("mapq", ["good", "fair"]).index("fair")
            parts.append(group_stats(q[q.mapq != fair], base, W, day0).assign(stratum="bkmap", value="good_only"))
        parts.append(group_stats(df, base, W, day0).assign(stratum="qc", value="all"))
        parts.append(group_stats(df[~df.qc_pass], base, W, day0).assign(stratum="qc", value="fail"))
        all_strat.append(pd.concat(parts, ignore_index=True))
        # stations (maps): main points only
        sel = q[((q.source == "grib") & q.point.isin(["interp", "near1"])) | (q.source == "bufkit")]
        all_stn.append(group_stats(sel, ["wmo"] + base, W, day0))
        # breakpoints: full-sample and +-21-day window (init-time segments)
        for bi, bp in enumerate(bps):
            bday = bp.value // 10**9 // 86400
            for win in (None, 21):
                for k, g in q.groupby(base, observed=True):
                    before = g[g.seg <= bi]; after = g[g.seg > bi]
                    if win:
                        before = before[before.cday >= bday - win]; after = after[after.cday < bday + win]
                    if len(before) < 20 or len(after) < 20:
                        continue
                    lo, hi = boot_diff(before.err.to_numpy(), before.day.to_numpy(),
                                       after.err.to_numpy(), after.day.to_numpy())
                    r = dict(zip(base, k))
                    r.update(breakpoint=str(bp.date()), window_days=win or "all", n_before=len(before),
                             n_after=len(after), bias_before=before.err.mean(), bias_after=after.err.mean(),
                             diff=after.err.mean() - before.err.mean(), diff_ci_lo=lo, diff_ci_hi=hi,
                             p_mannwhitney=stats.mannwhitneyu(before.err, after.err).pvalue)
                    all_bp.append(r)
        del df, q
    strat = pd.concat(all_strat, ignore_index=True) if all_strat else pd.DataFrame()
    stn = pd.concat(all_stn, ignore_index=True) if all_stn else pd.DataFrame()
    bpd = pd.DataFrame(all_bp)
    if len(bpd):
        bpd["sig_boot"] = (bpd.diff_ci_lo > 0) | (bpd.diff_ci_hi < 0)
    strat.to_parquet(work / "layer_stats.parquet", index=False)
    stn.to_parquet(work / "station_layer_stats.parquet", index=False)
    strat.to_csv(P["tab"] / "layer_stats.csv", index=False, float_format="%.4g")
    stn.to_csv(P["tab"] / "station_layer_stats.csv", index=False, float_format="%.4g")
    bpd.to_csv(P["tab"] / "breakpoint_tests.csv", index=False, float_format="%.4g")
    return strat, stn, bpd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parse_args_common(ap)
    ap.add_argument("--layers-only", action="store_true", help="skip the dense families (testing)")
    a = ap.parse_args()
    cfg, P = paths(a.pairs_dir, a.out_dir, a.work_dir, a.report_dir, a.obs_dir)
    work = P["work"]
    meta = load_json(work / "reduce_meta.json")
    W = day_weights(len(meta["dates"]), B)
    for name in list(meta["families"]):
        combine_conv(work, meta, name)
    save_json(meta, work / "reduce_meta.json")
    for name in ([] if a.layers_only else meta["families"]):
        out = summarize_family(name, meta, work, W)
        print(f"[summarize] {name}: {len(out)} non-empty cells", flush=True)
    strat, stn, bpd = layer_analyses(work, P, meta, P["pairs"])
    print(f"[summarize] layer stats {len(strat)} rows, station stats {len(stn)}, breakpoint tests {len(bpd)}")


if __name__ == "__main__":
    main()
