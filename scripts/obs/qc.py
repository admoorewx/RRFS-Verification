#!/usr/bin/env python
"""Per-sounding QC flags for UWyo RAOBs (decision D-007: flag, never delete).

Reads  data/processed/obs/soundings.parquet/*.parquet and soundings_meta.parquet (from parse_uwyo.py)
Writes data/processed/obs/_qc_parts/{YYYYMM}_{WMO}.parquet (cache; rebuilt when the level file is newer)
       data/processed/obs/soundings_meta.parquet   (meta + qc_* columns, rewritten in place)
       data/processed/obs/qc_summary.csv           (count and percent flagged per flag)
All thresholds come from config.yaml obs.qc (rationale: logbook D-110..D-118).

Flag groups
  data problems   : qc_partial, qc_gap, qc_low_trunc, qc_superadiabatic, qc_temp_spike, qc_dwpt_spike,
                    qc_wind_bad, qc_sfc_bad, qc_time_bad, qc_duplicate
  environment     : qc_deep_sat, qc_ascent_anom (proxies for convective / heavy-precipitation contamination)
  qc_data_ok = no data-problem flag; qc_env_ok = no environment flag; qc_pass = both.
"""
from __future__ import annotations

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.common.config import load_config, project_path  # noqa: E402

DATA_FLAGS = ["qc_partial", "qc_gap", "qc_low_trunc", "qc_superadiabatic", "qc_temp_spike", "qc_dwpt_spike",
              "qc_wind_bad", "qc_sfc_bad", "qc_time_bad", "qc_duplicate"]
ENV_FLAGS = ["qc_deep_sat", "qc_ascent_anom"]


# ----------------------------------------------------------------------------- helpers
def runs(mask: np.ndarray):
    """(start, end_inclusive) index pairs of True runs."""
    if not mask.any():
        return []
    d = np.diff(np.r_[0, mask.astype(np.int8), 0])
    return list(zip(np.where(d == 1)[0], np.where(d == -1)[0] - 1))


def max_run_depth(mask, z, merge_gap_m=0.0):
    """Largest height depth spanned by a run of True (runs separated by < merge_gap_m are merged)."""
    rr = runs(mask)
    if not rr:
        return 0.0, np.nan
    merged = [list(rr[0])]
    for s, e in rr[1:]:
        if z[s] - z[merged[-1][1]] < merge_gap_m:
            merged[-1][1] = e
        else:
            merged.append([s, e])
    depths = [(float(np.nanmax(z[s:e + 1]) - np.nanmin(z[s:e + 1])), z[s]) for s, e in merged]
    d, base = max(depths)
    return float(d), float(base)


def esat_w(t):
    return 6.112 * np.exp(17.67 * t / (t + 243.5))


def esat_i(t):
    return 6.112 * np.exp(22.46 * t / (t + 272.62))


def rolling_median(x, w):
    return pd.Series(x).rolling(w, center=True, min_periods=max(3, w // 3)).median().to_numpy()


def spikes(x, w, thr_abs, k_mad):
    """Points whose residual from a running median exceeds thr_abs AND k_mad robust SDs."""
    med = rolling_median(x, w)
    r = x - med
    mad = np.nanmedian(np.abs(r - np.nanmedian(r))) * 1.4826 if np.isfinite(r).any() else np.nan
    lim = max(thr_abs, k_mad * (mad if np.isfinite(mad) else 0))
    m = np.abs(r) > lim
    return m & np.isfinite(r), np.nanmax(np.abs(r)) if np.isfinite(r).any() else np.nan


# ----------------------------------------------------------------------------- one sounding
def qc_one(g: pd.DataFrame, low_res: bool, q: dict, stn_elev: float, stn_lat: float, stn_lon: float) -> dict:
    """low_res: mandatory/significant-level message -> skip spike, wind-jump and ascent tests, looser gap limit."""
    o = {"qc_low_res_tests_skipped": bool(low_res)}
    g = g.sort_values("obs_time", kind="stable")
    p = g["pres_hpa"].to_numpy(float)
    z = g["hght_agl_m"].to_numpy(float)
    t = g["temp_c"].to_numpy(float)
    td = g["dwpt_c"].to_numpy(float)
    rh = g["rh"].to_numpy(float)
    ws = g["wspd_ms"].to_numpy(float)
    wd = g["wdir_deg"].to_numpy(float)
    u, v = g["u_ms"].to_numpy(float), g["v_ms"].to_numpy(float)
    asc = g["ascent_rate_ms"].to_numpy(float)
    trop = p >= q["partial_top_hpa"]  # layer that must be complete (surface to 300 hPa)

    # --- partial profile
    o["qc_partial"] = bool(not (np.nanmin(p) <= q["partial_top_hpa"]))

    # --- vertical gaps (surface .. min(top, 300 hPa)) for T, Td, wind
    gaps = {}
    for name, val in (("temp", t), ("dwpt", td), ("wind", ws)):
        ok = np.isfinite(val) & trop & np.isfinite(z)
        zz = z[ok]
        gaps[name] = float(np.max(np.diff(zz))) if len(zz) > 1 else np.inf
        # include a gap from the last valid value up to the top of the checked layer
        ztop = np.nanmax(z[trop]) if trop.any() else np.nan
        if len(zz) and np.isfinite(ztop):
            gaps[name] = max(gaps[name], float(ztop - zz[-1]))
    o["max_gap_temp_m"], o["max_gap_dwpt_m"], o["max_gap_wind_m"] = gaps["temp"], gaps["dwpt"], gaps["wind"]
    gmax = q["lowres_gap_max_m"] if low_res else q["gap_max_m"]
    gwmax = max(q["lowres_gap_max_m"], q["gap_max_wind_m"]) if low_res else q["gap_max_wind_m"]
    o["qc_gap"] = bool(gaps["temp"] > gmax or gaps["dwpt"] > gmax or gaps["wind"] > gwmax)

    # --- truncated low: first valid T/Td/wind too high above the launch surface
    def first_z(val):
        ok = np.isfinite(val) & np.isfinite(z)
        return float(z[ok][0]) if ok.any() else np.inf
    o["first_valid_agl_m"] = max(first_z(t), first_z(td), first_z(ws))
    o["qc_low_trunc"] = bool(o["first_valid_agl_m"] > q["low_trunc_first_valid_agl_m"])

    # --- deep saturation (RH wrt water, or wrt ice where T<0), below 300 hPa
    sat = (rh >= q["sat_rh_pct"]) & trop          # flag uses RH over water (as specified)
    d, base = max_run_depth(sat, z, q["sat_merge_gap_m"])
    o["sat_max_depth_m"], o["sat_base_agl_m"] = d, base
    o["qc_deep_sat"] = bool(d > q["sat_depth_m"])
    rhi = np.where(t < 0, 100 * esat_w(td) / esat_i(t), np.nan)   # informational: ice-saturated depth too
    o["sat_ice_max_depth_m"] = max_run_depth(((rh >= q["sat_rh_pct"]) | (rhi >= q["sat_rh_pct"])) & trop, z,
                                             q["sat_merge_gap_m"])[0]

    # --- ascent-rate anomaly (updraft/downdraft) between min_agl and the top of the checked layer
    lay = trop & (z > q["ascent_min_agl_m"]) & (p >= q["ascent_top_hpa"]) & np.isfinite(asc)
    if lay.sum() > 30 and not low_res:
        med = np.nanmedian(asc[lay])
        an = np.where(lay, asc - med, 0.0)
        up_d, up_b = max_run_depth(an > q["ascent_anom_ms"], z)
        dn_d, dn_b = max_run_depth(an < -q["ascent_anom_ms"], z)
        neg_d, _ = max_run_depth(lay & (asc < 0), z)
        o["ascent_median_ms"] = float(med)
        o["ascent_max_pos_anom_ms"] = float(np.nanmax(an[lay]))
        o["ascent_max_neg_anom_ms"] = float(np.nanmin(an[lay]))
        o["ascent_anom_depth_m"] = max(up_d, dn_d)
        o["ascent_descent_depth_m"] = neg_d
        o["qc_ascent_anom"] = bool(max(up_d, dn_d) > q["ascent_anom_depth_m"] or neg_d > q["descent_depth_m"])
    else:
        o.update(ascent_median_ms=np.nan, ascent_max_pos_anom_ms=np.nan, ascent_max_neg_anom_ms=np.nan,
                 ascent_anom_depth_m=np.nan, ascent_descent_depth_m=np.nan, qc_ascent_anom=False)

    # --- superadiabatic layers above superadiabatic_min_agl_m (theta drop over a fixed depth)
    okt = np.isfinite(t) & np.isfinite(p) & np.isfinite(z) & (p >= q["superadiabatic_top_hpa"])
    o["max_theta_drop_k"] = 0.0
    o["qc_superadiabatic"] = False
    if okt.sum() > 10:
        zz, th = z[okt], (t[okt] + 273.15) * (1000.0 / p[okt]) ** 0.2857
        zz, idx = np.unique(zz, return_index=True)
        th = th[idx]
        dzl = q["superadiabatic_layer_m"]
        zg = np.arange(max(q["superadiabatic_min_agl_m"], zz[0]), zz[-1] - dzl, 25.0)
        if len(zg):
            th0 = np.interp(zg, zz, th)
            th1 = np.interp(zg + dzl, zz, th)
            drop = np.max(th0 - th1)
            o["max_theta_drop_k"] = float(drop)
            o["qc_superadiabatic"] = bool(drop > q["superadiabatic_theta_drop_k"])

    # --- T / Td spikes
    w = q["spike_window"]          # short window: only excursions of <= w//2 samples count as spikes
    ts, tmax = spikes(np.where(p >= q["spike_top_hpa"], t, np.nan), w, q["temp_spike_c"], q["spike_k_mad"])
    tdv = np.where((p >= q["dwpt_spike_top_hpa"]) & (t > q["dwpt_spike_min_temp_c"]), td, np.nan)
    ds, dmax = spikes(tdv, w, q["dwpt_spike_c"], q["spike_k_mad"])
    o["n_temp_spikes"], o["max_temp_resid_c"] = int(ts.sum()), float(tmax) if tmax == tmax else np.nan
    o["n_dwpt_spikes"], o["max_dwpt_resid_c"] = int(ds.sum()), float(dmax) if dmax == dmax else np.nan
    low = z <= q["spike_low_agl_m"]   # spikes right after launch are sensor-acclimation dropouts -> sfc flag
    o["n_dwpt_spikes_low"] = int((ds & low).sum())
    if low_res:
        ts[:], ds[:] = False, False
        o["n_temp_spikes"] = o["n_dwpt_spikes"] = o["n_dwpt_spikes_low"] = 0
    o["qc_temp_spike"] = bool((ts & ~low).sum() >= q["spike_min_count"])
    o["qc_dwpt_spike"] = bool((ds & ~low).sum() >= q["spike_min_count"])

    # --- errant winds: missing, jumps, constant runs, unrealistic speeds
    wl = (p >= q["wind_top_hpa"])
    frac_miss = float(np.mean(~np.isfinite(ws[wl]) | ~np.isfinite(wd[wl]))) if wl.any() else 1.0
    uj, vj = u.copy(), v.copy()
    ww = q["wind_jump_window"]
    um, vm = rolling_median(np.where(wl, uj, np.nan), ww), rolling_median(np.where(wl, vj, np.nan), ww)
    vres = np.hypot(uj - um, vj - vm)
    n_jump = 0 if low_res else int(np.nansum(vres > q["wind_jump_ms"]))
    okw = wl & np.isfinite(ws) & np.isfinite(wd) & (z > q["wind_const_min_agl_m"])
    const = np.zeros_like(okw)
    const[1:] = okw[1:] & okw[:-1] & (np.abs(np.diff(ws)) < 1e-6) & (np.abs(np.diff(wd)) < 1e-6)
    cdepth, _ = max_run_depth(const, z)
    o["wind_frac_missing"], o["n_wind_jumps"], o["wind_const_depth_m"] = frac_miss, n_jump, cdepth
    o["max_wspd_ms"] = float(np.nanmax(ws)) if np.isfinite(ws).any() else np.nan
    o["qc_wind_bad"] = bool(frac_miss > q["wind_max_frac_missing"] or n_jump >= q["wind_jump_min_count"]
                            or cdepth > q["wind_const_depth_m"]
                            or (o["max_wspd_ms"] == o["max_wspd_ms"] and o["max_wspd_ms"] > q["wind_max_ms"]))

    # --- surface data
    s = g.iloc[0]
    probs = []
    for c in ("pres_hpa", "temp_c", "dwpt_c", "wspd_ms", "wdir_deg"):
        if not np.isfinite(s[c]):
            probs.append(f"missing_{c}")
    if np.isfinite(stn_elev) and abs(s["hght_msl_m"] - stn_elev) > q["sfc_elev_tol_m"]:
        probs.append("elev_mismatch")
    if np.isfinite(stn_lat):
        dkm = 111.2 * np.hypot(s["lat"] - stn_lat, (s["lon"] - stn_lon) * np.cos(np.deg2rad(stn_lat)))
        if dkm > q["sfc_pos_tol_km"]:
            probs.append("launch_far_from_site")
    p_std = 1013.25 * (1 - 2.25577e-5 * s["hght_msl_m"]) ** 5.25588 if np.isfinite(s["hght_msl_m"]) else np.nan
    if np.isfinite(p_std) and np.isfinite(s["pres_hpa"]) and abs(s["pres_hpa"] - p_std) > q["sfc_pres_tol_hpa"]:
        probs.append("pres_vs_elev")
    if np.isfinite(s["temp_c"]) and not (q["sfc_temp_range_c"][0] <= s["temp_c"] <= q["sfc_temp_range_c"][1]):
        probs.append("temp_range")
    if np.isfinite(s["dwpt_c"]) and np.isfinite(s["temp_c"]) and s["dwpt_c"] > s["temp_c"] + 0.5:
        probs.append("td_gt_t")
    near = (z > 0) & (z <= q["sfc_jump_agl_m"]) & np.isfinite(t)
    if near.any() and np.isfinite(s["temp_c"]) and np.nanmax(np.abs(t[near] - s["temp_c"])) > q["sfc_temp_jump_c"]:
        probs.append("temp_jump_near_sfc")
    neard = (z > 0) & (z <= q["sfc_jump_agl_m"]) & np.isfinite(td)
    if neard.any() and np.isfinite(s["dwpt_c"]) and np.nanmax(np.abs(td[neard] - s["dwpt_c"])) > q["sfc_dwpt_jump_c"]:
        probs.append("dwpt_jump_near_sfc")
    if o["n_dwpt_spikes_low"] >= q["spike_min_count"] or (ts & low).sum() >= q["spike_min_count"]:
        probs.append("spike_near_sfc")
    o["sfc_problems"] = ";".join(probs)
    o["qc_sfc_bad"] = bool(probs)
    return o


def qc_group(args):
    key, lpath, mpart, out, q, stinfo = args
    lv = pd.read_parquet(lpath)
    meta = pd.read_parquet(mpart)
    lowres = dict(zip(zip(meta.wmo, meta.nominal_time), meta.get("low_res", pd.Series(False, index=meta.index))))
    rows = []
    for (wmo, nt), g in lv.groupby(["wmo", "nominal_time"], sort=False):
        e, la, lo = stinfo.get(wmo, (np.nan, np.nan, np.nan))
        r = qc_one(g, bool(lowres.get((wmo, nt), False)), q, e, la, lo)
        r["wmo"], r["nominal_time"] = wmo, nt
        rows.append(r)
    df = pd.DataFrame(rows)
    df.to_parquet(out, index=False)
    return key, len(df)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--procs", type=int, default=4)
    args = ap.parse_args()
    cfg = load_config()
    q = cfg["obs"]["qc"]
    proc = project_path(cfg["obs"].get("processed_dir", "data/processed/obs"))
    lev_dir, meta_dir, qc_dir = proc / "soundings.parquet", proc / "_meta_parts", proc / "_qc_parts"
    qc_dir.mkdir(exist_ok=True)
    st = pd.read_csv(project_path(cfg["stations_file"]), dtype={"wmo": str})
    stinfo = {r.wmo: (float(r.elev_m) if pd.notna(r.elev_m) else np.nan, r.lat, r.lon) for r in st.itertuples()}
    cfg_mtime = project_path("config/config.yaml").stat().st_mtime

    jobs = []
    for lp in sorted(lev_dir.glob("*.parquet")):
        out = qc_dir / lp.name
        if not args.force and out.exists() and out.stat().st_mtime >= max(lp.stat().st_mtime, cfg_mtime):
            continue
        jobs.append((lp.stem, lp, meta_dir / lp.name, out, q, stinfo))
    print(f"QC: {len(jobs)} groups to process", flush=True)
    with ProcessPoolExecutor(args.procs) as ex:
        for key, n in ex.map(qc_group, jobs, chunksize=4):
            pass

    meta = pd.read_parquet(proc / "soundings_meta.parquet")
    meta = meta[[c for c in meta.columns if not c.startswith("qc_") and c not in QC_EXTRA_COLS]]
    qc = pd.concat([pd.read_parquet(p) for p in sorted(qc_dir.glob("*.parquet"))], ignore_index=True)
    meta = meta.merge(qc, on=["wmo", "nominal_time"], how="left")

    # sounding-level flags that need the whole table
    meta["qc_time_bad"] = meta["launch_offset_min"].abs() > q["launch_offset_max_min"]
    lt = meta["launch_time"].dt.floor("min")
    meta["qc_duplicate"] = meta.duplicated(subset=["wmo"], keep=False) & meta.assign(_lt=lt).duplicated(
        subset=["wmo", "_lt"], keep=False)
    for f in DATA_FLAGS + ENV_FLAGS:
        meta[f] = meta[f].fillna(True).astype(bool)  # no QC result -> treat as failed
    meta["qc_data_ok"] = ~meta[DATA_FLAGS].any(axis=1)
    meta["qc_env_ok"] = ~meta[ENV_FLAGS].any(axis=1)
    meta["qc_pass"] = meta["qc_data_ok"] & meta["qc_env_ok"]
    meta.to_parquet(proc / "soundings_meta.parquet", index=False)

    n = len(meta)
    summ = [{"flag": f, "group": "data" if f in DATA_FLAGS else ("env" if f in ENV_FLAGS else "overall"),
             "n_flagged": int(meta[f].sum()), "pct_flagged": round(100 * meta[f].mean(), 2),
             "n_flagged_only_this": int((meta[f] & (meta[DATA_FLAGS + ENV_FLAGS].sum(axis=1) == 1)).sum())}
            for f in DATA_FLAGS + ENV_FLAGS]
    summ += [{"flag": f, "group": "overall", "n_flagged": int((~meta[f]).sum()),
              "pct_flagged": round(100 * (~meta[f]).mean(), 2), "n_flagged_only_this": np.nan}
             for f in ("qc_data_ok", "qc_env_ok", "qc_pass")]
    pd.DataFrame(summ).to_csv(proc / "qc_summary.csv", index=False)
    print(pd.DataFrame(summ).to_string(index=False))
    print(f"{n} soundings; qc_pass={int(meta.qc_pass.sum())}")


QC_EXTRA_COLS = {"qc_low_res_tests_skipped", "sat_ice_max_depth_m", "n_dwpt_spikes_low", "max_gap_temp_m", "max_gap_dwpt_m", "max_gap_wind_m", "first_valid_agl_m", "sat_max_depth_m",
                 "sat_base_agl_m", "ascent_median_ms", "ascent_max_pos_anom_ms", "ascent_max_neg_anom_ms",
                 "ascent_anom_depth_m", "ascent_descent_depth_m", "max_theta_drop_k", "n_temp_spikes",
                 "max_temp_resid_c", "n_dwpt_spikes", "max_dwpt_resid_c", "wind_frac_missing", "n_wind_jumps",
                 "wind_const_depth_m", "max_wspd_ms", "sfc_problems"}

if __name__ == "__main__":
    main()
