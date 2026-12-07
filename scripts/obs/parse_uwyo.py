#!/usr/bin/env python
"""Parse raw UWyo CSV soundings into level-by-level Parquet plus a per-launch summary.

Inputs : data/raw/obs/{WMO}/{YYYYmmddHH}.csv  (from fetch_uwyo.py)
Outputs: data/processed/obs/soundings.parquet/{YYYYMM}_{WMO}.parquet   (directory dataset; one row per level)
         data/processed/obs/_meta_parts/{YYYYMM}_{WMO}.parquet         (per-group launch summaries)
         data/processed/obs/soundings_meta.parquet                     (concatenated launch summaries)

Incremental: a (month, station) group is re-parsed only if a raw file in it is newer than its parquet,
or the set of raw files changed. --force rebuilds everything.
Read the level data with: pd.read_parquet("data/processed/obs/soundings.parquet", filters=[("wmo","==","72357")])
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.common.config import load_config, project_path  # noqa: E402

COLS = ["time", "lon", "lat", "pres_hpa", "hght_msl_m", "temp_c", "dwpt_c", "frost_c", "rh", "rh_ice",
        "mixr_gkg", "wdir_deg", "wspd_ms"]
OUT_COLS = ["wmo", "icao", "nominal_time", "obs_time", "lat", "lon", "pres_hpa", "hght_msl_m", "hght_agl_m",
            "temp_c", "dwpt_c", "rh", "mixr_gkg", "wdir_deg", "wspd_ms", "u_ms", "v_ms", "ascent_rate_ms"]
F32 = ["lat", "lon", "pres_hpa", "hght_msl_m", "hght_agl_m", "temp_c", "dwpt_c", "rh", "mixr_gkg", "wdir_deg",
       "wspd_ms", "u_ms", "v_ms", "ascent_rate_ms"]
ASCENT_HALF_WINDOW_S = 15.0
LOWRES_DZ_M = 50.0  # median level spacing above this = low-resolution message (D-108)  # ascent rate = centred height difference over +-15 s


def haversine_km(lat1, lon1, lat2, lon2):
    la1, la2 = np.deg2rad(lat1), np.deg2rad(lat2)
    a = np.sin((la2 - la1) / 2) ** 2 + np.cos(la1) * np.cos(la2) * np.sin(np.deg2rad(lon2 - lon1) / 2) ** 2
    return 2 * 6371.0 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def read_one(path: Path, wmo: str, icao: str):
    nominal = datetime.strptime(path.stem, "%Y%m%d%H")
    df = pd.read_csv(path, header=0, names=COLS, skipinitialspace=True, na_values=["", " "],
                     on_bad_lines="skip", dtype=str)
    if df.empty:
        return None, None
    t = pd.to_datetime(df["time"].str.strip(), format="%Y-%m-%d %H:%M:%S", errors="coerce")
    num = df.drop(columns="time").apply(pd.to_numeric, errors="coerce")
    num["obs_time"] = t
    num = num[t.notna() & num["pres_hpa"].notna()].reset_index(drop=True)
    if num.empty:
        return None, None
    # keep the record order as delivered (ascent); drop exact duplicate timestamps
    num = num.drop_duplicates(subset=["obs_time", "pres_hpa"])
    sfc = num.iloc[0]
    secs = (num["obs_time"] - sfc["obs_time"]).dt.total_seconds().to_numpy(float)
    z = num["hght_msl_m"].to_numpy(float)
    ok = np.isfinite(z) & np.isfinite(secs)
    if ok.sum() >= 2:
        ts, zs = secs[ok], z[ok]
        # make time strictly increasing for interpolation
        keep = np.r_[True, np.diff(ts) > 0]
        ts, zs = ts[keep], zs[keep]
        zp = np.interp(secs + ASCENT_HALF_WINDOW_S, ts, zs, right=np.nan)
        zm = np.interp(secs - ASCENT_HALF_WINDOW_S, ts, zs, left=np.nan)
        dt = np.minimum(secs + ASCENT_HALF_WINDOW_S, ts[-1]) - np.maximum(secs - ASCENT_HALF_WINDOW_S, ts[0])
        zp = np.where(np.isnan(zp), zs[-1], zp)
        zm = np.where(np.isnan(zm), zs[0], zm)
        asc = np.where(dt > 5, (zp - zm) / np.where(dt > 0, dt, np.nan), np.nan)
    else:
        asc = np.full(len(num), np.nan)
    wd, ws = num["wdir_deg"].to_numpy(float), num["wspd_ms"].to_numpy(float)
    out = pd.DataFrame({
        "wmo": wmo, "icao": icao, "nominal_time": pd.Timestamp(nominal, tz="UTC"),
        "obs_time": num["obs_time"].dt.tz_localize("UTC"),
        "lat": num["lat"], "lon": num["lon"], "pres_hpa": num["pres_hpa"], "hght_msl_m": z,
        "hght_agl_m": z - sfc["hght_msl_m"], "temp_c": num["temp_c"], "dwpt_c": num["dwpt_c"], "rh": num["rh"],
        "mixr_gkg": num["mixr_gkg"], "wdir_deg": wd, "wspd_ms": ws,
        "u_ms": -ws * np.sin(np.deg2rad(wd)), "v_ms": -ws * np.cos(np.deg2rad(wd)), "ascent_rate_ms": asc})
    for c in F32:
        out[c] = out[c].astype("float32")

    drift = haversine_km(sfc["lat"], sfc["lon"], num["lat"].to_numpy(float), num["lon"].to_numpy(float))
    top = out.iloc[int(np.nanargmin(out["pres_hpa"].to_numpy()))]
    med_asc = float(np.nanmedian(asc[(out["hght_agl_m"] > 200).to_numpy()])) if np.isfinite(asc).any() else np.nan
    meta = {
        "wmo": wmo, "icao": icao, "nominal_time": pd.Timestamp(nominal, tz="UTC"),
        "launch_time": pd.Timestamp(sfc["obs_time"], tz="UTC"),
        "launch_offset_min": (pd.Timestamp(sfc["obs_time"]) - pd.Timestamp(nominal)).total_seconds() / 60,
        "nominal_hour": nominal.hour,
        "launch_lat": sfc["lat"], "launch_lon": sfc["lon"], "sfc_elev_m": sfc["hght_msl_m"],
        "sfc_pres_hpa": sfc["pres_hpa"], "sfc_temp_c": sfc["temp_c"], "sfc_dwpt_c": sfc["dwpt_c"],
        "sfc_rh": sfc["rh"], "sfc_wdir_deg": sfc["wdir_deg"], "sfc_wspd_ms": sfc["wspd_ms"],
        "top_pres_hpa": top["pres_hpa"], "top_hght_msl_m": float(np.nanmax(z)),
        "top_time": top["obs_time"], "duration_min": float(secs[-1] / 60) if len(secs) else np.nan,
        "n_levels": len(out), "n_levels_below_100hpa": int((out["pres_hpa"] >= 100).sum()),
        "max_drift_km": float(np.nanmax(drift)) if np.isfinite(drift).any() else np.nan,
        "drift_at_500hpa_km": float(np.interp(-500, -out["pres_hpa"].to_numpy(float), drift))
        if np.nanmin(out["pres_hpa"]) < 500 else np.nan,
        "median_ascent_ms": med_asc,
        "median_dz_m": float(np.nanmedian(np.diff(z[np.asarray(out["pres_hpa"]) >= 100]))) if len(z) > 2 else np.nan,
        "constant_time": bool(secs[-1] <= 0) if len(secs) else True,
        "frac_missing_temp": float(out["temp_c"].isna().mean()),
        "frac_missing_dwpt": float(out["dwpt_c"].isna().mean()),
        "frac_missing_wind": float((out["wspd_ms"].isna() | out["wdir_deg"].isna()).mean()),
        "raw_file": str(path),
    }
    # low-resolution (TEMP/FM35 mandatory+significant levels, no per-level time) -> some QC tests are skipped
    meta["low_res"] = bool(meta["constant_time"] or not (meta["median_dz_m"] <= LOWRES_DZ_M))
    return out[OUT_COLS], meta


def parse_group(args):
    key, files, out_dir, meta_dir, wmo, icao = args
    levels, metas = [], []
    for f in sorted(files):
        try:
            lv, m = read_one(Path(f), wmo, icao)
        except Exception as e:  # noqa: BLE001
            print(f"WARN parse failed {f}: {e!r}", flush=True)
            continue
        if lv is not None:
            levels.append(lv)
            metas.append(m)
    lp, mp = out_dir / f"{key}.parquet", meta_dir / f"{key}.parquet"
    if levels:
        pd.concat(levels, ignore_index=True).to_parquet(lp, index=False, compression="zstd")
        pd.DataFrame(metas).to_parquet(mp, index=False)
    else:
        for p in (lp, mp):
            p.unlink(missing_ok=True)
    return key, len(metas)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--procs", type=int, default=4)
    args = ap.parse_args()
    cfg = load_config()
    raw = project_path(cfg["obs"].get("raw_dir", "data/raw/obs"))
    proc = project_path(cfg["obs"].get("processed_dir", "data/processed/obs"))
    out_dir, meta_dir = proc / "soundings.parquet", proc / "_meta_parts"
    out_dir.mkdir(parents=True, exist_ok=True)
    meta_dir.mkdir(parents=True, exist_ok=True)
    st = pd.read_csv(project_path(cfg["stations_file"]), dtype={"wmo": str}).fillna({"icao": ""})
    icao_of = dict(zip(st.wmo, st.icao))

    groups = defaultdict(list)
    for f in raw.glob("[0-9]*/[0-9]*.csv"):
        groups[(f.stem[:6], f.parent.name)].append(f)
    jobs = []
    for (ym, wmo), files in groups.items():
        key = f"{ym}_{wmo}"
        lp, mp = out_dir / f"{key}.parquet", meta_dir / f"{key}.parquet"
        if not args.force and lp.exists() and mp.exists():
            newest = max(f.stat().st_mtime for f in files)
            n_prev = len(pd.read_parquet(mp, columns=["raw_file"]))
            if newest <= lp.stat().st_mtime and n_prev == len(files):
                continue
        jobs.append((key, [str(f) for f in files], out_dir, meta_dir, wmo, icao_of.get(wmo, "")))
    print(f"{len(groups)} groups, {len(jobs)} to (re)parse", flush=True)
    with ProcessPoolExecutor(args.procs) as ex:
        for key, n in ex.map(parse_group, jobs):
            print(f"  {key}: {n} soundings", flush=True)

    parts = sorted(meta_dir.glob("*.parquet"))
    if parts:
        meta = pd.concat([pd.read_parquet(p) for p in parts], ignore_index=True)
        meta = meta.sort_values(["nominal_time", "wmo"]).reset_index(drop=True)
        meta.to_parquet(proc / "soundings_meta.parquet", index=False)
        print(f"soundings_meta.parquet: {len(meta)} launches, {meta.wmo.nunique()} stations")


if __name__ == "__main__":
    main()
