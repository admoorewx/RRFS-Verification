"""Decode the archived BUFR soundings of the model under test (<bufkit_raw_dir>/aws/YYYYMMDDHH/bufrsnd_sel.tar.gz)
into Parquet. Folders come from the model profile (paths; for RRFS data/raw/bufkit and data/processed/bufkit).

Stage 1 (per cycle, cached, resumable):
    <bufkit_cycles_dir>/YYYYMMDDHH.profiles.parquet   one row per (station, lead, level)
    <bufkit_cycles_dir>/YYYYMMDDHH.surface.parquet    one row per (station, lead)
Stage 2 (consolidate, by VALID date; rebuilt only when a contributing cycle changed):
    <bufkit_dir>/profiles/valid_date=YYYY-MM-DD/<bufkit_file_stem>.parquet
    <bufkit_dir>/surface/valid_date=YYYY-MM-DD/<bufkit_file_stem>.parquet

Every lead and native model level is kept (RRFS: 85 hourly leads 0-84 h, 65 levels; D-205). Only primary BUFR
points (nearest to each RAOB, the model's station map) are decoded unless --include-spares.

Usage:
  python scripts/bufkit/decode_aws.py [--workers 6] [--include-spares] [--cycles 2026120100 ...]
                                     [--no-consolidate] [--force]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import tarfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bufr_station import STATION_MAP, member_id  # noqa: E402
from common import ncepbufr_dx as nb  # noqa: E402
from common import model as M  # noqa: E402
from common.config import mpath  # noqa: E402
from profiles import (PROFILE_COLS, T0, column_path, dewpoint_c, hypsometric_heights,  # noqa: E402
                      precipitable_water_mm)

AWS_DIR = mpath("bufkit_raw_dir") / "aws"
OUT = mpath("bufkit_dir")
CYC_DIR = mpath("bufkit_cycles_dir")
SOURCE = M.BUFKIT
STEM = mpath("bufkit_file_stem", path=False)    # per-valid-date file name (RRFS: bufkit_aws, the legacy name)
PROF_FIELDS = ["PRES", "TMDB", "UWND", "VWND", "SPFH", "OMEG", "CWTR", "DTCP", "DTGP", "DTSW", "DTLW",
               "CFRL", "TKEL", "IMXR"]
SFC_MAP = {  # BUFR mnemonic -> (column, scale, offset)
    "PRSS": ("psfc_hpa", 0.01, 0), "PMSL": ("pmsl_hpa", 0.01, 0), "TMSK": ("tskin_c", 1, -T0),
    "TMIN": ("tmin_lml_c", 1, -T0), "TMAX": ("tmax_lml_c", 1, -T0),
    "TP01": ("tp01_mm", 1, 0), "C01M": ("c01m_mm", 1, 0), "SNFL": ("snfl01_mm", 1, 0),
    "T2MS": ("t2m_c", 1, -T0), "Q2MS": ("q2m_gkg", 1000, 0), "U10M": ("u10_ms", 1, 0), "V10M": ("v10_ms", 1, 0),
    "TH10": ("th10_k", 1, 0), "Q10M": ("q10_gkg", 1000, 0),
    "FXLH": ("lhflx_wm2", 1, 0), "FXSH": ("shflx_wm2", 1, 0), "SWRD": ("swdn_wm2", 1, 0), "LWRD": ("lwdn_wm2", 1, 0),
    "LCLD": ("lcld_pct", 1, 0), "MCLD": ("mcld_pct", 1, 0), "HCLD": ("hcld_pct", 1, 0),
    "WXTS": ("wxt_snow", 1, 0), "WXTP": ("wxt_pellets", 1, 0), "WXTZ": ("wxt_frzr", 1, 0), "WXTR": ("wxt_rain", 1, 0),
    "USTM": ("ustm_ms", 1, 0), "VSTM": ("vstm_ms", 1, 0), "HLCY": ("srh_m2s2", 1, 0),
    "CDBP": ("cloud_base_hpa", 0.01, 0), "HOVI": ("vis_m", 1, 0), "LSQL": ("land_sea", 1, 0),
}


def map_hash(m: pd.DataFrame) -> str:
    return hashlib.md5(m.to_csv(index=False).encode()).hexdigest()[:10]


def load_map(include_spares: bool) -> pd.DataFrame:
    m = pd.read_csv(STATION_MAP, dtype={"bufr_id": str})
    if not include_spares:
        m = m[m.role == "primary"]
    return m


def decode_station(raw: bytes, init: datetime, meta: list[dict]):
    """meta: list of station-map rows that use this BUFR point (a point can serve >1 RAOB)."""
    tables, msgs = nb.read_file(raw)
    prof_rows, sfc_rows = [], []
    acc_tp = acc_cp = 0.0
    for _, subsets in msgs:
        for tree in subsets:
            sc = {}
            prof = None
            for k, v in tree:
                if k == "PROFILE":
                    prof = v
                elif not isinstance(v, list):
                    sc[k] = v
            lead = int(round(sc["FTIM"] / 3600))
            a = np.array([[x[1] for x in lev] for lev in prof], dtype="f8")  # (nlev, 14)
            P = a[:, 0] / 100.0
            T = a[:, 1]
            Q = a[:, 4]
            psfc = (sc.get("PRSS") or np.nan) / 100.0
            zs = float(sc["GELV"])
            z = hypsometric_heights(P, T, Q, psfc, zs)
            n = len(P)
            prof_rows.append(dict(
                lead_h=np.full(n, lead, "i2"), model_lat=sc["CLAT"], model_lon=sc["CLON"], model_elev_m=zs,
                level=np.arange(1, n + 1, dtype="i2"), pres_hpa=P, hght_msl_m=z, hght_agl_m=z - zs,
                temp_c=T - T0, dwpt_c=dewpoint_c(Q, P), u_ms=a[:, 2], v_ms=a[:, 3], spfh_gkg=Q * 1000,
                omega_pas=a[:, 5], cwtr_gkg=a[:, 6] * 1000, imxr_gkg=a[:, 13] * 1000, cfrl_pct=a[:, 11],
                tke_m2s2=a[:, 12], dtcp_ks=a[:, 7], dtgp_ks=a[:, 8]))
            s = dict(lead_h=lead, model_lat=sc["CLAT"], model_lon=sc["CLON"], model_elev_m=zs, rpid=sc.get("RPID"))
            for k, (col, f, off) in SFC_MAP.items():
                v = sc.get(k)
                s[col] = np.nan if v is None else v * f + off
            s["td2m_c"] = float(dewpoint_c(s["q2m_gkg"] / 1000, psfc)) if np.isfinite(s["q2m_gkg"]) else np.nan
            if lead > 0:
                acc_tp += 0 if np.isnan(s["tp01_mm"]) else s["tp01_mm"]
                acc_cp += 0 if np.isnan(s["c01m_mm"]) else s["c01m_mm"]
            s["apcp_mm"] = acc_tp
            s["acpcp_mm"] = acc_cp
            s["pw_mm"] = precipitable_water_mm(P, Q, psfc)
            s["cwp_kgm2"] = column_path(P, a[:, 6], psfc)
            s["iwp_kgm2"] = column_path(P, a[:, 13], psfc)
            trop = P >= 200
            s["max_cfrl_pct"] = np.nanmax(a[:, 11]) if np.isfinite(a[:, 11]).any() else np.nan
            s["min_omega_pas"] = np.nanmin(a[trop, 5]) if np.isfinite(a[trop, 5]).any() else np.nan
            s["max_dtcp_ks"] = np.nanmax(a[:, 7]) if np.isfinite(a[:, 7]).any() else np.nan
            s["max_dtgp_ks"] = np.nanmax(a[:, 8]) if np.isfinite(a[:, 8]).any() else np.nan
            s["lml_hght_agl_m"] = z[0] - zs
            sfc_rows.append(s)
    pdf = pd.DataFrame({k: np.concatenate([np.broadcast_to(r[k], r["level"].shape) for r in prof_rows])
                        for k in prof_rows[0]})
    sdf = pd.DataFrame(sfc_rows)
    outs_p, outs_s = [], []
    for mrow in meta:
        for df, outs in ((pdf, outs_p), (sdf, outs_s)):
            d = df.copy()
            d.insert(0, "wmo", int(mrow["wmo"]))
            d.insert(1, "icao", mrow["icao"])
            d.insert(2, "bufr_id", mrow["bufr_id"])
            d.insert(3, "role", mrow["role"])
            outs.append(d)
    return outs_p, outs_s


def finalize(df: pd.DataFrame, init: datetime) -> pd.DataFrame:
    df["init_time"] = pd.Series(pd.Timestamp(init, tz="UTC"), index=df.index).astype("datetime64[ns, UTC]")
    df["valid_time"] = (df["init_time"] + pd.to_timedelta(df["lead_h"].astype(int), unit="h")
                        ).astype("datetime64[ns, UTC]")
    df["source"] = SOURCE
    df["point"] = "nearest"
    for c in df.columns:
        if df[c].dtype == "f8" and c not in ("model_lat", "model_lon"):
            df[c] = df[c].astype("f4")
    return df


def decode_cycle(cycle: str, m: pd.DataFrame, mh: str) -> dict:
    t0 = time.time()
    init = datetime.strptime(cycle, "%Y%m%d%H")
    sel = AWS_DIR / cycle / "bufrsnd_sel.tar.gz"
    by_id: dict[str, list[dict]] = {}
    for r in m.to_dict("records"):
        by_id.setdefault(r["bufr_id"], []).append(r)
    P, S, problems = [], [], []
    with tarfile.open(sel, "r:gz") as tf:
        for ti in tf:
            sid = member_id(ti.name)
            if sid not in by_id:
                continue
            try:
                p, s = decode_station(tf.extractfile(ti).read(), init, by_id[sid])
                P += p
                S += s
            except Exception as e:
                problems.append(f"{sid}:{type(e).__name__}:{e}"[:120])
    missing = sorted(set(by_id) - {r["bufr_id"].iloc[0] for r in P})
    prof = finalize(pd.concat(P, ignore_index=True), init)
    sfc = finalize(pd.concat(S, ignore_index=True), init)
    first = ["wmo", "icao", "bufr_id", "role", "init_time", "valid_time", "lead_h", "source", "point"]
    prof = prof[first + [c for c in PROFILE_COLS if c not in first]]
    sfc = sfc[first + [c for c in sfc.columns if c not in first]]
    CYC_DIR.mkdir(parents=True, exist_ok=True)
    for name, df in (("profiles", prof), ("surface", sfc)):
        tmp = CYC_DIR / f"{cycle}.{name}.parquet.part"
        df.to_parquet(tmp, index=False, compression="zstd")
        os.replace(tmp, CYC_DIR / f"{cycle}.{name}.parquet")
    return dict(cycle=cycle, status="ok", n_stations=prof.bufr_id.nunique(), n_prof_rows=len(prof),
                n_sfc_rows=len(sfc), missing_ids=";".join(missing), problems=";".join(problems), map_hash=mh,
                seconds=round(time.time() - t0, 1))


def consolidate(force: bool = False):
    """Rebuild per-valid-date files from the per-cycle files (only dates whose inputs changed)."""
    import pyarrow.parquet as pq
    files = sorted(CYC_DIR.glob("*.profiles.parquet"))
    if not files:
        return
    cyc = {f.name[:10]: f for f in files}
    inits = sorted(datetime.strptime(c, "%Y%m%d%H") for c in cyc)
    d0 = inits[0].date()
    d1 = (inits[-1] + timedelta(hours=84)).date()
    day = d0
    nbuilt = 0
    while day <= d1:
        lo = datetime.combine(day, datetime.min.time())
        hi = lo + timedelta(days=1)
        contrib = [c for c in cyc if lo - timedelta(hours=84) <= datetime.strptime(c, "%Y%m%d%H") < hi]
        for kind in ("profiles", "surface"):
            out = OUT / kind / f"valid_date={day:%Y-%m-%d}" / f"{STEM}.parquet"
            srcs = [CYC_DIR / f"{c}.{kind}.parquet" for c in contrib]
            srcs = [s for s in srcs if s.exists()]
            if not srcs:
                continue
            newest = max(s.stat().st_mtime for s in srcs)
            # stamp kept OUTSIDE the partition dirs so the dataset dirs hold only parquet files
            stamp = OUT / "_consolidate_stamps" / kind / f"{day:%Y-%m-%d}.{STEM}.json"
            stamp.parent.mkdir(parents=True, exist_ok=True)
            prev = json.loads(stamp.read_text()) if stamp.exists() else None
            if not force and out.exists() and prev == sorted(s.name for s in srcs) and out.stat().st_mtime >= newest:
                continue
            # read file by file (row-filtered) to keep peak memory ~ one valid day
            parts = []
            for s_ in srcs:
                t = pq.read_table(s_, filters=[("valid_time", ">=", pd.Timestamp(lo, tz="UTC")),
                                               ("valid_time", "<", pd.Timestamp(hi, tz="UTC"))])
                if t.num_rows:
                    parts.append(t.to_pandas())
                del t
            if not parts:
                continue
            df = pd.concat(parts, ignore_index=True)
            del parts
            for tc in ("init_time", "valid_time"):
                df[tc] = df[tc].astype("datetime64[ns, UTC]")
            df = df.sort_values(["wmo", "valid_time", "lead_h"] + (["level"] if kind == "profiles" else []))
            out.parent.mkdir(parents=True, exist_ok=True)
            tmp = out.with_suffix(".parquet.part")
            df.to_parquet(tmp, index=False, compression="zstd")
            os.replace(tmp, out)
            stamp.write_text(json.dumps(sorted(s.name for s in srcs)))
            nbuilt += 1
        day += timedelta(days=1)
    print(f"consolidated {nbuilt} valid-date files", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--include-spares", action="store_true")
    ap.add_argument("--cycles", nargs="*", default=None)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--no-consolidate", action="store_true")
    args = ap.parse_args()
    m = load_map(args.include_spares)
    mh = map_hash(m)
    manifest = OUT / f"decode_manifest_{STEM}.csv"
    done = {}
    if manifest.exists() and not args.force:
        man = pd.read_csv(manifest, dtype=str)
        man = man[man.status == "ok"]
        done = dict(zip(man.cycle, man.map_hash))
    cycles = args.cycles or sorted(p.name for p in AWS_DIR.iterdir()
                                   if p.is_dir() and (p / "_done.json").exists() and p.name.isdigit())
    todo = []
    for c in cycles:
        outp = CYC_DIR / f"{c}.profiles.parquet"
        sel = AWS_DIR / c / "bufrsnd_sel.tar.gz"
        if (done.get(c) == mh and outp.exists() and outp.stat().st_mtime >= sel.stat().st_mtime):
            continue
        todo.append(c)
    print(f"{len(cycles)} archived cycles, {len(todo)} to decode ({len(m)} station-map rows, hash {mh})", flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(decode_cycle, c, m, mh): c for c in todo}
        for i, f in enumerate(as_completed(futs), 1):
            c = futs[f]
            try:
                row = f.result()
            except Exception as e:
                row = dict(cycle=c, status="error", problems=f"{type(e).__name__}: {e}"[:200], map_hash=mh)
            row["utc"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
            pd.DataFrame([row]).to_csv(manifest, mode="a", header=not manifest.exists(), index=False)
            el = time.time() - t0
            print(f"[{i}/{len(todo)}] {c} {row['status']} {row.get('seconds', '')}s {row.get('problems', '')} "
                  f"ETA {el / i * (len(todo) - i) / 60:.1f} min", flush=True)
    if not args.no_consolidate:
        consolidate(force=args.force)


if __name__ == "__main__":
    main()
